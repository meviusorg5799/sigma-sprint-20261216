# SPDX-License-Identifier: MIT
"""Sigma (sum of divisors) for up to 128 integers below 2^62.

Strategy, tuned for CPU time:
  * strip prime factors below 1000 with a few batch gcds against
    primorial chunks (one C gcd per chunk instead of 168 trial
    divisions), extracting exponents only inside chunks that hit;
  * exact isqrt square shortcut (factor the root, double exponents),
    which turns squares of large primes into one small factorisation;
  * deterministic Miller-Rabin for < 2^64 (Sinclair's seven bases),
    with smaller proven base sets below their published thresholds;
  * Pollard-Brent rho run on several composite remainders at once,
    packed into a single modulus (their product): one Python-level
    iteration advances every component modulo its own number, and a
    batched gcd against the product reveals whichever component's
    sequence collided modulo one of its prime factors.  Finished
    components are divided out of the modulus, so it shrinks as the
    group resolves.  A component whose cycle closes without a proper
    factor is retried with a different polynomial constant.
Results are cached per distinct input value.
"""
import os
from math import gcd, isqrt

# Primorial chunks: (product of the primes, the primes), primes < 1000,
# each product under 2^256 so the batch gcd stays cheap.
_CHUNKS = (
    (0x24776ffd3cbd21c872eccd26ad078c5ba0586e2e57cf68515e3c4828a673a6e,
     (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
      67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
      139, 149, 151, 157, 163, 167, 173, 179, 181, 191)),
    (0x9bb0a3ad601bab8eff58d8dd5f8ba27766bfe758bd356d6b71cb2a709c2536b,
     (193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269,
      271, 277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353,
      359, 367, 373)),
    (0xb314b2fae58833110d9a27e8b58073982bab429a1c59e52914595a6f27fefb,
     (379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457,
      461, 463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557)),
    (0xb1c5d9bff9a4ab1f68ea0ff342181c655c7fbe530a148c6087f4ce7ad3dc201,
     (563, 569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641,
      643, 647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727)),
    (0xae2f95a2c178cb44cd102db85a6e8344700d1e9e557f7920548da3c3233cdf3,
     (733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823,
      827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907)),
    (0x19ed8107f65122fd2cc597815c940b527,
     (911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997)),
)

# Deterministic Miller-Rabin base sets by size (strict thresholds: each
# bound is the smallest strong pseudoprime to the set below it).
_BASES_SMALL = (2, 3, 5, 7)          # n < 3,215,031,751
_BASES_MID = (2, 7, 61)              # n < 4,759,123,141
_BASES_BIG = (2, 3, 5, 7, 11)        # n < 1,152,302,898,747
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)  # n < 2^64


def _is_prime(n):
    """Deterministic primality; caller guarantees n is odd, > 997, and
    has no prime factor below 1000 (true of every remainder, root, and
    rho piece derived from a stripped input)."""
    nm1 = n - 1
    s = (nm1 & -nm1).bit_length() - 1
    d = nm1 >> s
    if n < 3215031751:
        bases = _BASES_SMALL
    elif n < 4759123141:
        bases = _BASES_MID
    elif n < 1152302898747:
        bases = _BASES_BIG
    else:
        bases = _BASES_64
    for a in bases:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _pollard_packed(ns, c, y0):
    """One Brent-rho attempt on every n in ns simultaneously.

    Returns a list parallel to ns: a proper factor of ns[i], or ns[i]
    itself if that component's cycle closed without one (retry with a
    different constant), or 0 if the step budget ran out first.
    The inner loops are unrolled four ways: at these sizes the Python
    loop overhead is a large share of each packed step.
    """
    result = [0] * len(ns)
    alive = list(range(len(ns)))
    modulus = 1
    for n in ns:
        modulus *= n
    y = y0
    x = y
    q = 1
    r = 1
    batch = 128
    # Budget: far beyond the expected ~sqrt(p) steps for p <= 2^31,
    # so only a genuinely unlucky polynomial hits it; then restart.
    budget = 1 << 19
    steps = 0
    while alive and steps <= budget:
        x = y
        i = r
        while i >= 4:
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            i -= 4
        while i:
            y = (y * y + c) % modulus
            i -= 1
        steps += r
        k = 0
        while k < r and alive:
            ys = y
            m = batch if batch < r - k else r - k
            i = m
            while i >= 4:
                y = (y * y + c) % modulus
                diff = x - y
                q = q * (diff if diff >= 0 else -diff) % modulus
                y = (y * y + c) % modulus
                diff = x - y
                q = q * (diff if diff >= 0 else -diff) % modulus
                y = (y * y + c) % modulus
                diff = x - y
                q = q * (diff if diff >= 0 else -diff) % modulus
                y = (y * y + c) % modulus
                diff = x - y
                q = q * (diff if diff >= 0 else -diff) % modulus
                i -= 4
            while i:
                y = (y * y + c) % modulus
                diff = x - y
                q = q * (diff if diff >= 0 else -diff) % modulus
                i -= 1
            steps += m
            k += batch
            if gcd(q, modulus) > 1:
                still = []
                for idx in alive:
                    n = ns[idx]
                    g = gcd(q, n)
                    if g == 1:
                        still.append(idx)
                    elif g < n:
                        result[idx] = g
                    else:
                        # Both factors (or a full cycle) landed in this
                        # batch: replay it modulo n alone, step by step.
                        xi = x % n
                        yi = ys % n
                        found = n
                        for _ in range(m):
                            yi = (yi * yi + c) % n
                            gg = gcd(xi - yi if xi >= yi else yi - xi, n)
                            if gg > 1:
                                found = gg
                                break
                        result[idx] = found
                if len(still) < len(alive):
                    alive = still
                    if not alive:
                        break
                    modulus = 1
                    for idx in alive:
                        modulus *= ns[idx]
                    y %= modulus
                    x %= modulus
                    q %= modulus
                    if q == 0:
                        q = 1
        r <<= 1
    return result


def _split_composites(tasks, pending):
    """Split every composite task once, appending the pieces to pending.

    Tasks are (value, exponent_multiplier, owner_index).  Largest
    first, so the hardest remainders share a packed run and its length
    is set by their maximum collision time, not their sum.
    """
    tasks.sort(key=lambda t: t[0], reverse=True)
    group_size = 12
    for start in range(0, len(tasks), group_size):
        group = tasks[start:start + group_size]
        ns = [t[0] for t in group]
        factors = [0] * len(group)
        # Deterministic restart ladder: new constant and start each time
        # a component fails or the budget runs out.
        for attempt, c in enumerate((2, 3, 5, 7, 11, 13, 17, 19, 23, 29)):
            todo = [i for i, f in enumerate(factors) if not (1 < f < ns[i])]
            if not todo:
                break
            got = _pollard_packed([ns[i] for i in todo], c, 2 + attempt)
            for i, g in zip(todo, got):
                if 1 < g < ns[i]:
                    factors[i] = g
        for (value, mult, owner), g in zip(group, factors):
            if not (1 < g < value):
                g = _fallback_factor(value)
            pending.append((g, mult, owner))
            pending.append((value // g, mult, owner))


def _fallback_factor(n):
    """Safety net, expected unreachable: trial division to n^(1/3),
    then rho with fresh constants (n is then a product of two primes,
    a prime square having been caught by the isqrt shortcut)."""
    p = 1009
    while p * p * p <= n:
        if n % p == 0:
            return p
        p += 2
    for c in range(31, 1000):
        g = _pollard_packed([n], c, c)[0]
        if 1 < g < n:
            return g
    return n


def _sigma_all(values):
    """Sigma for each distinct value; returns dict value -> sigma."""
    owners = []          # factor dict per distinct value
    index = {}
    stack = []           # (value, exponent_multiplier, owner) to classify
    for v in values:
        if v in index:
            continue
        index[v] = len(owners)
        fac = {}
        owners.append(fac)
        n = v
        for prod, primes in _CHUNKS:
            if n == 1:
                break
            if gcd(n, prod) == 1:
                continue
            for p in primes:
                if n % p == 0:
                    e = 0
                    while n % p == 0:
                        n //= p
                        e += 1
                    fac[p] = e
                    if n == 1:
                        break
        if n > 1:
            stack.append((n, 1, index[v]))

    while stack:
        composites = []
        while stack:
            value, mult, owner = stack.pop()
            if value == 1:
                continue
            root = isqrt(value)
            if root * root == value:
                stack.append((root, mult * 2, owner))
            elif value < 1000000 or _is_prime(value):
                # Below 10^6 with no factor under 1000, value is prime:
                # a composite there would have a factor under its root.
                fac = owners[owner]
                fac[value] = fac.get(value, 0) + mult
            else:
                composites.append((value, mult, owner))
        if composites:
            _split_composites(composites, stack)

    out = {}
    for v, i in index.items():
        sigma = 1
        for p, e in owners[i].items():
            sigma *= (pow(p, e + 1) - 1) // (p - 1)
        out[v] = sigma
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    values = nums[1:1 + nums[0]] if nums else []
    sigmas = _sigma_all(values)
    text = "\n".join(str(sigmas[v]) for v in values)
    if text:
        text += "\n"
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    try:
        fh = open(os.path.join(out_dir, out_name), "w")
    except FileNotFoundError:
        os.makedirs(out_dir, exist_ok=True)
        fh = open(os.path.join(out_dir, out_name), "w")
    with fh:
        fh.write(text)


if __name__ == "__main__":
    main()
