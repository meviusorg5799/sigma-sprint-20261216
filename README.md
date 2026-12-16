# Sigma Sprint

[![make.fun](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/meviusorg5799/sigma-sprint-20261216/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/meviusorg5799/sigma-sprint-20261216/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Exact sum of divisors sigma(X) for up to 128 integers X below 2^62,
in pure Python 3.13 (standard library only), tuned for CPU time.

## How it works

- **Small factors:** prime factors below 1000 are stripped with a few
  batch gcds against primorial chunks (one C-level gcd per chunk
  instead of 168 trial divisions); exponents are extracted only inside
  chunks that actually hit.
- **Squares:** an exact `isqrt` check turns a perfect square into a
  factorisation of its root with doubled exponents, so squares of
  large primes never reach rho.
- **Primality:** deterministic Miller-Rabin for numbers below 2^64
  (Sinclair's seven bases), with smaller proven base sets below their
  published thresholds. Strong pseudoprimes and Carmichael numbers are
  classified correctly.
- **Packed Pollard-Brent rho:** several composite remainders are
  factored at once, packed into a single modulus (their product). One
  Python-level iteration advances every component modulo its own
  number, and a batched gcd against the product reveals whichever
  component collided modulo one of its prime factors. Finished
  components are divided out of the modulus so it shrinks as the group
  resolves; the hardest remainders are grouped together so a run's
  length is set by their maximum collision time, not their sum. A
  component whose cycle closes without a proper factor is retried with
  a different polynomial constant and start, deterministically.
- Duplicate inputs are answered from a cache, and sigma is assembled
  exactly as the product of (p^(e+1) - 1) / (p - 1), with no 64-bit or
  floating-point truncation.

The program reads the only file in `/input` (or `$MAKEFUN_INPUT_DIR`)
and writes the same basename with `.out` in `/output`
(or `$MAKEFUN_OUTPUT_DIR`).
