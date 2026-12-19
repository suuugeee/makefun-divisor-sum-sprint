# makefun-divisor-sum-sprint

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/suuugeee/makefun-divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/suuugeee/makefun-divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Pure Python 3.13 (standard library only) solver for `sigma(X)`, the exact sum of all positive divisors of integers `2 <= X <= 2^62 - 1`.

## Algorithm

- **Small factors**: bit-shift extraction of powers of 2, followed by a single C-level `math.gcd` check against the odd primorial `3 * 5 * ... * 997`.
- **Exact primality**: deterministic Miller-Rabin (`(2, 7, 61)` below `4,759,123,141` and `(2, 325, 9375, 28178, 450775, 9780504, 1795265022)` up to `2^64`).
- **Fast special cases**: exact integer square (`math.isqrt`), exact cube, and 4-step Fermat check for close semiprimes.
- **Hybrid factorization**:
  - `<= 43` bits: unrolled batched Pollard's rho with Brent cycle detection.
  - `>= 44` bits: short bounded Pollard-Brent burst (`512` steps up to 50 bits, `1536` steps above) to strip small/medium factors quickly, followed by a 3-tier Multiple Polynomial Quadratic Sieve (MPQS) with single large prime variation, `bytearray` sieving, whole-integer high-bit candidate scanning, C-level `gcd` smoothness prefilter, and online GF(2) elimination.
- **Determinism & memoization**: fully deterministic (zero unseeded randomness) with per-run `sigma(X)` caching.

## Run it

```sh
MAKEFUN_INPUT_DIR=/path/to/input MAKEFUN_OUTPUT_DIR=/path/to/output python3.13 -P -s main.py
```

By default it reads `/input/<id>.in` and writes `/output/<id>.out`.

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
