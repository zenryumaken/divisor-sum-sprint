# divisor-sum-sprint

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/zenryumaken/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/zenryumaken/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

# Divisor Sum Sprint — batch Pollard-Brent over a product modulus

Exact sum of divisors sigma(X) for up to 128 integers X < 2^62, in
Python 3.13, built for least CPU time on hidden tests (primes,
semiprimes with both factors near 2^31, prime powers, smooth
composites, strong pseudoprimes and Carmichael numbers).

## How it is fast

- **Batch Pollard-Brent**: hard composites are factored six at a time
  over the product modulus M of the group. One iteration
  `y = y*y + c (mod M)` advances the rho sequence modulo all six
  numbers at once (CRT), a batched gcd against M detects collisions,
  and segment backtracking identifies which numbers split. Split
  numbers leave the group, M shrinks, and survivors keep their Brent
  phase state. Group size 6 and gcd segment 64 were measured optima
  against per-number Brent on hard semiprime sets.
- **Primorial gcd gate**: small factors up to 1000 are stripped with
  one gcd against the product of the primes <= 1000 instead of a
  168-step trial-division loop per number.
- **Deterministic Miller-Rabin**: Sinclair's seven bases (exact below
  2^64) for large values, smaller proven base sets below their
  thresholds, so pseudoprimes to small prime bases are caught.
- **Square/cube shortcuts**: exact root checks split prime squares
  and cubes before rho would spend ~sqrt(p) steps on them.
- **Restart-proof polynomial**: rho starts at x^2 + 2, not x^2 + 1,
  so the classic x^2 + 1 restart numbers split on the first attempt;
  any failure retries with the next constant.
- **Low overhead**: duplicates are factored once, output goes through
  `os.write`, and the process exits with `os._exit` to skip timed
  interpreter shutdown.

Answers are exact Python integers (sigma can exceed 2^64). Input is
read from the single file in `MAKEFUN_INPUT_DIR` (fallback `/input`)
and answers are written to the matching file in `MAKEFUN_OUTPUT_DIR`
(fallback `/output`), one sigma per line in input order.
