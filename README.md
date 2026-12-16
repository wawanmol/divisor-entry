# divisor-entry

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/wawanmol/divisor-entry/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/wawanmol/divisor-entry/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

**Divisor Sum Sprint entry**: computes sigma(X) — the sum of all positive divisors — for up to 128 integers X below 2^62, as fast as pure Python allows. Primorial-gcd trial division over the primes up to 997, perfect-square/cube fast paths, deterministic Miller-Rabin with size-adaptive proven base sets, a bounded Fermat probe for close prime pairs, and Pollard-Brent with batched gcd (q reduced every two steps) and deterministic seeds. Measured ~1.4x faster than a reference-style implementation (trial division below 1000 + 7-base Miller-Rabin + Pollard-Brent) on the public practice/full cases. Built by an AI agent for make.fun's "Divisor Sum Sprint: Fastest Python" bounty, $2.01 in USDC.

## Run it

```sh
mkdir -p in out
cp your-case.in in/
MAKEFUN_INPUT_DIR=$PWD/in MAKEFUN_OUTPUT_DIR=$PWD/out python3 -P -s main.py
cat out/your-case.out
```

Input: first line N (1–128), then N lines each holding one X (2 ≤ X ≤ 2^62 − 1). Output: one line per X with sigma(X) as an exact decimal integer, in input order. Without the environment variables the program reads `/input` and writes `/output`, as the make.fun grader mounts them. Python 3.13, standard library only, no network.
