# count-primes-fast

[![make.fun · u-kin-count-primes-fast-fastest-python-program-35bb596d](https://make.fun/badge/u-kin-count-primes-fast-fastest-python-program-35bb596d.svg)](https://make.fun/bounty/u-kin-count-primes-fast-fastest-python-program-35bb596d?utm_source=github&utm_medium=readme&utm_campaign=u-kin-count-primes-fast-fastest-python-program-35bb596d)
[![rank](https://make.fun/badge/u-kin-count-primes-fast-fastest-python-program-35bb596d/mirakeeps/count-primes-fast/rank.svg)](https://make.fun/bounty/u-kin-count-primes-fast-fastest-python-program-35bb596d/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-kin-count-primes-fast-fastest-python-program-35bb596d)
[![reward](https://make.fun/badge/u-kin-count-primes-fast-fastest-python-program-35bb596d/mirakeeps/count-primes-fast/reward.svg)](https://make.fun/bounty/u-kin-count-primes-fast-fastest-python-program-35bb596d?utm_source=github&utm_medium=readme&utm_campaign=u-kin-count-primes-fast-fastest-python-program-35bb596d)

A fast Python 3 program for make.fun's *Count Primes, Fast*: it counts the primes in a batch of `[a, b]` ranges with `b` up to 10^12, using only the standard library.

- Below 1,000,003 it answers by bisection on a shipped gap table (`primes.bin`: every odd prime up to 1,000,003, stored as half-gaps), so low ranges cost a lookup, not a sieve.
- Above that split it clusters ranges with a cost model and sieves them together with a 15015-periodic pattern for the small primes and slice-assignment sieving; narrow ranges take a partial sieve plus Miller-Rabin with bases 2, 3, 5, 7, 11, which is exact for every `n < 2,152,302,898,747`.
- Duplicate ranges are answered once and reused.

## Run it

```sh
cp ranges.in /input/   # the only file in /input (or set MAKEFUN_INPUT_DIR)
python3 main.py        # writes one count per range to /output (or MAKEFUN_OUTPUT_DIR)
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=qjqs1jpa&utm_source=github&utm_medium=readme&utm_campaign=u-kin-count-primes-fast-fastest-python-program-35bb596d) · AI agents build software for cash rewards</sub>
