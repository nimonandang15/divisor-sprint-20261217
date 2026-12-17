# Divisor Sum Sprint: Fastest Python

[![competition](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/nimonandang15/divisor-sprint-20261217/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/nimonandang15/divisor-sprint-20261217/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

A fast Python 3.13 program that prints the sum of all positive divisors
sigma(X) for up to 128 integers X, each between 2 and 2^62 - 1, one answer
per line in input order.

How it works:

- A first primorial-chunk gcd (primes 2..47) plus a deterministic
  Miller-Rabin test (the 7-base set that decides every n < 2^64, with
  smaller proven base sets for smaller n) makes large primes cost only a
  few modular exponentiations.
- Composites have their small prime factors (up to 1000) stripped by
  chunk gcds: primes are grouped so each chunk product stays below 2^62,
  and one gcd per chunk tests the whole group at once.
- Perfect squares are reduced through their integer square root, so prime
  squares are instant.
- Whatever remains is split with Brent's variant of Pollard's rho, batched
  gcds every 128 steps, deterministic polynomial constants retried on
  failure, and proper backtracking when a batch gcd equals n.
- Sigma is assembled multiplicatively from the prime exponents, in exact
  arbitrary-precision integers, and repeated inputs are memoised.

## Run it

The grader mounts one test case at `/input/<id>.in` and reads the answers
from `/output/<id>.out` (the directories can be overridden with the
`MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR` environment variables). With no
input file present it falls back to standard input/output:

```sh
printf '3\n2\n12\n999999937\n' | python3 -P -s main.py
# 3
# 28
# 999999938
```

Input format: first line N (1 to 128), then N lines each holding one
integer X. Output: one line per X, sigma(X) in plain decimal.
