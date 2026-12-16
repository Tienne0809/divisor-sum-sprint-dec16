# Divisor Sum Sprint: Fastest Python

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Tienne0809/divisor-sum-sprint-dec16/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Tienne0809/divisor-sum-sprint-dec16/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Prints the sum of all positive divisors for up to 128 integers below
2^62, as fast as pure Python allows. Reads `/input/<id>.in`, writes
`/output/<id>.out` (standard input/output when run by hand).

The speed comes from pushing work into C: one gcd against the
primorial of the primes below 1000 detects small factors,
deterministic Miller-Rabin runs through the built-in `pow`, a
perfect-square check keeps prime squares out of the factor search,
and Pollard-Brent rho with batched gcd does the hard splits — after
first giving a Fermat sweep and a Pollard p-1 stage (exponentiated by
`pow`) a chance on numbers whose smallest factor is large.

## Run it

```sh
printf '3\n2\n12\n999999937\n' | python3 main.py
# 3
# 28
# 999999938
```

MIT licensed.
