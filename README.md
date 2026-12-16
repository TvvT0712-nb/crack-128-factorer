# crack-128-factorer-v2

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/TvvT0712-nb/crack-128-factorer-v2/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/TvvT0712-nb/crack-128-factorer-v2/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Fastest-Python factorer for batches of up to 128 integers below 2^62,
built for the make.fun bounty
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb).

`main.py` reads the single `/input/<id>.in` file (line 1 is N, then N
integers) and writes `/output/<id>.out` with the prime factors of each
integer in non-decreasing order, one line per integer. With no
`/input` directory it falls back to stdin/stdout for local sample
checks.

## How it is fast

1. **Batch trial division below 30,000** for the whole batch at once:
   a product/remainder tree against the primorial (Bernstein batch
   gcd) replaces per-number trial division with big-integer
   remainders computed in C.
2. **Square/cube checks and a Fermat close-factor probe** dispose of
   prime powers and close semiprimes.
3. **Baillie-PSW primality** (strong Miller-Rabin base 2 in C, then a
   strong Lucas test; verified correct below 2^64): composites almost
   always die on the single `pow()`, primes pay one Lucas ladder
   instead of six more Miller-Rabin bases.
4. **Packed Pollard-Brent rho**: four composite moduli share one Brent
   walk modulo their product (CRT packing), so one big-integer step
   in C advances four walks. When a member splits, the packed modulus
   shrinks to the survivors and the walk continues with unchanged
   residues. After a step budget, survivors get a **packed Pollard
   p-1 stage** (B=200, then B=2000, with extra small-prime powers)
   before resuming the walk exactly where it paused.

Deterministic (fixed starts, no randomness), single file, standard
library only.

## Run it

```sh
python3 main.py < sample.txt
python3 tests.py
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb).</sub>
