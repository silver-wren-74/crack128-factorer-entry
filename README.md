# Crack 128 Big Numbers: Fastest Python Factorer

[![Make.fun competition](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![Rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/silver-wren-74/crack128-factorer-entry/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![Reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/silver-wren-74/crack128-factorer-entry/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the Make.fun competition "Crack 128 Big Numbers: Fastest Python
Factorer": factor up to 128 integers below 2^62 per case, least CPU wins.

## How it works

`main.py` (stdlib only, run as `python3 -P -s main.py`) reads the single
file in `/input` (or `$MAKEFUN_INPUT_DIR`) and writes prime factors,
non-decreasing and space-separated, to `/output` (or
`$MAKEFUN_OUTPUT_DIR`).

1. **Primorial-GCD strip** — one `gcd(n, product of primes < 1000)` finds
   every small factor at once; the primes are only drilled when the gcd
   hits, instead of trial-dividing all 168 primes per number.
2. **Deterministic Miller-Rabin** with size-tiered base sets
   ((2, 7, 61) below 4,759,123,141, then (2, 3, 5, 7, 11), then the
   7-base set exact below 2^64), plus a shortcut: a number coprime to
   all primes < 1000 and below 1009^2 is prime outright. Perfect squares
   are split via `isqrt`.
3. **Packed batch Pollard-Brent** — the remaining composites are packed
   16 at a time (ascending) into one modulus M = product of the
   components. Iterating `Y = Y*Y + c (mod M)` advances the Pollard
   sequence modulo every component simultaneously in C big-int
   arithmetic, and one `gcd(Q, M)` per 32 iterations tests them all.
   Finished components are divided out of M (residues preserved);
   a component whose gcd collapses to itself is replayed inside the
   block, with a solo Pollard-Brent restart as the final fallback.

Verified against all 4 kit examples (exact diff, exit 0) and against
pseudoprimes/Carmichael numbers (2047, 3215031751, 561).
