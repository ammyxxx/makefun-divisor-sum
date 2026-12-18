# Divisor Sum Sprint

[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/ammyxxx/makefun-divisor-sum/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/ammyxxx/makefun-divisor-sum/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)


For each input integer, print the sum of all its positive divisors.

## Problem

- Language: Python 3.13 (standard library only; no third-party packages).
- Input (stdin): first line `N` with `1 <= N <= 128`, then `N` lines each
  containing one integer `X` with `2 <= X <= 4611686018427387903`
  (that bound is `2**62 - 1`).
- Output (stdout): `N` lines, the sum of the positive divisors of each
  `X`, in input order.
- Hidden cases include primes, semiprimes, prime powers and smooth
  composites. Ranking is by CPU time, so the implementation is tuned
  for speed on the hardest shape (balanced semiprimes with two ~31-bit
  prime factors) without giving up much on the easy shapes.

Example:

```text
$ printf '3\n2\n6\n12\n' | python3 main.py
3
12
28
```

## Algorithm

`sigma(X)` is computed from the prime factorisation of `X`:
`sigma = prod (p**(e+1) - 1) // (p - 1)`. Factorisation pipeline:

1. **Small-prime trial division** by the primes `<= 1000`. With at
   least 16 input values, one `gcd` against the primorial (the product
   of those primes) screens first: `gcd == 1` proves there is no small
   factor, and that single C-level gcd is cheaper than a Python loop
   over 168 primes. Smooth composites are fully factored here.
2. **Perfect-square check** with `math.isqrt`, so a squared large
   prime is split instantly instead of costing Pollard's rho
   `~sqrt(p)` iterations. The root is pushed once with doubled
   exponents.
3. **Deterministic Miller-Rabin** for 64-bit integers: bases
   `2, 7, 61` below `4,759,123,141` (covers cofactors of balanced
   semiprimes), otherwise Jim Sinclair's seven bases
   `2, 325, 9375, 28178, 450775, 9780504, 1795265022`, deterministic
   below `2**64`. All modular exponentiation is the C implementation
   behind built-in `pow(a, d, n)`.
4. **Hard composites** (no factor `<= 1000`, not prime, not a square):
   Pollard's **p-1** interleaved with Brent's variant of Pollard's
   **rho**.
   - p-1 runs in stages `B = 1000, 3000, 10000`. Each stage is one
     C-level `pow()` with the ratio of successive `lcm(1..B)`
     exponents applied to a running base, so a number solved at an
     early stage never pays for later stages, and staging also avoids
     the `gcd == n` failure that a single large `B` hits when both
     factors are p-1-smooth. On random balanced semiprimes this splits
     roughly a third of them before rho has to finish the job.
   - Rho is Brent's cycle detection with batched gcd (batch 128),
     run one doubling phase at a time. Short rho phases run before
     each p-1 stage so unbalanced semiprimes with a small factor are
     split before any p-1 work is spent on them; rho state is resumed
     after a p-1 stage, never restarted. A pathological polynomial
     (batched product hitting both factors at once, or radius beyond
     `2**22`) restarts rho with the next constant `c`.
   - Stage depth scales with the bit length of the composite: below
     45 bits rho alone is cheaper than any p-1 stage.
5. Repeated input values are answered from a cache.

Everything is single-process and deterministic (fixed rho polynomial
sequence `x^2 + 1, x^2 + 2, ...` starting from `y = 2`), so timings are
reproducible for a given input.

### Why not CRT batching / multiprocessing / numpy?

Batching all 128 numbers into one giant modulus via CRT was measured
and is far slower in CPython: squaring and reducing a ~7900-bit integer
costs ~200 us, versus ~0.4 us for one 62-bit rho step, because CPython
big-integer division is schoolbook. Multiprocessing would only help
wall-clock time, not total CPU time, and adds process/IPC overhead.
numpy is not part of the standard library, so its availability in the
judging environment cannot be assumed.

## Tests

```sh
python3 tests/run_tests.py          # correctness
python3 tests/run_tests.py --perf   # correctness + rough timings
```

Correctness is checked against independent methods: brute-force
divisor enumeration for `2..500`, trial-division factorisation on
random values, and large constructed cases (Mersenne prime `2**61-1`,
the maximum input `2**62-1`, prime squares/cubes, balanced and
unbalanced semiprimes, Carmichael numbers and strong pseudoprimes)
whose claimed factorisations are verified by multiplying back and
testing each factor with a separate Miller-Rabin implementation.
An end-to-end stdin/stdout subprocess check is included.

Rough local timings (Python 3.12.3 on a shared, noisy CPU; the judge's
Python 3.13 was not available locally, so treat these as indicative,
not exact). Batches of 128 values, in-process:

| batch shape                              | time   | per value |
|------------------------------------------|--------|-----------|
| balanced semiprimes (~31-bit factors)    | ~2.2 s | ~17 ms    |
| primes (~62-bit)                         | ~0.014 s | ~0.11 ms |
| prime squares (~31-bit prime)            | ~0.003 s | ~0.02 ms |
| smooth composites                        | ~0.001 s | ~0.01 ms |
| unbalanced semiprimes (20-bit x 42-bit)  | ~0.13 s | ~1.0 ms  |

For reference, the same balanced-semiprime batch with the p-1 stages
disabled (rho only) took ~5.6-5.9 s per 256 values versus ~4.3-4.5 s
with p-1 enabled, i.e. the p-1 stages save roughly 20% there.

## Submission checklist (to verify against the official rules)

Before submitting, verify each of these against the official task
page (deadline noted as 2026-12-20 08:00 CST, prize pool $2.01):

- [ ] Repository must be created after the task start time; check the
      required creation window and whether an existing repository may
      be reused.
- [ ] Required entry point / file layout (assumed here: `main.py` at
      the repository root, run with Python 3.13, stdin/stdout as
      above).
- [ ] Whether tests, README and LICENSE files are required, allowed,
      or ignored; replace the LICENSE copyright holder if a specific
      name is required.
- [ ] How CPU time is measured (total CPU vs wall clock, per-test or
      summed, time limit, number of repetitions), and whether
      multiprocessing or non-stdlib packages are permitted.
- [ ] Commit history / transcript-bundle requirements for the entry.
- [ ] Exact input format guarantees (whitespace, trailing newline,
      whether `N` can differ from the number of values present).

## License

MIT. See [LICENSE](LICENSE).
