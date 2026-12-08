# Next ideas

## Support for very large numbers (up to 2^128): tentative plan

Status: tentative, nothing implemented yet (discussed 2026-12-08).
Figures are marked *measured* (this machine: Intel Core 5 320, WSL2,
6 cores, GCC 15.2) or *estimate*.

### Goal and scope

- **Goal:** study windows (`-s START N`) near numbers up to 2^128, for
  example prime counts, gaps and twin-pair density near 10^30.
- **Out of scope: counting from 1.** It is out of reach long before 2^64.
  At the measured 6-thread rate of about 4.5·10^9 integers/s (2·10^12 in
  443.6 s, *measured*), sieving 1 .. 2^64 would take about 130 years.
- **The hard part is not 128-bit arithmetic.** It is how many base primes a
  sieve needs (next section).

### The constraint: base primes up to sqrt(X)

An exact sieve of a window near X needs every prime up to sqrt(X). Near
2^128 that means every prime below 2^64. For a narrow window, generating
the base primes is almost all of the cost:

| Window near | Base primes up to | Time to generate them, 6 threads |
|---|---|---|
| 2^64 (today) | 2^32 | about 1 s (*measured*: 0.93 s for 1 .. 2^32, 4 threads) |
| 2^80 ≈ 1.2·10^24 | 2^40 | about 4 min (*estimate*) |
| 2^90 ≈ 1.2·10^27 | 2^45 | about 2 h (*estimate*) |
| 2^100 ≈ 1.3·10^30 | 2^50 | about 3 days (*estimate*) |
| 2^128 | 2^64 | about 130 years (*estimate*) |

Estimates are extrapolated from the measured rate.

What does *not* limit it: the extra 128-bit arithmetic.
- Each base prime needs `x mod p`, where x is the start of the window.
  With a 128-bit x this takes 2.3–8.5 ns (*measured*, see
  [bench/README.md](bench/README.md)).
- That is small next to generating the base primes: 41,203,088,796
  reductions for the base primes below 2^40 take about 2–3 minutes on one
  thread.

Second limit: memory.
- Above 2^64, the base primes no longer fit in a table: there are
  4.1·10^10 primes below 2^40, hundreds of GB.
- So they must be streamed: generated in chunks and applied to the window
  as they come out, as the single-segment path of `sieve_range()` already
  does.
- The whole window must then be in memory at once. 1 GiB of bits holds a
  window of about 1.7·10^10 integers. Wider windows need several passes,
  each regenerating the base primes.

### Building blocks

**0. Merge `sieve.c` and `omp/sieve_omp.c` first.**
- They differ only in the multi-segment loop, and without `-fopenmp` the
  pragmas are ignored.
- One file can serve both builds, so every later change is made once.

**1. 128-bit window origin with 64-bit offsets (needed in every case).**
- **Representation:** a window is [origin + a, origin + b], with a 128-bit
  origin and a, b < 2^64. Windows wider than 2^64 are useless: no one can
  sieve that many integers.
- **Why it fits:** the sieve already works with offsets inside segments
  (that is how it avoids overflow near 2^64), so its core stays 64-bit.
- **`sieve.h` / `sieve.c`:**
  - New entry point taking the 128-bit origin.
  - Results as offsets: first and last prime, twin pairs, checkpoints.
    Gaps are differences and do not change.
  - The only 128-bit operation in the hot path: `origin mod p` for each
    base prime. The `p*p >= start` comparison must also be done in
    128 bits.
  - Base primes become `uint64_t` instead of `uint32_t`.
  - A 128-bit integer square root.
  - `sieve_range()` stays, as a wrapper with origin 0.
- **`main.c` (the widest change, but mechanical):**
  - Parsing and printing: `strtoull` and `printf` do not handle
    `__int128`, so both need own routines.
  - Buffers: 2^128 − 1 printed with commas is 51 characters, more than the
    48-character format buffers and table cells.
  - `real()` converts through `uint64_t` and must change. The estimates
    (`x/ln x`, Hardy-Littlewood) in `long double` are fine, with about
    19 significant digits.
  - `MAX_ROWS` (24): only matters for full-range tables, which are out of
    reach anyway.
- **Compiler:** `__int128` is a GCC/Clang extension. `-pedantic` accepts it
  when declared with `__extension__`, as `tests/ref.h` and
  `bench/modbench.c` do. C23 `unsigned _BitInt(128)` is the standard
  alternative.
- **Tests:**
  - A 128-bit reference. `tests/ref.h` has a 64-bit Miller-Rabin; a
    128-bit one needs 256-bit products, or windows can be cross-checked
    against an independent tool (Python big integers, PARI/GP).
  - An anchor like today's 2^64 − 59 test: 2^128 − 159 is the largest
    prime below 2^128 (checked with a 20-base Miller-Rabin).

**2. Sieve plus primality test (covers the whole 128-bit range).**
- **Method:** sieve the window by the primes up to a fixed bound B (for
  example 2^32), then test each survivor.
- **Survivors:** about e^-γ / ln B of all integers, i.e. 2.5 % for
  B = 2^32 (Mertens).
- **Share of survivors that are prime:** about 70 % near 2^80, 45 % near
  2^127.
- **Tests, by size:**
  - **n < 3.18·10^23 (≈ 2^78):** Miller-Rabin with bases 2..37 (12 bases)
    is proven exact.
  - **n < 3.3·10^24 (≈ 2^81.5):** add base 41 (13 bases), still proven
    (Sorenson & Webster, *Strong pseudoprimes to twelve prime bases*,
    Math. Comp. 2017).
  - **Above that: BPSW** (Miller-Rabin base 2 + strong Lucas test). No
    counterexample is known, and none exists below 2^64, but it is not
    proven. The report would have to say "probable primes"; every count
    is exact today.
- **New code:**
  - 128-bit modular multiplication (256-bit products; Montgomery form with
    64-bit limbs).
  - Miller-Rabin and a strong Lucas test on top of it.
  - Tests against lists of known strong and Lucas pseudoprimes.
- **Unchanged:** `finish_segment()`. Counts, gaps, twin pairs and
  checkpoints are computed from the resulting bitset exactly as today.
- **Speed:** a few µs per test, i.e. minutes per 10^9 integers on 6 cores
  near 2^127 (*estimate*).
- **Also good below 2^81:** for narrow windows near 2^80 it should beat
  generating all base primes up to 2^40 (*estimate*).

**3. Optional: streamed exact sieve, 2^64 to about 2^90.**
- **Method:** stream the base primes up to sqrt(X) into a window held
  entirely in memory.
- **Parallelism:** by chunks of base primes. Threads cross off into the
  shared window, with atomic AND or per-thread copies merged at the end.
- **Worth it only for:** wide windows with proven results above 2^81,
  where block 2 can only give probable primes.

### Suggested order

1. Block 0 (merge the serial and OpenMP sieves).
2. Block 1 (128-bit origin, parsing and printing, tests).
3. Block 2 (deterministic Miller-Rabin up to 2^81, then BPSW above).
4. Block 3 only if wide, proven windows above 2^81 are needed.

A prototype could live in its own folder first, as `omp/` did.

### Open questions

- Are probable primes acceptable above 2^81, and how should the report say
  so (a line in the summary, a marker on each table)?
- Above 2^81: BPSW only, or BPSW plus extra Miller-Rabin bases for more
  confidence?
- Which bound B for the pre-sieve in block 2? Larger B means fewer tests
  but more base primes per window.
- Input: `AeB` already covers 10^30 (`1e30`). Is a `2^k` notation wanted
  too?

## Other ideas

- **Pre-sieve the small primes** 3, 5, 7, 11, 13 by copying a precomputed
  pattern into each segment instead of crossing them off. That removes
  roughly a third of the crossing-off operations (*estimate*) and
  multiplies with the OpenMP speedup.
- **Mod-30 wheel** (8 bits per 30 integers instead of 15): less memory and
  fewer crossings. But it changes the bit layout that the twin-pair and
  gap code rely on, so it is a large rewrite.
- **Report the number of threads actually used** in the OpenMP build.
  `-j` sets the maximum, but the sieve may use fewer (segment count,
  memory cap), so it would have to report it through `sieve_result`.
- **Remove the `ordered` hand-off in the OpenMP loop.** Judged not worth
  it: at most about a fifth of the 6-thread run time, at the cost of
  re-implementing `finish_segment()`'s boundary logic (see
  [omp/README.md](omp/README.md)).
