# primes: OpenMP version

The same program as `../primes`, with the segmented sieve parallelized using
OpenMP. It takes the same options, plus `-j T` for the number of threads, and
prints the same report: every count, gap, twin pair and table is identical.
Only the `Sieve time` line differs.

| File | Role |
|---|---|
| `sieve_omp.c` | Copy of `../sieve.c` with the multi-segment loop of `sieve_range()` parallelized. Same interface (`../sieve.h`). |
| `../main.c` | Shared with the serial build. Compiled with OpenMP (as `omp/main_omp.o`), it adds the `-j T` option; the serial `primes` neither shows nor accepts `-j`. |

`diff sieve.c omp/sieve_omp.c` (from the top folder) shows every difference.
Any fix to `sieve.c` must also go into `sieve_omp.c`.

## Build, run, test

```
make omp                                  # builds omp/primes_omp
./omp/primes_omp -f 2e12                  # one thread per core (OpenMP default)
./omp/primes_omp -j 4 1e11                # 4 threads
OMP_NUM_THREADS=4 ./omp/primes_omp 1e11   # the same, through the environment
make test-omp                             # unit tests (1 thread, then all cores) + command-line tests
BIN=./omp/primes_omp ./test.sh --long     # adds pi(10^9) and pi(10^10)
```

Number of threads: `-j T` (1 to 1024) if given, else `OMP_NUM_THREADS`, else
one per core. The sieve may use fewer: never more than there are segments,
and fewer when the segment buffers would exceed the memory budget (see the
thread cap below).

It needs a compiler with OpenMP support. GCC and Clang use `-fopenmp`; for
another flag, override `OMPFLAGS`, e.g. `make omp OMPFLAGS=-fopenmp=libomp`.
Compiled without OpenMP, the pragmas are ignored and `sieve_omp.c` runs
serially with the same results.

## How it works

### Where the time goes

Each segment (2^21 bits = 2^22 integers by default) goes through two phases.
Timed separately in the serial program:

| N | crossing off multiples | `finish_segment()` |
|---:|---:|---:|
| 10^9  | 0.60 s (95 %) | 0.03 s (5 %) |
| 10^10 | 6.39 s (95 %) | 0.34 s (5 %) |

- **Crossing off** (`fill_ones()` + `cross_off()` for every base prime) is
  95 % of the work. Once the base primes are known, segments are
  independent, so this part is parallel.
- **`finish_segment()`** carries state from one segment to the next: the
  running counts, the previous prime (for gaps that straddle a segment
  boundary), the twin-pair carry bit, the checkpoint counts and gaps, the
  order of primes for `-l`/`-t`, and progress reporting. It is inherently
  sequential, but at 5 % it can overlap with other threads' sieving.

### The parallel loop

`sieve_range()` in `sieve_omp.c` (multi-segment case):

```c
#pragma omp parallel num_threads(nthreads)
{
    uint64_t *bits = malloc(seg_bytes);              /* one buffer per thread */

    #pragma omp for ordered schedule(dynamic, 1)
    for (uint64_t si = 0; si < nseg; si++) {
        ...                                          /* segment si: off, nb, s_lo */
        #pragma omp atomic read
        cur = rc;
        if (cur == SIEVE_OK && bits) {               /* parallel: ~95 % of the work */
            fill_ones(bits, nb);
            for (size_t i = 0; i < base.n && base.p[i] <= r; i++)
                cross_off(bits, nb, s_lo, base.p[i]);
        }
        #pragma omp ordered                          /* in segment order */
        {
            if (rc == SIEVE_OK) {
                int r2 = bits ? finish_segment(&st, bits, nb, s_lo) : SIEVE_ENOMEM;
                #pragma omp atomic write
                rc = r2;
            }
        }
    }
    free(bits);
}
```

Design notes:

- **`finish_segment()` is unchanged.** Running it inside an `ordered` region,
  once per segment and in segment order, keeps every sequential subtlety
  intact (boundary gaps, twin carry, checkpoints, listing order) with no new
  merging logic.
- **The loop runs over the segment index `si`**, not the offset as in the
  serial loop. An OpenMP loop needs an iteration count known in advance.
- **`schedule(dynamic, 1)`** hands out one segment at a time. A thread that
  falls behind (another process on its core, a lower clock) delays only its
  own segment.
- **The base primes are computed once, before the parallel region**, and are
  only read inside it. The base-prime sieve (3 .. sqrt(hi)) is itself a call
  to `sieve_range()`. It is not nested in the region, so for large `hi` it
  runs in parallel too, and `ordered` keeps its primes in increasing order.
- **Each thread allocates its own segment buffer.** At the default size
  (256 KiB) it stays in the thread's own L2 cache.
- **Stopping early:** an OpenMP loop cannot `break`. When a callback asks to
  stop (`on_prime` returning nonzero) or a buffer cannot be allocated, `rc`
  leaves `SIEVE_OK` and the remaining iterations skip their work. `rc` is
  written only inside the ordered region and read atomically outside it.
- **Thread cap (`choose_threads()`):**
  - no more threads than segments;
  - per-thread buffers limited to `SEGMENT_MEMORY_BUDGET` (1 GiB) in total.

  Segments grow to about sqrt(hi)/2 bits, i.e. up to 256 MiB near 2^64. For
  a wide window there the cap allows 4 threads instead of 6. Observed:
  `-s 18446744000000000000 18446744073709551615` ran at 400 % CPU with
  about 1.8 GiB resident: 4 × 256 MiB of segment buffers plus about
  775 MiB for the table of 203 million base primes below 2^32.
- **Ranges that fit in one segment keep the serial path.** They stream the
  base primes straight into that segment, as before. Only the base-prime
  sieve behind it may run in parallel.

### Why not more

- **Removing the `ordered` hand-off.** Each thread would produce a
  per-segment summary (counts, first and last prime, largest inner gap,
  edge bits, checkpoint prefixes) and a sequential pass would merge them.
  This would remove the wait at the hand-off, at most about a fifth of the
  6-thread run time here (1.76 s vs 1.42 s at 10^10, see below). But it re-implements the boundary logic of `finish_segment()`,
  and `-l`/`-t` still need ordering. Not worth the complexity.
- **Single-thread speedups that multiply with threads:**
  - pre-sieving the small primes 3, 5, 7, 11, 13 by copying a precomputed
    pattern would remove roughly a third of the crossing-off operations
    (estimated, not measured);
  - a mod-30 wheel would save more, but changes the bit layout that the
    twin-pair and gap code rely on.

## Performance

Machine: Intel Core 5 320, WSL2 VM with 6 cores (1 thread per core,
3 MiB L2 each, 6 MiB L3), GCC 15.2, `-O3`.

`primes 1e10` (serial: 6.94 s):

| Threads | Sieve time | Speedup |
|---:|---:|---:|
| 1 | 7.21 s | 0.96× |
| 2 | 3.62 s | 1.91× |
| 3 | 2.92 s | 2.38× |
| 4 | 2.20 s | 3.15× |
| 5 | 1.92 s | 3.62× |
| 6 | 1.76 s | 3.93× |

Larger runs, 6 threads:

| N | Serial | OpenMP | Speedup |
|---:|---:|---:|---:|
| 10^11 | 74.2 s | 19.9 s | 3.73× |
| 2·10^12 | 1648.1 s (27m 28s) | 443.6 s (7m 23s) | 3.72× |

Why about 4× and not 6×:

- **The hardware.** A test build that only crosses off on 6 threads (no
  `finish_segment()`, no `ordered`) peaked at 4.8× at 10^10. All cores busy
  means lower clocks, a shared L3 and WSL scheduling.
- **The `ordered` hand-off** costs the rest (1.76 s vs 1.42 s): a thread
  that finishes its segment early waits for its turn.
- **One thread** is about 4 % slower than the serial build (OpenMP loop and
  ordering overhead).

## Indicative output (primes up to 2e12, 6 threads)

The report matches the serial one in `../README.md` line for line, except
the sieve time.

```
$ ./omp/primes_omp -f 2e12

Sieve of Eratosthenes (segmented, 64-bit)
  Range            : 1 .. 2,000,000,000,000
  Integers checked : 2,000,000,000,000
  Primes found     : 73,301,896,139  (3.6651 %)
  Composites       : 1,926,698,103,860  (96.3349 %)
  Neither          : 1  (the number 1)
  Smallest prime   : 2
  Largest prime    : 1,999,999,999,981
  Largest gap      : 602  (between consecutive primes 1,968,188,556,461 and 1,968,188,557,063)
  Average gap      : 27.28  (largest = 22.06 x average)
  Twin prime pairs : 3,552,770,943  (0.1776 % of integers checked)
  Primes in pairs  : 7,105,541,885  (9.6935 % of the primes)
  Smallest pair    : 3 and 5
  Largest pair     : 1,999,999,999,847 and 1,999,999,999,849
  Twin estimate    : 3,552,817,064.54  (Hardy-Littlewood; found / estimate = 1.0000)
  Sieve time       : 443.6 s  (7m 23s)

Distribution  (pi(x) = primes <= x; Prime Number Theorem: pi(x) ~ x/ln x;
               max gap = largest gap between consecutive primes <= x)
                   x           pi(x)   % of x             x/ln x  pi(x)/(x/ln x)  max gap
                  10               4  40.0000               4.34          0.9210        2
                 100              25  25.0000              21.71          1.1513        8
               1,000             168  16.8000             144.76          1.1605       20
              10,000           1,229  12.2900           1,085.74          1.1320       36
             100,000           9,592   9.5920           8,685.89          1.1043       72
           1,000,000          78,498   7.8498          72,382.41          1.0845      114
          10,000,000         664,579   6.6458         620,420.69          1.0712      154
         100,000,000       5,761,455   5.7615       5,428,681.02          1.0613      220
       1,000,000,000      50,847,534   5.0848      48,254,942.43          1.0537      282
      10,000,000,000     455,052,511   4.5505     434,294,481.90          1.0478      354
     100,000,000,000   4,118,054,813   4.1181   3,948,131,653.67          1.0430      464
   1,000,000,000,000  37,607,912,018   3.7608  36,191,206,825.27          1.0391      540
   2,000,000,000,000  73,301,896,139   3.6651  70,611,075,992.23          1.0381      602

Twin primes  (pi2(x) = twin pairs (p, p+2) with p+2 <= x; Hardy-Littlewood:
               pi2(x) ~ 2 C2 * integral from 2 to x of dt/(ln t)^2, C2 = 0.6601618...)
                   x         pi2(x)   % of x          estimate  pi2(x)/estimate
                  10              2  20.0000              4.84           0.4135
                 100              8   8.0000             13.54           0.5910
               1,000             35   3.5000             45.80           0.7643
              10,000            205   2.0500            214.21           0.9570
             100,000          1,224   1.2240          1,248.71           0.9802
           1,000,000          8,169   0.8169          8,248.03           0.9904
          10,000,000         58,980   0.5898         58,753.82           1.0038
         100,000,000        440,312   0.4403        440,367.79           0.9999
       1,000,000,000      3,424,506   0.3425      3,425,308.16           0.9998
      10,000,000,000     27,412,679   0.2741     27,411,416.53           1.0000
     100,000,000,000    224,376,048   0.2244    224,368,864.68           1.0000
   1,000,000,000,000  1,870,585,220   0.1871  1,870,559,866.83           1.0000
   2,000,000,000,000  3,552,770,943   0.1776  3,552,817,064.54           1.0000
```
