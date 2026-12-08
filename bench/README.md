# Micro-benchmark: 64-bit vs 128-bit modulo

`modbench.c` measures one cost that a 128-bit version of the sieve would
add: for every base prime p, the sieve finds the first multiple of p in a
window from `x mod p`, where x is the start of the window (once per base
prime and segment; segment sizes grow with sqrt(hi) to amortize this).

- Today x < 2^64, so this is a 64-by-64 modulo.
- With x up to 2^128 it becomes a 128-by-64 modulo (`unsigned __int128`).
  GCC and Clang compile that into a call to `__umodti3`, which needs one
  hardware division when the high 64 bits of x are below p, and two
  otherwise.

The moduli are odd numbers just below 2^40, the size of the base primes for
windows near 2^80. Only the timing matters, so they need not be prime.

## Run

```
make bench                 # builds bench/modbench and runs it (2e8 reductions per case)
./bench/modbench 1000000   # another count
```

## Indicative output

Intel Core 5 320, WSL2 VM with 6 cores, GCC 15.2, `-O3`, single thread:

```
$ ./bench/modbench
x mod p for 200000000 odd moduli p just below 2^40:
  x < 2^64,   64-by-64 modulo  :  2.38 ns
  x ~ 2^80,  128-by-64 modulo  :  3.12 ns
  x ~ 2^127, 128-by-64 modulo  :  6.23 ns
  (checksum df176aa5b9bb1978)
```

Across repeated runs the timings varied noticeably (WSL, turbo clocks):
2.3–3.2 ns (64-bit), 2.6–4.0 ns (x ~ 2^80) and 5.1–8.5 ns (x ~ 2^127).

## What it means for a 128-bit sieve

- **The 128-bit modulo is cheap.** Near 2^80 it costs about the same as
  today's 64-bit one. Near 2^127 it is about twice as expensive, but still
  only a few nanoseconds.
- **Example near 2^80:** there are 41,203,088,796 base primes below 2^40.
  One reduction each takes about 2–3 minutes on one thread, and splits
  across threads.
- **Generating those base primes costs far more:** about 4 minutes on
  6 threads, extrapolated from the 2·10^12 run in `../omp/README.md`.

So the cost of sieving near large x is set by how many base primes are
needed (all primes up to sqrt(x)), not by 128-bit arithmetic.
