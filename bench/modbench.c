/*
 * modbench.c - micro-benchmark: cost of reducing a window origin modulo
 *              each base prime, with 64-bit and 128-bit origins.
 *
 * Sieving a window that starts at x needs, for every base prime p, the
 * first multiple of p in the window, i.e. x mod p.  Today x < 2^64, so this
 * is a 64-by-64 modulo.  A 128-bit version of the sieve would need x mod p
 * with x up to 2^128: a 128-by-64 modulo, which GCC and Clang compile into a
 * call to __umodti3.  That routine needs one hardware division when the high
 * 64 bits of x are below p (x near 2^80 here), two otherwise (x near 2^127).
 *
 * The moduli are odd numbers just below 2^40, the size of the base primes
 * needed for windows near 2^80.  Only the timing matters, so they need not
 * be prime.
 *
 *   make bench                      build and run with the default count
 *   bench/modbench [COUNT]          COUNT reductions per case (default 2e8)
 *
 * See bench/README.md for indicative results.
 */
#define _POSIX_C_SOURCE 200809L

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

__extension__ typedef unsigned __int128 u128;   /* GCC/Clang extension */

#define DEFAULT_COUNT 200000000ULL
#define P0            (((uint64_t)1 << 40) - 1)  /* largest modulus; then P0-2, P0-4, ... */

/* Origins are read through volatile objects so that the compiler cannot
   specialize the loops for a known constant. */
static volatile uint64_t origin64  = 18446744073709551557ULL;  /* 2^64 - 59 */
static volatile uint64_t origin_hi[2] = { (uint64_t)1 << 16,    /* x ~ 2^80  */
                                          (uint64_t)1 << 63 };  /* x ~ 2^127 */
static volatile uint64_t origin_lo = 12345;

static double now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

/* n reductions x mod p for p = P0, P0-2, ...  Returns nanoseconds per
   reduction; the remainders are added to *sum so the loop is not removed. */
static double time64(uint64_t x, uint64_t n, uint64_t *sum)
{
    uint64_t acc = 0, p = P0;
    double t0 = now();
    for (uint64_t i = 0; i < n; i++, p -= 2)
        acc += x % p;
    double t = now() - t0;
    *sum += acc;
    return t / (double)n * 1e9;
}

static double time128(u128 x, uint64_t n, uint64_t *sum)
{
    uint64_t acc = 0, p = P0;
    double t0 = now();
    for (uint64_t i = 0; i < n; i++, p -= 2)
        acc += (uint64_t)(x % p);
    double t = now() - t0;
    *sum += acc;
    return t / (double)n * 1e9;
}

int main(int argc, char **argv)
{
    uint64_t n = DEFAULT_COUNT, sum = 0;
    if (argc > 1) {
        char *end;
        n = strtoull(argv[1], &end, 10);
        if (*end || n == 0 || n > P0 / 2) {      /* keep every modulus positive */
            fprintf(stderr, "usage: %s [COUNT]   (1 <= COUNT <= %" PRIu64 ")\n",
                    argv[0], P0 / 2);
            return 2;
        }
    }

    u128 x80  = ((u128)origin_hi[0] << 64) | origin_lo;
    u128 x127 = ((u128)origin_hi[1] << 64) | origin_lo;

    printf("x mod p for %" PRIu64 " odd moduli p just below 2^40:\n", n);
    printf("  x < 2^64,   64-by-64 modulo  : %5.2f ns\n", time64(origin64, n, &sum));
    printf("  x ~ 2^80,  128-by-64 modulo  : %5.2f ns\n", time128(x80, n, &sum));
    printf("  x ~ 2^127, 128-by-64 modulo  : %5.2f ns\n", time128(x127, n, &sum));
    printf("  (checksum %016" PRIx64 ")\n", sum);
    return 0;
}
