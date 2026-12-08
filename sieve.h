/*
 * sieve.h - segmented Sieve of Eratosthenes over 64-bit ranges.
 *
 * All numbers are uint64_t, so any range inside 1 .. 2^64-1 can be sieved.
 * Memory use is independent of the range width: one segment bitset plus the
 * base primes up to sqrt(hi), which always fit in 32 bits.
 */
#ifndef SIEVE_H
#define SIEVE_H

#include <stddef.h>
#include <stdint.h>

/* Return codes of sieve_range(). */
#define SIEVE_OK        0
#define SIEVE_ENOMEM   (-1)   /* a memory allocation failed            */
#define SIEVE_STOPPED   1     /* a callback asked the sieve to stop    */

typedef struct {
    /* Optional: called for every prime in increasing order.
       Return 0 to continue, anything else to stop the sieve. */
    int (*on_prime)(uint64_t p, void *ctx);

    /* Optional: called after each segment with the highest number sieved so far. */
    void (*on_progress)(uint64_t done_hi, void *ctx);

    void *ctx;                      /* passed to both callbacks */

    /* Optional checkpoints: ascending values inside [lo, hi].  On return,
       check_counts[i] = number of primes in [lo, checkpoints[i]]. */
    const uint64_t *checkpoints;
    uint64_t *check_counts;
    size_t ncheck;

    /* Optional, ncheck entries: check_gaps[i] = largest gap q - p between
       consecutive primes p < q of [lo, hi] whose upper prime q lies in
       (checkpoints[i-1], checkpoints[i]]  (for i = 0: [lo, checkpoints[0]]).
       0 if there is no such pair.  May be NULL. */
    uint64_t *check_gaps;

    /* Optional, ncheck entries: check_twins[i] = number of twin pairs
       (p, p+2) with lo <= p and p+2 <= checkpoints[i].  May be NULL. */
    uint64_t *check_twins;

    /* Segment size in bits (one bit per odd number).  0 = automatic.
       Tests set tiny values to exercise segment boundaries. */
    uint64_t segment_bits;
} sieve_opts;

typedef struct {
    uint64_t count;     /* number of primes in [lo, hi]            */
    uint64_t first;     /* smallest prime in range (if count > 0)  */
    uint64_t last;      /* largest prime in range  (if count > 0)  */
    uint64_t max_gap;   /* largest distance between consecutive primes
                           in range (0 if fewer than two primes)   */
    uint64_t max_gap_lo;/* lower prime of the first pair with that gap */
    uint64_t twins;     /* twin pairs (p, p+2) with both in range  */
    uint64_t twin_first;/* p of the smallest twin pair (if twins > 0) */
    uint64_t twin_last; /* p of the largest twin pair  (if twins > 0) */
} sieve_result;

/* floor(sqrt(n)), exact for every 64-bit n. */
uint64_t isqrt_u64(uint64_t n);

/* Sieve the inclusive range [lo, hi].  opts and res may be NULL.
   Returns SIEVE_OK, SIEVE_ENOMEM or SIEVE_STOPPED. */
int sieve_range(uint64_t lo, uint64_t hi, const sieve_opts *opts, sieve_result *res);

#endif /* SIEVE_H */
