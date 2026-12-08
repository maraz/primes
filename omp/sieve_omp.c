/*
 * sieve_omp.c - segmented Sieve of Eratosthenes over 64-bit ranges,
 *               parallelized with OpenMP.
 *
 * Same interface (../sieve.h) and same results as ../sieve.c, of which this
 * is a copy.  Only the multi-segment loop of sieve_range() differs: segments
 * are sieved in parallel, one per thread at a time, and finished in order.
 * See omp/README.md.  Keep the rest in step with ../sieve.c
 * (`diff sieve.c omp/sieve_omp.c` shows every difference).
 *
 * Built without OpenMP support the pragmas are ignored and the code runs
 * serially, with the same results.
 *
 * Only odd numbers are stored, one bit each: bit k of a segment that starts
 * at the odd number s_lo stands for s_lo + 2k.  The prime 2 is handled apart.
 *
 * Overflow rules followed throughout:
 *   - ranges are inclusive, so hi = 2^64-1 never needs hi+1;
 *   - multiples are located and stepped as offsets inside the current
 *     segment, never as absolute values that could wrap past 2^64-1;
 *   - base primes are <= isqrt(2^64-1) = 2^32-1, so p*p always fits.
 */
#include "sieve.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

_Static_assert(sizeof(size_t) >= 8, "a 64-bit size_t is required");

/* Default segment: 2^21 bits = 256 KiB, covering 2^22 integers.  Small
   enough to stay in L2 cache, large enough that locating each base prime's
   first multiple (one division per prime per segment) stays cheap. */
#define DEFAULT_SEGMENT_BITS ((uint64_t)1 << 21)

/* Each thread owns one segment buffer.  Segments grow to about sqrt(hi)/2
   bits, i.e. up to 256 MiB near 2^64, so the number of threads is capped to
   keep the buffers within this much memory in total. */
#define SEGMENT_MEMORY_BUDGET ((uint64_t)1 << 30)    /* 1 GiB */

/* Largest possible gap between two primes held in the same 64-bit word
   (bits 0 and 63 stand for numbers 2*63 apart). */
#define MAX_WORD_GAP 126

uint64_t isqrt_u64(uint64_t n)
{
    uint64_t r = (uint64_t)sqrtl((long double)n);   /* estimate; corrected below */
    if (r > UINT32_MAX)
        r = UINT32_MAX;                             /* isqrt(2^64-1) = 2^32-1 */
    while (r * r > n)
        r--;
    while (r < UINT32_MAX && (r + 1) * (r + 1) <= n)
        r++;
    return r;
}

/* Segment size: the default, or about sqrt(hi) numbers if that is larger, so
   that the per-segment division cost stays small next to the sieving work. */
static uint64_t auto_segment_bits(uint64_t hi)
{
    uint64_t want = isqrt_u64(hi) / 2 + 1;
    want = (want + 63) & ~(uint64_t)63;
    return want > DEFAULT_SEGMENT_BITS ? want : DEFAULT_SEGMENT_BITS;
}

/* Set the first nb bits, clear the unused tail of the last word. */
static void fill_ones(uint64_t *bits, uint64_t nb)
{
    uint64_t words = (nb + 63) / 64;
    memset(bits, 0xFF, words * sizeof *bits);
    if (nb & 63)
        bits[words - 1] = ((uint64_t)1 << (nb & 63)) - 1;
}

/*
 * Twin pairs.  Bit j stands for s_lo + 2j, so a twin pair (q-2, q) is two
 * adjacent set bits, and y = x & ((x << 1) | carry) marks the upper member q
 * of every pair in the word x.  carry is the bit just below bit 0: bit 63 of
 * the previous word, or for word 0 whether s_lo - 2 is a prime in range.
 */
static inline uint64_t twin_marks(uint64_t x, uint64_t carry)
{
    return x & ((x << 1) | carry);
}

/* Primes and twin pairs (by upper member) among bits 0..k (inclusive). */
static void prefix_counts(const uint64_t *bits, uint64_t k, uint64_t carry,
                          uint64_t *primes, uint64_t *twins)
{
    uint64_t np = 0, nt = 0, full = k >> 6;
    for (uint64_t w = 0; w < full; w++) {
        uint64_t x = bits[w];
        np += (uint64_t)__builtin_popcountll(x);
        nt += (uint64_t)__builtin_popcountll(twin_marks(x, carry));
        carry = x >> 63;
    }
    unsigned r = (unsigned)(k & 63);
    uint64_t mask = (r == 63) ? ~(uint64_t)0 : (((uint64_t)1 << (r + 1)) - 1);
    uint64_t x = bits[full] & mask;
    np += (uint64_t)__builtin_popcountll(x);
    nt += (uint64_t)__builtin_popcountll(twin_marks(x, carry));
    *primes = np;
    *twins = nt;
}

/*
 * Clear the odd multiples m >= p*p of the odd prime p inside the segment of
 * nb odd numbers starting at the odd number s_lo.  Works with the offset
 * delta = m - s_lo, which is bounded by the segment span, so nothing wraps.
 */
static void cross_off(uint64_t *bits, uint64_t nb, uint64_t s_lo, uint64_t p)
{
    uint64_t span = 2 * (nb - 1);          /* s_hi - s_lo */
    uint64_t sq = p * p;                   /* p <= 2^32-1, so this fits */
    uint64_t delta;

    if (sq >= s_lo) {
        delta = sq - s_lo;                 /* both odd: delta is even */
    } else {
        uint64_t rem = s_lo % p;
        delta = rem ? p - rem : 0;         /* s_lo + delta is a multiple of p */
        if (delta & 1)
            delta += p;                    /* make the multiple odd */
    }
    if (delta > span)
        return;                            /* no multiple in this segment */

    /* consecutive odd multiples are 2p apart, i.e. p bits apart */
    for (uint64_t k = delta / 2; k < nb; k += p)
        bits[k >> 6] &= ~((uint64_t)1 << (k & 63));
}

/* State shared by the segments of one sieve_range() call. */
typedef struct {
    const sieve_opts *opts;
    sieve_result *res;
    size_t ci;                             /* next checkpoint to count   */
    size_t gi;                             /* checkpoint interval of the
                                              current prime, for gaps    */
} run_state;

/*
 * Count, record checkpoints, track gaps, report and emit the primes of a
 * finished segment.  Primes are walked in increasing order; the previous
 * prime is carried across segments in res->last, so a gap that straddles
 * a segment boundary is measured like any other.
 */
static int finish_segment(run_state *st, const uint64_t *bits, uint64_t nb, uint64_t s_lo)
{
    const sieve_opts *o = st->opts;
    sieve_result *res = st->res;
    uint64_t words = (nb + 63) / 64;
    uint64_t s_hi = s_lo + 2 * (nb - 1);
    uint64_t before = res->count, tw_before = res->twins;
    uint64_t seg_count = 0, seg_twins = 0;

    /* The odd number below this segment, s_lo - 2, pairs with bit 0 if it
       was the last prime found (it lies in range then).  s_lo >= 3. */
    uint64_t carry0 = (before && res->last == s_lo - 2) ? 1 : 0;
    uint64_t carry = carry0, last_w = 0, last_y = 0;
    for (uint64_t w = 0; w < words; w++) {
        uint64_t x = bits[w], y = twin_marks(x, carry);
        carry = x >> 63;
        seg_count += (uint64_t)__builtin_popcountll(x);
        seg_twins += (uint64_t)__builtin_popcountll(y);
        last_w = y ? w : last_w;                   /* branch-free: cmov */
        last_y = y ? y : last_y;
    }
    if (seg_twins) {
        if (tw_before == 0) {                      /* the very first pair */
            carry = carry0;
            for (uint64_t w = 0; w < words; w++) {
                uint64_t x = bits[w], y = twin_marks(x, carry);
                carry = x >> 63;
                if (y) {
                    res->twin_first = s_lo + 2 * (w * 64 + (uint64_t)__builtin_ctzll(y)) - 2;
                    break;
                }
            }
        }
        res->twin_last = s_lo + 2 * (last_w * 64 + 63 - (uint64_t)__builtin_clzll(last_y)) - 2;
    }
    res->twins = tw_before + seg_twins;

    if (o) {
        while (st->ci < o->ncheck && o->checkpoints[st->ci] <= s_hi) {
            uint64_t c = o->checkpoints[st->ci];
            uint64_t n = before, t = tw_before;
            if (c >= s_lo) {
                uint64_t pn, tn;
                prefix_counts(bits, (c - s_lo) / 2, carry0, &pn, &tn);
                n += pn;
                t += tn;
            }
            o->check_counts[st->ci] = n;
            if (o->check_twins)
                o->check_twins[st->ci] = t;
            st->ci++;
        }
    }

    if (seg_count) {
        /* Hot loop: all state in locals, so stores to gaps[] (uint64_t, the
           same type as size_t here) do not force reloads of the rest. */
        int (*emit)(uint64_t, void *) = o ? o->on_prime : NULL;
        void *ctx = o ? o->ctx : NULL;
        uint64_t *gaps = o ? o->check_gaps : NULL;
        const uint64_t *cps = o ? o->checkpoints : NULL;
        size_t ncheck = o ? o->ncheck : 0;
        size_t gi = st->gi;
        uint64_t next_cp = (gaps && gi < ncheck) ? cps[gi] : UINT64_MAX;
        uint64_t best = res->max_gap, best_lo = res->max_gap_lo;
        /* Max gap of the current checkpoint interval; with no interval to
           fill it simply follows the overall maximum. */
        uint64_t cur = (gaps && gi < ncheck) ? gaps[gi] : best;
        uint64_t prev;

        if (before) {
            prev = res->last;
        } else {                                    /* very first prime: no gap yet */
            uint64_t w = 0;
            while (!bits[w])
                w++;
            prev = s_lo + 2 * (w * 64 + (uint64_t)__builtin_ctzll(bits[w]));
            res->first = prev;                      /* the loop sees it with gap 0 */
        }

        for (uint64_t w = 0; w < words; w++) {
            uint64_t x = bits[w];
            if (!x)
                continue;
            uint64_t base = s_lo + 128 * w;         /* number for bit 0 of word w */
            uint64_t q_hi = base + 2 * (63 - (uint64_t)__builtin_clzll(x));

            /*
             * Fast path.  Two primes in one word are at most 2*63 = MAX_WORD_GAP
             * apart, so once this interval's maximum is at least that, gaps
             * inside the word cannot win; only the gap from the previous prime
             * to the word's lowest prime matters.  Taken when no listing is
             * wanted and the whole word lies in the current checkpoint interval.
             */
            if (!emit && cur >= MAX_WORD_GAP && q_hi <= next_cp) {
                uint64_t q = base + 2 * (uint64_t)__builtin_ctzll(x);
                uint64_t g = q - prev;
                if (g > cur)
                    cur = g;
                if (g > best) {
                    best = g;
                    best_lo = prev;
                }
                prev = q_hi;
                continue;
            }

            /* Slow path: every prime of the word in turn. */
            while (x) {
                uint64_t q = s_lo + 2 * (w * 64 + (uint64_t)__builtin_ctzll(x));
                uint64_t g = q - prev;
                x &= x - 1;
                if (q > next_cp) {                  /* entered a later checkpoint interval */
                    gaps[gi] = cur;
                    while (gi < ncheck && cps[gi] < q)
                        gi++;
                    next_cp = gi < ncheck ? cps[gi] : UINT64_MAX;
                    cur = gi < ncheck ? gaps[gi] : best;
                }
                if (g > cur)
                    cur = g;
                if (g > best) {                     /* strict: keep first occurrence */
                    best = g;
                    best_lo = prev;
                }
                prev = q;
                if (emit && emit(q, ctx))
                    return SIEVE_STOPPED;
            }
        }
        if (gaps && gi < ncheck)
            gaps[gi] = cur;
        st->gi = gi;
        res->max_gap = best;
        res->max_gap_lo = best_lo;
        res->last = prev;
    }
    res->count = before + seg_count;

    if (o && o->on_progress)
        o->on_progress(s_hi, o->ctx);
    return SIEVE_OK;
}

/* --- base primes ------------------------------------------------------- */

typedef struct {
    uint32_t *p;
    size_t n, cap;
} prime_vec;

static int push_prime(uint64_t p, void *ctx)
{
    prime_vec *v = ctx;
    if (v->n == v->cap) {
        size_t cap = v->cap ? v->cap * 2 : 1024;
        uint32_t *q = realloc(v->p, cap * sizeof *q);
        if (!q)
            return 1;                      /* stops the base sieve */
        v->p = q;
        v->cap = cap;
    }
    v->p[v->n++] = (uint32_t)p;
    return 0;
}

typedef struct {
    uint64_t *bits;
    uint64_t nb, s_lo;
} cross_ctx;

static int cross_prime(uint64_t p, void *ctx)
{
    cross_ctx *c = ctx;
    cross_off(c->bits, c->nb, c->s_lo, p);
    return 0;
}

/* --- threads ----------------------------------------------------------- */

/* Threads for nseg segments of seg_bytes each: as many as OpenMP allows
   (OMP_NUM_THREADS, by default one per core), but no more than there are
   segments, nor than SEGMENT_MEMORY_BUDGET can hold buffers for. */
static int choose_threads(uint64_t nseg, uint64_t seg_bytes)
{
#ifdef _OPENMP
    uint64_t t = (uint64_t)omp_get_max_threads();
#else
    uint64_t t = 1;
#endif
    uint64_t by_mem = SEGMENT_MEMORY_BUDGET / seg_bytes;
    if (t > nseg)
        t = nseg;
    if (t > by_mem)
        t = by_mem;
    return t ? (int)t : 1;
}

/* --- main entry -------------------------------------------------------- */

int sieve_range(uint64_t lo, uint64_t hi, const sieve_opts *opts, sieve_result *res)
{
    sieve_result local;
    if (!res)
        res = &local;
    memset(res, 0, sizeof *res);
    if (lo == 0)
        lo = 1;                            /* 0 is not prime */
    if (lo > hi)
        return SIEVE_OK;

    run_state st = { opts, res, 0, 0 };
    if (opts && opts->check_gaps)
        memset(opts->check_gaps, 0, opts->ncheck * sizeof *opts->check_gaps);

    /* Odd numbers to sieve: odd_lo .. odd_hi (1 is skipped: not prime). */
    uint64_t odd_lo = (lo < 3) ? 3 : (lo | 1);
    int have_odd = odd_lo <= hi;
    uint64_t odd_hi = (hi & 1) ? hi : hi - 1;

    /* Checkpoints below the first odd candidate can only contain the prime 2
       (and no twin pair: the smallest is (3, 5)). */
    if (opts) {
        while (st.ci < opts->ncheck &&
               (!have_odd || opts->checkpoints[st.ci] < odd_lo)) {
            uint64_t c = opts->checkpoints[st.ci];
            opts->check_counts[st.ci] = (lo <= 2 && c >= 2) ? 1 : 0;
            if (opts->check_twins)
                opts->check_twins[st.ci] = 0;
            st.ci++;
        }
    }

    /* The only even prime. */
    if (lo <= 2 && hi >= 2) {
        res->count = 1;
        res->first = res->last = 2;
        if (opts && opts->on_prime && opts->on_prime(2, opts->ctx))
            return SIEVE_STOPPED;
    }
    if (!have_odd)
        return SIEVE_OK;

    uint64_t m = (odd_hi - odd_lo) / 2 + 1;           /* odd numbers to sieve */
    uint64_t seg_bits = (opts && opts->segment_bits) ? opts->segment_bits
                                                      : auto_segment_bits(hi);
    uint64_t root = isqrt_u64(odd_hi);                /* largest base prime needed */
    int rc = SIEVE_OK;

    if (m <= seg_bits) {
        /*
         * The whole range fits in one segment.  Stream the base primes
         * straight into it instead of storing them; this keeps narrow
         * windows near 2^64 cheap (no 203-million-prime table).
         */
        uint64_t *bits = malloc(((m + 63) / 64) * sizeof *bits);
        if (!bits)
            return SIEVE_ENOMEM;
        fill_ones(bits, m);
        if (root >= 3) {
            cross_ctx cc = { bits, m, odd_lo };
            sieve_opts bo = { 0 };
            bo.on_prime = cross_prime;
            bo.ctx = &cc;
            int r = sieve_range(3, root, &bo, NULL);
            if (r != SIEVE_OK) {
                free(bits);
                return SIEVE_ENOMEM;
            }
        }
        rc = finish_segment(&st, bits, m, odd_lo);
        free(bits);
    } else {
        /* Several segments: keep the base primes in a table and reuse them. */
        prime_vec base = { 0 };
        if (root >= 3) {
            sieve_opts bo = { 0 };
            bo.on_prime = push_prime;
            bo.ctx = &base;
            if (sieve_range(3, root, &bo, NULL) != SIEVE_OK) {
                free(base.p);
                return SIEVE_ENOMEM;
            }
        }
        /*
         * Parallel part.  With the base primes known, segments are
         * independent: each thread crosses off one segment at a time in its
         * own buffer (about 95 % of the work).  finish_segment() carries
         * state from one segment to the next (counts, the previous prime for
         * gaps, the twin-pair carry bit, checkpoints, listing order,
         * progress), so it runs unchanged inside an ordered region: once per
         * segment, in segment order, overlapping other threads' sieving.
         *
         * schedule(dynamic, 1) hands out one segment at a time, so a thread
         * that falls behind delays only its own segment.  An OpenMP loop
         * cannot break early: once rc is no longer SIEVE_OK (a callback asked
         * to stop, or a buffer could not be allocated) the remaining
         * iterations skip their work.  rc is written only inside the ordered
         * region; outside it, it is read atomically.
         */
        uint64_t seg_bytes = ((seg_bits + 63) / 64) * sizeof(uint64_t);
        uint64_t nseg = (m + seg_bits - 1) / seg_bits;
        int nthreads = choose_threads(nseg, seg_bytes);

        #pragma omp parallel num_threads(nthreads)
        {
            uint64_t *bits = malloc(seg_bytes);          /* one per thread */

            #pragma omp for ordered schedule(dynamic, 1)
            for (uint64_t si = 0; si < nseg; si++) {
                /* off < m, so 2*off never overflows. */
                uint64_t off = si * seg_bits;
                uint64_t nb = (m - off < seg_bits) ? m - off : seg_bits;
                uint64_t s_lo = odd_lo + 2 * off;
                int cur;

                #pragma omp atomic read
                cur = rc;
                if (cur == SIEVE_OK && bits) {
                    uint64_t r = isqrt_u64(s_lo + 2 * (nb - 1));
                    fill_ones(bits, nb);
                    for (size_t i = 0; i < base.n && base.p[i] <= r; i++)
                        cross_off(bits, nb, s_lo, base.p[i]);
                }

                #pragma omp ordered
                {
                    if (rc == SIEVE_OK) {
                        int r2 = bits ? finish_segment(&st, bits, nb, s_lo)
                                      : SIEVE_ENOMEM;
                        #pragma omp atomic write
                        rc = r2;
                    }
                }
            }
            free(bits);
        }
        free(base.p);
    }

    /* Checkpoints past the last odd number (i.e. an even hi). */
    if (opts && rc == SIEVE_OK) {
        while (st.ci < opts->ncheck) {
            opts->check_counts[st.ci] = res->count;
            if (opts->check_twins)
                opts->check_twins[st.ci] = res->twins;
            st.ci++;
        }
    }
    return rc;
}
