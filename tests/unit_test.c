/*
 * unit_test.c - checks sieve.c against independent reference methods.
 */
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ref.h"
#include "sieve.h"

#define SMALL 20000

static int failures, checks;
static uint64_t pi_tab[SMALL + 1];         /* pi_tab[n] = primes <= n, by trial division */
static unsigned char isp[SMALL + 1];       /* isp[n] = n is prime, by trial division     */
static uint64_t tw_tab[SMALL + 1];         /* twin pairs (p, p+2) with p+2 <= n          */

/* Reference: twin pairs with lo <= p and p+2 <= c (c <= SMALL). */
static uint64_t ref_twin_count(uint64_t lo, uint64_t c)
{
    return c >= lo + 1 ? tw_tab[c] - tw_tab[lo + 1] : 0;   /* p+2 <= lo+1 means p < lo */
}

/* Reference: the same pairs, with p of the smallest and largest one. */
static uint64_t ref_twins(uint64_t a, uint64_t b, uint64_t *first, uint64_t *last)
{
    uint64_t n_pairs = 0;
    *first = *last = 0;
    for (uint64_t p = a; p + 2 <= b; p++)
        if (isp[p] && isp[p + 2]) {
            if (!n_pairs)
                *first = p;
            *last = p;
            n_pairs++;
        }
    return n_pairs;
}

/* Reference: largest gap between consecutive primes in [a, b] (b <= SMALL),
   and in *lo the lower prime of its first occurrence. */
static uint64_t ref_gap(uint64_t a, uint64_t b, uint64_t *lo)
{
    uint64_t prev = 0, best = 0;
    *lo = 0;
    for (uint64_t n = a; n <= b; n++) {
        if (!isp[n]) continue;
        if (prev && n - prev > best) {
            best = n - prev;
            *lo = prev;
        }
        prev = n;
    }
    return best;
}

#define CHECK(cond, ...)                                              \
    do {                                                              \
        checks++;                                                     \
        if (!(cond)) {                                                \
            failures++;                                               \
            if (failures <= 20) {                                     \
                printf("  FAIL %s:%d: ", __FILE__, __LINE__);         \
                printf(__VA_ARGS__);                                  \
                printf("\n");                                         \
            }                                                         \
        }                                                             \
    } while (0)

static uint64_t rng_state = 0x9E3779B97F4A7C15ULL;
static uint64_t rng(void)
{
    rng_state ^= rng_state << 13;
    rng_state ^= rng_state >> 7;
    rng_state ^= rng_state << 17;
    return rng_state;
}

/* Collects the primes a sieve emits. */
typedef struct {
    uint64_t *v;
    size_t n, cap;
    size_t stop_after;                     /* 0 = never stop */
} collector;

static int collect(uint64_t p, void *ctx)
{
    collector *c = ctx;
    if (c->n == c->cap) {
        c->cap = c->cap ? 2 * c->cap : 256;
        c->v = realloc(c->v, c->cap * sizeof *c->v);
        if (!c->v) { perror("realloc"); exit(1); }
    }
    c->v[c->n++] = p;
    return c->stop_after && c->n >= c->stop_after;
}

static uint64_t count(uint64_t lo, uint64_t hi, uint64_t seg_bits)
{
    sieve_opts o = { 0 };
    sieve_result r;
    o.segment_bits = seg_bits;
    int rc = sieve_range(lo, hi, &o, &r);
    CHECK(rc == SIEVE_OK, "sieve_range(%" PRIu64 ", %" PRIu64 ") rc=%d", lo, hi, rc);
    return r.count;
}

/* Sieve [lo, hi] listing primes and compare with Miller-Rabin, number by number. */
static void compare_with_mr(const char *name, uint64_t lo, uint64_t hi, uint64_t seg_bits)
{
    collector c = { 0 };
    sieve_opts o = { 0 };
    sieve_result r;
    o.on_prime = collect;
    o.ctx = &c;
    o.segment_bits = seg_bits;
    int before = failures;
    int rc = sieve_range(lo, hi, &o, &r);
    CHECK(rc == SIEVE_OK, "%s: rc=%d", name, rc);

    size_t k = 0;
    uint64_t prev = 0, gap = 0, gap_lo = 0;   /* reference gap from the MR primes */
    uint64_t tw = 0, tw_first = 0, tw_last = 0;  /* reference twin pairs */
    for (uint64_t n = lo; ; n++) {
        if (is_prime_mr(n)) {
            CHECK(k < c.n && c.v[k] == n, "%s: expected prime %" PRIu64, name, n);
            k++;
            if (prev && n - prev > gap) {
                gap = n - prev;
                gap_lo = prev;
            }
            if (prev && n - prev == 2) {
                if (!tw++)
                    tw_first = prev;
                tw_last = prev;
            }
            prev = n;
        }
        if (n == hi) break;
    }
    CHECK(r.twins == tw && (!tw || (r.twin_first == tw_first && r.twin_last == tw_last)),
          "%s: twins %" PRIu64 " (%" PRIu64 "..%" PRIu64 "), want %" PRIu64 " (%" PRIu64 "..%" PRIu64 ")",
          name, r.twins, r.twin_first, r.twin_last, tw, tw_first, tw_last);
    CHECK(k == c.n, "%s: sieve listed %zu primes, Miller-Rabin found %zu", name, c.n, k);
    CHECK(r.count == c.n, "%s: count %" PRIu64 " != listed %zu", name, r.count, c.n);
    if (c.n) {
        CHECK(r.first == c.v[0], "%s: first", name);
        CHECK(r.last == c.v[c.n - 1], "%s: last", name);
    }
    CHECK(r.max_gap == gap && r.max_gap_lo == gap_lo,
          "%s: max gap %" PRIu64 " at %" PRIu64 ", want %" PRIu64 " at %" PRIu64,
          name, r.max_gap, r.max_gap_lo, gap, gap_lo);
    printf("  %-44s %6zu primes %4" PRIu64 " twin pairs  max gap %4" PRIu64 "  %s\n",
           name, c.n, tw, gap, failures == before ? "ok" : "MISMATCH");
    free(c.v);
}

/*
 * Counts, max gap and per-checkpoint gaps over [lo, hi] against Miller-Rabin,
 * both without a listing (lets the sieve use its per-word fast path) and with
 * one (forces the per-prime path).  Checkpoints every ~step numbers.
 */
#define MAXCP 4096
static void compare_checkpoints_with_mr(const char *name, uint64_t lo, uint64_t hi,
                                        uint64_t seg_bits, uint64_t step, int with_listing)
{
    static uint64_t cps[MAXCP], cnts[MAXCP], gps[MAXCP], tws[MAXCP];
    static uint64_t wc[MAXCP], wg[MAXCP], wt[MAXCP];
    size_t ncp = 0;
    for (uint64_t x = lo + step / 3; x < hi && ncp < MAXCP - 1; ) {
        cps[ncp++] = x;
        uint64_t d = step + x % 17;
        if (hi - x <= d)
            break;                                  /* x + d would pass hi (or wrap) */
        x += d;
    }
    cps[ncp++] = hi;

    /* reference primes */
    collector ref = { 0 };
    for (uint64_t n = lo; ; n++) {
        if (is_prime_mr(n))
            collect(n, &ref);
        if (n == hi) break;
    }
    uint64_t gap = 0, gap_lo = 0, tw = 0, tw_first = 0, tw_last = 0;
    memset(wg, 0, ncp * sizeof *wg);
    memset(wt, 0, ncp * sizeof *wt);
    size_t iv = 0, j = 0;
    for (size_t i = 0; i < ncp; i++) {             /* primes <= each checkpoint */
        while (j < ref.n && ref.v[j] <= cps[i]) j++;
        wc[i] = j;
    }
    for (size_t k = 1; k < ref.n; k++) {           /* gap goes to its upper prime's interval */
        uint64_t g = ref.v[k] - ref.v[k - 1];
        while (cps[iv] < ref.v[k]) iv++;
        if (g > wg[iv]) wg[iv] = g;
        if (g > gap) { gap = g; gap_lo = ref.v[k - 1]; }
        if (g == 2) {                              /* twin pair, also by upper member */
            wt[iv]++;
            if (!tw++) tw_first = ref.v[k - 1];
            tw_last = ref.v[k - 1];
        }
    }
    for (size_t i = 1; i < ncp; i++)               /* pairs with p+2 <= each checkpoint */
        wt[i] += wt[i - 1];

    int before = failures;
    for (int mode = 0; mode <= with_listing; mode++) {
        collector c = { 0 };
        sieve_opts o = { 0 };
        sieve_result r;
        o.segment_bits = seg_bits;
        o.checkpoints = cps;
        o.check_counts = cnts;
        o.check_gaps = gps;
        o.check_twins = tws;
        o.ncheck = ncp;
        if (mode) {
            o.on_prime = collect;
            o.ctx = &c;
        }
        sieve_range(lo, hi, &o, &r);
        CHECK(r.count == ref.n, "%s mode %d: count", name, mode);
        CHECK(r.max_gap == gap && r.max_gap_lo == gap_lo,
              "%s mode %d: max gap %" PRIu64 " at %" PRIu64 ", want %" PRIu64 " at %" PRIu64,
              name, mode, r.max_gap, r.max_gap_lo, gap, gap_lo);
        CHECK(r.twins == tw && (!tw || (r.twin_first == tw_first && r.twin_last == tw_last)),
              "%s mode %d: twins %" PRIu64 ", want %" PRIu64, name, mode, r.twins, tw);
        for (size_t i = 0; i < ncp; i++) {
            CHECK(cnts[i] == wc[i], "%s mode %d: count at checkpoint %" PRIu64, name, mode, cps[i]);
            CHECK(gps[i] == wg[i], "%s mode %d: gap in interval ending %" PRIu64 ": %" PRIu64
                  ", want %" PRIu64, name, mode, cps[i], gps[i], wg[i]);
            CHECK(tws[i] == wt[i], "%s mode %d: twins at checkpoint %" PRIu64 ": %" PRIu64
                  ", want %" PRIu64, name, mode, cps[i], tws[i], wt[i]);
        }
        free(c.v);
    }
    printf("  %-56s %3zu checkpoints %4" PRIu64 " twin pairs  max gap %4" PRIu64 "  %s\n",
           name, ncp, tw, gap, failures == before ? "ok" : "MISMATCH");
    free(ref.v);
}

static void test_isqrt(void)
{
    int before = failures;
    for (uint64_t n = 0; n <= 100000; n++) {
        uint64_t r = isqrt_u64(n);
        CHECK(r * r <= n && (r + 1) * (r + 1) > n, "isqrt(%" PRIu64 ")=%" PRIu64, n, r);
    }
    CHECK(isqrt_u64(UINT64_MAX) == 4294967295u, "isqrt(2^64-1)");
    CHECK(isqrt_u64(18446744065119617025u) == 4294967295u, "isqrt((2^32-1)^2)");
    CHECK(isqrt_u64(18446744065119617024u) == 4294967294u, "isqrt((2^32-1)^2 - 1)");
    CHECK(isqrt_u64((uint64_t)1 << 62) == (uint64_t)1 << 31, "isqrt(2^62)");
    for (int i = 0; i < 1000000; i++) {
        uint64_t r = rng() & 0xFFFFFFFFu;  /* any 32-bit root */
        uint64_t sq = r * r;
        CHECK(isqrt_u64(sq) == r, "isqrt(%" PRIu64 "^2)", r);
        if (r) CHECK(isqrt_u64(sq - 1) == r - 1, "isqrt(%" PRIu64 "^2 - 1)", r);
        if (r < 4294967295u) CHECK(isqrt_u64(sq + 2 * r) == r, "isqrt(%" PRIu64 "^2 + 2r)", r);
    }
    printf("  %-44s %s\n", "isqrt_u64: 0..10^5, 3M random, edges", failures == before ? "ok" : "MISMATCH");
}

static void test_every_n(void)
{
    int before = failures;
    for (uint64_t n = 1; n <= 10000; n++) {
        sieve_result r;
        sieve_range(1, n, NULL, &r);
        CHECK(r.count == pi_tab[n], "pi(%" PRIu64 ") = %" PRIu64 ", want %" PRIu64,
              n, r.count, pi_tab[n]);
        if (r.count) {
            CHECK(r.first == 2, "first prime for N=%" PRIu64, n);
            CHECK(is_prime_trial(r.last) && pi_tab[r.last] == r.count,
                  "last prime for N=%" PRIu64, n);
        }
        uint64_t glo, g = ref_gap(1, n, &glo);
        CHECK(r.max_gap == g && r.max_gap_lo == glo,
              "max gap for N=%" PRIu64 ": %" PRIu64 " at %" PRIu64 ", want %" PRIu64 " at %" PRIu64,
              n, r.max_gap, r.max_gap_lo, g, glo);
        uint64_t tf, tl, t = ref_twins(1, n, &tf, &tl);
        CHECK(r.twins == t && (!t || (r.twin_first == tf && r.twin_last == tl)),
              "twins for N=%" PRIu64 ": %" PRIu64 ", want %" PRIu64, n, r.twins, t);
    }
    printf("  %-44s %s\n", "pi(N), max gap, twins for every N <= 10,000", failures == before ? "ok" : "MISMATCH");
}

static void test_all_windows(void)
{
    int before = failures;
    for (uint64_t a = 1; a <= 400; a++)
        for (uint64_t b = a; b <= 400; b++) {
            sieve_result r;
            sieve_range(a, b, NULL, &r);
            uint64_t glo, g = ref_gap(a, b, &glo);
            CHECK(r.count == pi_tab[b] - pi_tab[a - 1], "window [%" PRIu64 ", %" PRIu64 "]", a, b);
            CHECK(r.max_gap == g && r.max_gap_lo == glo,
                  "window [%" PRIu64 ", %" PRIu64 "] max gap", a, b);
            uint64_t tf, tl, t = ref_twins(a, b, &tf, &tl);
            CHECK(r.twins == t && (!t || (r.twin_first == tf && r.twin_last == tl)),
                  "window [%" PRIu64 ", %" PRIu64 "] twins %" PRIu64 ", want %" PRIu64, a, b, r.twins, t);
        }
    CHECK(count(5, 4, 0) == 0, "empty range");
    CHECK(count(0, 10, 0) == 4, "lo = 0");
    printf("  %-44s %s\n", "every window [a,b] with 1 <= a <= b <= 400", failures == before ? "ok" : "MISMATCH");
}

/* Tiny segments: many boundaries, checkpoints on, between and after segments. */
static void test_segments_and_checkpoints(void)
{
    static const uint64_t segs[] = { 1, 2, 3, 7, 63, 64, 65, 100, 1000, 0 };
    static const uint64_t los[] = { 1, 2, 3, 4, 9, 10, 1001, 7919, 12345 };
    int before = failures;
    static uint64_t cps[SMALL], cnts[SMALL], gps[SMALL], tws[SMALL], want_g[SMALL];

    for (size_t si = 0; si < sizeof segs / sizeof segs[0]; si++) {
        for (size_t li = 0; li < sizeof los / sizeof los[0]; li++) {
            uint64_t lo = los[li], hi = SMALL - (li & 1);  /* odd and even hi */
            size_t ncp = 0;
            for (uint64_t x = lo; x <= hi; x += 1 + (x % 37))
                cps[ncp++] = x;
            if (cps[ncp - 1] != hi)
                cps[ncp++] = hi;

            collector c = { 0 };
            sieve_opts o = { 0 };
            sieve_result r;
            o.segment_bits = segs[si];
            o.on_prime = collect;
            o.ctx = &c;
            o.checkpoints = cps;
            o.check_counts = cnts;
            o.check_gaps = gps;
            o.check_twins = tws;
            o.ncheck = ncp;
            sieve_range(lo, hi, &o, &r);

            /* reference per-interval gaps: each gap goes to the interval of its upper prime */
            memset(want_g, 0, ncp * sizeof *want_g);
            size_t iv = 0;
            uint64_t prev = 0;
            for (uint64_t n = lo; n <= hi; n++) {
                if (!isp[n]) continue;
                if (prev) {
                    while (cps[iv] < n) iv++;
                    if (n - prev > want_g[iv]) want_g[iv] = n - prev;
                }
                prev = n;
            }
            uint64_t glo, g = ref_gap(lo, hi, &glo);

            CHECK(r.count == pi_tab[hi] - pi_tab[lo - 1], "seg=%" PRIu64 " lo=%" PRIu64 " count", segs[si], lo);
            CHECK(r.max_gap == g && r.max_gap_lo == glo, "seg=%" PRIu64 " lo=%" PRIu64 " max gap", segs[si], lo);
            for (size_t i = 0; i < ncp; i++) {
                CHECK(cnts[i] == pi_tab[cps[i]] - pi_tab[lo - 1],
                      "seg=%" PRIu64 " lo=%" PRIu64 " checkpoint %" PRIu64, segs[si], lo, cps[i]);
                CHECK(gps[i] == want_g[i],
                      "seg=%" PRIu64 " lo=%" PRIu64 " gap in interval ending %" PRIu64 ": %" PRIu64
                      ", want %" PRIu64, segs[si], lo, cps[i], gps[i], want_g[i]);
                CHECK(tws[i] == ref_twin_count(lo, cps[i]),
                      "seg=%" PRIu64 " lo=%" PRIu64 " twins at checkpoint %" PRIu64 ": %" PRIu64
                      ", want %" PRIu64, segs[si], lo, cps[i], tws[i], ref_twin_count(lo, cps[i]));
            }
            CHECK(r.twins == ref_twin_count(lo, hi), "seg=%" PRIu64 " lo=%" PRIu64 " twins", segs[si], lo);
            size_t k = 0;
            for (uint64_t n = lo; n <= hi; n++)
                if (is_prime_trial(n)) {
                    CHECK(k < c.n && c.v[k] == n, "seg=%" PRIu64 " listing at %" PRIu64, segs[si], n);
                    k++;
                }
            CHECK(k == c.n, "seg=%" PRIu64 " listing length", segs[si]);
            free(c.v);
        }
    }
    printf("  %-44s %s\n", "segments of 1..1000 bits: counts, gaps, twins", failures == before ? "ok" : "MISMATCH");
}

static void test_stop(void)
{
    collector c = { 0 };
    sieve_opts o = { 0 };
    c.stop_after = 10;
    o.on_prime = collect;
    o.ctx = &c;
    int rc = sieve_range(1, 1000000, &o, NULL);
    CHECK(rc == SIEVE_STOPPED && c.n == 10 && c.v[9] == 29, "callback stop");
    printf("  %-44s %s\n", "callback can stop the sieve", rc == SIEVE_STOPPED ? "ok" : "MISMATCH");
    free(c.v);
}

int main(void)
{
    for (uint64_t n = 1; n <= SMALL; n++) {
        isp[n] = (unsigned char)is_prime_trial(n);
        pi_tab[n] = pi_tab[n - 1] + isp[n];
        tw_tab[n] = tw_tab[n - 1] + (n >= 5 && isp[n] && isp[n - 2]);
    }

    printf("Unit tests (sieve.c vs trial division / Miller-Rabin)\n");
    test_isqrt();
    test_every_n();
    test_all_windows();
    test_segments_and_checkpoints();
    test_stop();

    const uint64_t P32 = (uint64_t)1 << 32, P40 = (uint64_t)1 << 40;
    compare_with_mr("[2^32 - 3000, 2^32 + 3000], 100-bit segments", P32 - 3000, P32 + 3000, 100);
    compare_with_mr("[2^40 - 3000, 2^40 + 3000], 64-bit segments", P40 - 3000, P40 + 3000, 64);
    compare_with_mr("[10^18, 10^18 + 10^5], one segment", 1000000000000000000u, 1000000000000100000u, 0);
    compare_with_mr("[2^64 - 3000, 2^64 - 1], 100-bit segments", UINT64_MAX - 2999, UINT64_MAX, 100);

    printf("Checkpoint counts, gaps and twins in large-gap regions (with and without -l)\n");
    const uint64_t R9 = 436273009u;                 /* record gap 282 starts here */
    static const uint64_t segs[] = { 64, 100, 1000, 0 };
    char name[96];
    for (size_t i = 0; i < sizeof segs / sizeof segs[0]; i++) {
        snprintf(name, sizeof name, "around 436,273,009 (gap 282), %" PRIu64 "-bit segments", segs[i]);
        compare_checkpoints_with_mr(name, R9 - 30000, R9 + 30282, segs[i], 2000, 1);
    }
    compare_checkpoints_with_mr("[2^40 - 50000, 2^40 + 50000], 100-bit segments",
                                P40 - 50000, P40 + 50000, 100, 3000, 1);
    compare_checkpoints_with_mr("[10^18, 10^18 + 10^5], one segment",
                                1000000000000000000u, 1000000000000100000u, 0, 3000, 1);
    compare_checkpoints_with_mr("[2^64 - 30000, 2^64 - 1], one segment",
                                UINT64_MAX - 29999, UINT64_MAX, 0, 1000, 0);

    printf("\n%d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
