/*
 * primes - study the distribution of primes with a segmented
 *          Sieve of Eratosthenes, using 64-bit arithmetic throughout.
 *
 *   primes [-s START] [-l | -t] [-f] N
 *   primes_omp [-s START] [-l | -t] [-f] [-j T] N     (OpenMP build, omp/)
 *
 * Counts the primes in START..N (default START = 1), reports the count and
 * its percentage of the integers checked, the largest gap between
 * consecutive primes, the twin prime pairs (p, p+2), and distribution tables
 * compared with the Prime Number Theorem and Hardy-Littlewood estimates.
 */
#define _POSIX_C_SOURCE 200809L

#include <ctype.h>
#include <errno.h>
#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#include "sieve.h"

#ifdef _OPENMP
#include <omp.h>
#endif

_Static_assert(ULLONG_MAX >= UINT64_MAX, "unsigned long long must hold 64 bits");

#define FORCE_THRESHOLD   100000000000ULL   /* 10^11 integers: needs -f above this */
#define PROGRESS_MIN        1000000000ULL   /* show progress for 10^9+ integers   */
#define WINDOW_PARTS      10
#define MAX_ROWS          24
#define MAX_COLS          7
#define MAX_THREADS       1024              /* upper bound for -j */

/* -j only exists in the OpenMP build (omp/primes_omp). */
#ifdef _OPENMP
#define OPTSTRING         "s:ltfj:h"
#define USAGE_J_SYNOPSIS  " [-j T]"
#define USAGE_J           "  -j T      sieve with T threads (default: OMP_NUM_THREADS, or one per core)\n"
#else
#define OPTSTRING         "s:ltfh"
#define USAGE_J_SYNOPSIS  ""
#define USAGE_J           ""
#endif

static const char *prog = "primes";

static void usage(FILE *f)
{
    fprintf(f,
        "Usage: %s [-s START] [-l | -t] [-f]" USAGE_J_SYNOPSIS " N\n"
        "Count the primes and twin prime pairs in START..N with a segmented\n"
        "Sieve of Eratosthenes (64-bit arithmetic: 1 <= START <= N <= 18446744073709551615).\n"
        "\n"
        "  -s START  sieve only START..N (default START = 1)\n"
        "  -l        also list every prime found, one per line\n"
        "  -t        also list every twin prime pair, as \"p p+2\" one per line\n"
        "  -f        allow ranges of more than 10^11 integers (long runs)\n"
        USAGE_J
        "  -h        show this help\n"
        "\n"
        "Numbers may be plain digits or written as AeB, e.g. 1e12 = 10^12.\n",
        prog);
}

/* ---- number parsing and formatting ------------------------------------ */

/* Parse digits or AeB (A * 10^B) into a uint64_t.  Returns 0 on success. */
static int parse_u64(const char *s, uint64_t *out, const char **why)
{
    char *end;
    if (!isdigit((unsigned char)s[0])) {
        *why = "not a non-negative whole number";
        return -1;
    }
    errno = 0;
    unsigned long long v = strtoull(s, &end, 10);
    if (errno == ERANGE || v > UINT64_MAX)
        goto too_large;
    if (*end == 'e' || *end == 'E') {
        const char *e = end + 1;
        if (!isdigit((unsigned char)*e)) {
            *why = "bad exponent (use e.g. 1e12)";
            return -1;
        }
        errno = 0;
        unsigned long ex = strtoul(e, &end, 10);
        if (errno == ERANGE)
            goto too_large;
        if (*end) {
            *why = "not a non-negative whole number";
            return -1;
        }
        for (unsigned long i = 0; i < ex && v != 0; i++) {
            if (v > UINT64_MAX / 10)
                goto too_large;
            v *= 10;
        }
    } else if (*end) {
        *why = "not a non-negative whole number";
        return -1;
    }
    *out = (uint64_t)v;
    return 0;
too_large:
    *why = "too large (the maximum is 18446744073709551615)";
    return -1;
}

/* Small ring of buffers so several formatted numbers fit in one printf. */
static char *next_buf(void)
{
    static char ring[16][48];
    static unsigned idx;
    return ring[idx++ % 16];
}

/* 1234567 -> "1,234,567".  The longest result, for 2^64-1, is 26 chars. */
static void group_digits(uint64_t v, char out[32])
{
    char tmp[24];
    int n = snprintf(tmp, sizeof tmp, "%" PRIu64, v), o = 0;
    for (int i = 0; i < n; i++) {
        if (i > 0 && (n - i) % 3 == 0)
            out[o++] = ',';
        out[o++] = tmp[i];
    }
    out[o] = '\0';
}

static const char *num(uint64_t v)
{
    char *buf = next_buf();
    group_digits(v, buf);
    return buf;
}

/* Non-negative real with thousands separators and `dec` decimals. */
static const char *real(long double v, int dec)
{
    if (v >= 1e15L)
        dec = 0;                            /* keep v * 10^dec inside 64 bits */
    uint64_t scale = 1;
    for (int i = 0; i < dec; i++)
        scale *= 10;
    uint64_t r = (uint64_t)(v * (long double)scale + 0.5L);
    if (dec == 0)
        return num(r);
    char ip[32];
    group_digits(r / scale, ip);
    char *buf = next_buf();
    snprintf(buf, 48, "%s.%0*" PRIu64, ip, dec, r % scale);
    return buf;
}

static const char *pct(uint64_t part, uint64_t whole)
{
    char *buf = next_buf();
    snprintf(buf, 48, "%.4Lf", whole ? 100.0L * (long double)part / (long double)whole : 0.0L);
    return buf;
}

/* ---- table printing ---------------------------------------------------- */

typedef struct {
    char cell[MAX_COLS][48];
} row_t;

static void print_table(const char *const *hdr, int ncol, const row_t *rows, size_t nrows)
{
    int w[MAX_COLS];
    for (int c = 0; c < ncol; c++) {
        w[c] = (int)strlen(hdr[c]);
        for (size_t r = 0; r < nrows; r++) {
            int l = (int)strlen(rows[r].cell[c]);
            if (l > w[c])
                w[c] = l;
        }
    }
    printf(" ");
    for (int c = 0; c < ncol; c++)
        printf("  %*s", w[c], hdr[c]);
    printf("\n");
    for (size_t r = 0; r < nrows; r++) {
        printf(" ");
        for (int c = 0; c < ncol; c++)
            printf("  %*s", w[c], rows[r].cell[c]);
        printf("\n");
    }
}

/* ---- timing, progress and listing callbacks ---------------------------- */

static double now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

typedef struct {
    uint64_t lo, width;
    double t0, last;
    int show_progress, shown;
    uint64_t prev_prime;                    /* for -t: the prime before this one */
} app_ctx;

static void on_progress(uint64_t done_hi, void *ctx)
{
    app_ctx *a = ctx;
    if (!a->show_progress)
        return;
    double t = now() - a->t0;
    if (t - a->last < 0.5)
        return;
    a->last = t;
    a->shown = 1;
    long double frac = (long double)(done_hi - a->lo + 1) / (long double)a->width;
    double left = frac > 0 ? t * (double)((1 - frac) / frac) : 0;
    fprintf(stderr, "\r  sieving: %5.1Lf %%   elapsed %.0f s   about %.0f s left   ",
            100 * frac, t, left);
}

static int on_prime(uint64_t p, void *ctx)
{
    (void)ctx;
    printf("%" PRIu64 "\n", p);
    return 0;
}

/* -t: primes arrive in order, so a twin pair is two consecutive ones 2 apart. */
static int on_prime_twin(uint64_t p, void *ctx)
{
    app_ctx *a = ctx;
    if (a->prev_prime && p - a->prev_prime == 2)
        printf("%" PRIu64 " %" PRIu64 "\n", a->prev_prime, p);
    a->prev_prime = p;
    return 0;
}

/* ---- Hardy-Littlewood twin prime estimate ------------------------------- */

#define TWIN_C2 0.66016181584686957392781211L  /* twin prime constant C2 */

/*
 * Expected number of twin pairs in [a, b], 2 <= a <= b:
 *     2 * C2 * integral from a to b of dt / (ln t)^2
 * by Simpson's rule in u = ln t, where the integrand e^u / u^2 is smooth.
 * ln b - ln a is taken as log1p((b - a) / a) so narrow windows near 2^64
 * keep their precision.
 */
static long double twin_estimate(uint64_t a, uint64_t b)
{
    const int n = 4096;                     /* even number of intervals */
    long double ua = logl((long double)a);
    long double h = log1pl((long double)(b - a) / (long double)a) / n;
    long double s = 0;
    for (int i = 0; i <= n; i++) {
        long double u = ua + h * i;
        long double f = expl(u) / (u * u);
        s += (i == 0 || i == n) ? f : (i & 1) ? 4 * f : 2 * f;
    }
    return 2 * TWIN_C2 * s * h / 3;
}

static void print_time(double secs)
{
    if (secs < 60)
        printf("  Sieve time       : %.3f s\n", secs);
    else
        printf("  Sieve time       : %.1f s  (%dm %02ds)\n", secs,
               (int)(secs / 60), (int)secs % 60);
}

/* ---- main --------------------------------------------------------------- */

int main(int argc, char **argv)
{
    uint64_t start = 1, n = 0;
    const char *start_arg = NULL, *threads_arg = NULL, *why;
    int list = 0, list_twins = 0, force = 0, opt;

    if (argc > 0 && argv[0][0])
        prog = strrchr(argv[0], '/') ? strrchr(argv[0], '/') + 1 : argv[0];

    while ((opt = getopt(argc, argv, OPTSTRING)) != -1) {
        switch (opt) {
        case 's': start_arg = optarg; break;
        case 'l': list = 1; break;
        case 't': list_twins = 1; break;
        case 'f': force = 1; break;
        case 'j': threads_arg = optarg; break;
        case 'h': usage(stdout); return 0;
        default:  usage(stderr); return 2;
        }
    }
    if (list && list_twins) {
        fprintf(stderr, "%s: -l and -t cannot be used together\n", prog);
        return 2;
    }
    if (optind != argc - 1) {
        fprintf(stderr, "%s: expected exactly one upper limit N\n", prog);
        usage(stderr);
        return 2;
    }
    if (parse_u64(argv[optind], &n, &why)) {
        fprintf(stderr, "%s: invalid N '%s': %s\n", prog, argv[optind], why);
        return 2;
    }
    if (start_arg && parse_u64(start_arg, &start, &why)) {
        fprintf(stderr, "%s: invalid START '%s': %s\n", prog, start_arg, why);
        return 2;
    }
    if (threads_arg) {
        uint64_t t;
        if (parse_u64(threads_arg, &t, &why)) {
            fprintf(stderr, "%s: invalid thread count '%s': %s\n", prog, threads_arg, why);
            return 2;
        }
        if (t < 1 || t > MAX_THREADS) {
            fprintf(stderr, "%s: the thread count must be between 1 and %d\n", prog, MAX_THREADS);
            return 2;
        }
#ifdef _OPENMP
        omp_set_num_threads((int)t);
#endif
    }
    if (n < 1) {
        fprintf(stderr, "%s: N must be at least 1\n", prog);
        return 2;
    }
    if (start < 1 || start > n) {
        fprintf(stderr, "%s: START must satisfy 1 <= START <= N\n", prog);
        return 2;
    }

    /* START >= 1, so this cannot overflow even for N = 2^64-1. */
    uint64_t width = n - start + 1;
    if (width > FORCE_THRESHOLD && !force) {
        fprintf(stderr,
                "%s: the range holds %s integers (more than 10^11); this can take a\n"
                "long time (roughly 1-2 minutes per 10^11).  Re-run with -f to go ahead,\n"
                "or use -s START to sieve a narrower window.\n", prog, num(width));
        return 2;
    }

    /* Checkpoints for the distribution table. */
    int full = (start == 1);
    uint64_t cps[MAX_ROWS], cnts[MAX_ROWS], gaps[MAX_ROWS], twins[MAX_ROWS];
    size_t ncp = 0;
    if (full) {
        for (uint64_t p10 = 10; p10 <= n; p10 *= 10) {
            cps[ncp++] = p10;
            if (p10 > UINT64_MAX / 10)
                break;                      /* 10^19 is the last power that fits */
        }
        if (ncp == 0 || cps[ncp - 1] != n)
            cps[ncp++] = n;
    } else {
        uint64_t parts = width < WINDOW_PARTS ? width : WINDOW_PARTS;
        for (uint64_t i = 1; i <= parts; i++)
            cps[ncp++] = start - 1 + (width / parts) * i + ((width % parts) * i) / parts;
    }

    app_ctx actx = { 0 };
    actx.lo = start;
    actx.width = width;
    actx.show_progress = width >= PROGRESS_MIN && isatty(STDERR_FILENO);

    sieve_opts so = { 0 };
    so.on_prime = list ? on_prime : list_twins ? on_prime_twin : NULL;
    so.on_progress = on_progress;
    so.ctx = &actx;
    so.checkpoints = cps;
    so.check_counts = cnts;
    so.ncheck = ncp;
    so.check_gaps = gaps;
    so.check_twins = twins;

    if (list || list_twins)
        setvbuf(stdout, NULL, _IOFBF, 1 << 20);

    sieve_result res;
    actx.t0 = now();
    int rc = sieve_range(start, n, &so, &res);
    double elapsed = now() - actx.t0;
    if (actx.shown)
        fprintf(stderr, "\r%78s\r", "");
    if (rc != SIEVE_OK) {
        fprintf(stderr, "%s: out of memory\n", prog);
        return 1;
    }

    /* ---- summary ---- */
    uint64_t neither = full ? 1 : 0;        /* the number 1 */
    uint64_t composites = width - res.count - neither;

    if (list || list_twins)
        printf("\n");
    printf("Sieve of Eratosthenes (segmented, 64-bit)\n");
    printf("  Range            : %s .. %s\n", num(start), num(n));
    printf("  Integers checked : %s\n", num(width));
    printf("  Primes found     : %s  (%s %%)\n", num(res.count), pct(res.count, width));
    printf("  Composites       : %s  (%s %%)\n", num(composites), pct(composites, width));
    if (full)
        printf("  Neither          : 1  (the number 1)\n");
    if (res.count) {
        printf("  Smallest prime   : %s\n", num(res.first));
        printf("  Largest prime    : %s\n", num(res.last));
    } else {
        printf("  Smallest prime   : none\n");
        printf("  Largest prime    : none\n");
    }
    if (res.count >= 2) {
        long double avg = (long double)(res.last - res.first) / (long double)(res.count - 1);
        printf("  Largest gap      : %s  (between consecutive primes %s and %s)\n",
               num(res.max_gap), num(res.max_gap_lo), num(res.max_gap_lo + res.max_gap));
        printf("  Average gap      : %s  (largest = %.2Lf x average)\n",
               real(avg, 2), (long double)res.max_gap / avg);
    } else {
        printf("  Largest gap      : none  (fewer than two primes in range)\n");
    }

    /* Twin pairs (p, p+2) with both members in range.  Only 5 can belong to
       two pairs, (3, 5) and (5, 7), so primes in pairs = 2 * pairs - overlap. */
    uint64_t shared5 = (start <= 3 && n >= 7) ? 1 : 0;
    uint64_t in_pairs = res.twins ? 2 * res.twins - shared5 : 0;
    long double tw_est = (n > start && n >= 3) ? twin_estimate(start < 2 ? 2 : start, n) : 0;
    printf("  Twin prime pairs : %s  (%s %% of integers checked)\n",
           num(res.twins), pct(res.twins, width));
    if (res.twins) {
        printf("  Primes in pairs  : %s  (%s %% of the primes)\n",
               num(in_pairs), pct(in_pairs, res.count));
        printf("  Smallest pair    : %s and %s\n", num(res.twin_first), num(res.twin_first + 2));
        printf("  Largest pair     : %s and %s\n", num(res.twin_last), num(res.twin_last + 2));
    }
    if (tw_est > 0)
        printf("  Twin estimate    : %s  (Hardy-Littlewood; found / estimate = %.4Lf)\n",
               real(tw_est, 2), (long double)res.twins / tw_est);
    print_time(elapsed);

    /* ---- distribution table ---- */
    row_t rows[MAX_ROWS];
    memset(rows, 0, sizeof rows);
    printf("\n");
    if (full) {
        static const char *const hdr[] = { "x", "pi(x)", "% of x", "x/ln x", "pi(x)/(x/ln x)",
                                           "max gap" };
        printf("Distribution  (pi(x) = primes <= x; Prime Number Theorem: pi(x) ~ x/ln x;\n"
               "               max gap = largest gap between consecutive primes <= x)\n");
        uint64_t gap_so_far = 0;
        for (size_t i = 0; i < ncp; i++) {
            uint64_t x = cps[i];
            if (gaps[i] > gap_so_far)
                gap_so_far = gaps[i];
            if (gap_so_far)
                snprintf(rows[i].cell[5], 48, "%s", num(gap_so_far));
            else
                strcpy(rows[i].cell[5], "-");
            snprintf(rows[i].cell[0], 48, "%s", num(x));
            snprintf(rows[i].cell[1], 48, "%s", num(cnts[i]));
            snprintf(rows[i].cell[2], 48, "%s", pct(cnts[i], x));
            if (x >= 2) {
                long double est = (long double)x / logl((long double)x);
                snprintf(rows[i].cell[3], 48, "%s", real(est, 2));
                snprintf(rows[i].cell[4], 48, "%.4Lf", (long double)cnts[i] / est);
            } else {
                strcpy(rows[i].cell[3], "-");
                strcpy(rows[i].cell[4], "-");
            }
        }
        print_table(hdr, 6, rows, ncp);

        static const char *const thdr[] = { "x", "pi2(x)", "% of x", "estimate", "pi2(x)/estimate" };
        printf("\nTwin primes  (pi2(x) = twin pairs (p, p+2) with p+2 <= x; Hardy-Littlewood:\n"
               "               pi2(x) ~ 2 C2 * integral from 2 to x of dt/(ln t)^2, C2 = 0.6601618...)\n");
        memset(rows, 0, sizeof rows);
        for (size_t i = 0; i < ncp; i++) {
            uint64_t x = cps[i];
            snprintf(rows[i].cell[0], 48, "%s", num(x));
            snprintf(rows[i].cell[1], 48, "%s", num(twins[i]));
            snprintf(rows[i].cell[2], 48, "%s", pct(twins[i], x));
            if (x >= 3) {
                long double est = twin_estimate(2, x);
                snprintf(rows[i].cell[3], 48, "%s", real(est, 2));
                snprintf(rows[i].cell[4], 48, "%.4Lf", (long double)twins[i] / est);
            } else {
                strcpy(rows[i].cell[3], "-");
                strcpy(rows[i].cell[4], "-");
            }
        }
        print_table(thdr, 5, rows, ncp);
    } else {
        static const char *const hdr[] = { "from", "to", "primes", "% of part", "expected", "ratio",
                                           "max gap" };
        long double total_est = 0;
        printf("Distribution over %zu equal parts  (expected = length / ln(midpoint);\n"
               "  max gap = largest gap between consecutive primes ending in that part)\n", ncp);
        uint64_t prev_b = start - 1, prev_c = 0;
        for (size_t i = 0; i < ncp; i++) {
            uint64_t from = prev_b + 1, to = cps[i], len = to - from + 1;
            uint64_t cnt = cnts[i] - prev_c;
            uint64_t mid = from + (to - from) / 2;
            long double est = (long double)len / logl((long double)mid);
            total_est += est;
            snprintf(rows[i].cell[0], 48, "%s", num(from));
            snprintf(rows[i].cell[1], 48, "%s", num(to));
            snprintf(rows[i].cell[2], 48, "%s", num(cnt));
            snprintf(rows[i].cell[3], 48, "%s", pct(cnt, len));
            snprintf(rows[i].cell[4], 48, "%s", real(est, 2));
            snprintf(rows[i].cell[5], 48, "%.4Lf", (long double)cnt / est);
            if (gaps[i])
                snprintf(rows[i].cell[6], 48, "%s", num(gaps[i]));
            else
                strcpy(rows[i].cell[6], "-");
            prev_b = to;
            prev_c = cnts[i];
        }
        print_table(hdr, 7, rows, ncp);
        printf("\n  Whole range: %s primes found, %s expected (ratio %.4Lf)\n",
               num(res.count), real(total_est, 2), (long double)res.count / total_est);

        static const char *const thdr[] = { "from", "to", "twin pairs", "% of part", "expected",
                                            "ratio" };
        printf("\nTwin primes over the same parts  (a pair (p, p+2) counts in the part holding p+2;\n"
               "  expected = Hardy-Littlewood, 2 C2 * integral of dt/(ln t)^2 over the part)\n");
        memset(rows, 0, sizeof rows);
        uint64_t prev_t = 0;
        prev_b = start - 1;
        for (size_t i = 0; i < ncp; i++) {
            uint64_t from = prev_b + 1, to = cps[i], len = to - from + 1;
            uint64_t cnt = twins[i] - prev_t;
            long double est = to > from ? twin_estimate(from, to) : 0;
            snprintf(rows[i].cell[0], 48, "%s", num(from));
            snprintf(rows[i].cell[1], 48, "%s", num(to));
            snprintf(rows[i].cell[2], 48, "%s", num(cnt));
            snprintf(rows[i].cell[3], 48, "%s", pct(cnt, len));
            snprintf(rows[i].cell[4], 48, "%s", real(est, 2));
            if (est > 0)
                snprintf(rows[i].cell[5], 48, "%.4Lf", (long double)cnt / est);
            else
                strcpy(rows[i].cell[5], "-");
            prev_b = to;
            prev_t = twins[i];
        }
        print_table(thdr, 6, rows, ncp);
        if (tw_est > 0)
            printf("\n  Whole range: %s twin pairs found, %s expected (ratio %.4Lf)\n",
                   num(res.twins), real(tw_est, 2), (long double)res.twins / tw_est);
    }

    if (fflush(stdout) != 0 || ferror(stdout)) {
        fprintf(stderr, "%s: error writing output\n", prog);
        return 1;
    }
    return 0;
}
