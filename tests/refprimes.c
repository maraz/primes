/*
 * refprimes - print the primes in [A, B] using an independent method
 *             (deterministic Miller-Rabin, or trial division with -t).
 *             With -2, print the twin pairs "p p+2" with both in [A, B].
 *             Used by test.sh to cross-check `primes -l` and `primes -t`.
 *
 *   refprimes [-t] [-2] A B
 */
#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ref.h"

static int parse(const char *s, uint64_t *v)
{
    char *end;
    errno = 0;
    unsigned long long x = strtoull(s, &end, 10);
    if (errno || *end || !*s || *s == '-') return -1;
    *v = (uint64_t)x;
    return 0;
}

int main(int argc, char **argv)
{
    int trial = 0, twins = 0, ai = 1;
    uint64_t a, b;
    for (; ai < argc && argv[ai][0] == '-'; ai++) {
        if (strcmp(argv[ai], "-t") == 0) trial = 1;
        else if (strcmp(argv[ai], "-2") == 0) twins = 1;
        else break;
    }
    if (argc - ai != 2 || parse(argv[ai], &a) || parse(argv[ai + 1], &b) || a > b) {
        fprintf(stderr, "usage: refprimes [-t] [-2] A B\n");
        return 2;
    }
    for (uint64_t n = a; ; n++) {
        if (trial ? is_prime_trial(n) : is_prime_mr(n)) {
            if (!twins)
                printf("%" PRIu64 "\n", n);
            else if (b - n >= 2 && (trial ? is_prime_trial(n + 2) : is_prime_mr(n + 2)))
                printf("%" PRIu64 " %" PRIu64 "\n", n, n + 2);   /* n+2 <= b: no wrap */
        }
        if (n == b) break;                 /* inclusive, safe at 2^64-1 */
    }
    return 0;
}
