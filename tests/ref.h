/*
 * ref.h - independent reference primality tests, used only by the tests.
 *
 *   is_prime_trial : plain trial division (for small n)
 *   is_prime_mr    : deterministic Miller-Rabin for all 64-bit n
 *                    (bases 2..37 are proven sufficient for
 *                    n < 318665857834031151167461 ~ 3.18 * 10^23 > 2^64)
 */
#ifndef REF_H
#define REF_H

#include <stdint.h>

__extension__ typedef unsigned __int128 u128;

static inline int is_prime_trial(uint64_t n)
{
    if (n < 2) return 0;
    if (n < 4) return 1;
    if (n % 2 == 0) return 0;
    for (uint64_t d = 3; d <= n / d; d += 2)
        if (n % d == 0) return 0;
    return 1;
}

static inline uint64_t mulmod_u64(uint64_t a, uint64_t b, uint64_t m)
{
    return (uint64_t)((u128)a * b % m);
}

static inline uint64_t powmod_u64(uint64_t a, uint64_t e, uint64_t m)
{
    uint64_t r = 1;
    a %= m;
    while (e) {
        if (e & 1) r = mulmod_u64(r, a, m);
        a = mulmod_u64(a, a, m);
        e >>= 1;
    }
    return r;
}

static inline int is_prime_mr(uint64_t n)
{
    static const uint64_t bases[] = { 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37 };
    const int nb = (int)(sizeof bases / sizeof bases[0]);
    if (n < 2) return 0;
    for (int i = 0; i < nb; i++)
        if (n % bases[i] == 0) return n == bases[i];
    uint64_t d = n - 1;
    int s = 0;
    while ((d & 1) == 0) { d >>= 1; s++; }
    for (int i = 0; i < nb; i++) {
        uint64_t x = powmod_u64(bases[i], d, n);
        if (x == 1 || x == n - 1) continue;
        int composite = 1;
        for (int r = 1; r < s; r++) {
            x = mulmod_u64(x, x, n);
            if (x == n - 1) { composite = 0; break; }
        }
        if (composite) return 0;
    }
    return 1;
}

#endif /* REF_H */
