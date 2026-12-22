#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Strictly greater than log2(3) = 1.58496250072115618145... */
static const double DELTA_HI = 1.5849625007211563;
static const uint64_t INV3_64 = 0xaaaaaaaaaaaaaaabULL;

/*
 * Return len-bit slice [lo, lo + len) of unsigned multi-limb integer `limbs`
 * (treating bit indices < 0 or >= 64 * max_limbs as 0). Requires 1 <= len <= 64.
 */
static inline uint64_t slice_bits(const uint64_t *limbs, int max_limbs, int lo, int len) {
    if (lo + len <= 0) {
        return 0ULL;
    }
    uint64_t mask = (len == 64) ? ~0ULL : ((1ULL << len) - 1ULL);
    if (lo < 0) {
        return (limbs[0] << (-lo)) & mask;
    }
    int idx = lo >> 6;
    if (idx >= max_limbs) {
        return 0ULL;
    }
    int off = lo & 63;
    uint64_t v = limbs[idx];
    if (off == 0) {
        return v & mask;
    }
    uint64_t hi = (idx + 1 < max_limbs) ? limbs[idx + 1] : 0ULL;
    return ((v >> off) | (hi << (64 - off))) & mask;
}

/*
 * Return 1 iff (limbs mod 2^w) < ((limbs << r0) mod 2^w), else 0.
 * Checks top 64-bit chunk first so 99.999999999999999% of calls finish in O(1).
 */
static inline int less_shifted(const uint64_t *limbs, int max_limbs, int w, int r0) {
    int pos = w;
    while (pos > 0) {
        int clen = (pos >= 64) ? 64 : pos;
        int lo = pos - clen;
        uint64_t a = slice_bits(limbs, max_limbs, lo, clen);
        uint64_t s = slice_bits(limbs, max_limbs, lo - r0, clen);
        if (a != s) {
            return (a < s) ? 1 : 0;
        }
        pos = lo;
    }
    return 0;
}

/*
 * Compute rigorous upper bound on u0 = k0 + log2(m0) where
 * m0 = (limbs - (limbs << r0)) mod 2^w (guaranteed odd, >= 1).
 */
static double upper_u0_type_c(const uint64_t *limbs, int max_limbs, int w, int r0, int k0) {
    int pos = w;
    int msb = -1;
    while (pos > 0) {
        int clen = (pos >= 64) ? 64 : pos;
        int lo = pos - clen;
        uint64_t a = slice_bits(limbs, max_limbs, lo, clen);
        uint64_t s = slice_bits(limbs, max_limbs, lo - r0, clen);
        uint64_t b = (uint64_t)less_shifted(limbs, max_limbs, lo, r0);
        uint64_t mask = (clen == 64) ? ~0ULL : ((1ULL << clen) - 1ULL);
        uint64_t diff = (a - s - b) & mask;
        if (diff != 0ULL) {
            int lz = __builtin_clzll(diff);
            msb = lo + (63 - lz);
            break;
        }
        pos = lo;
    }
    if (msb < 0) {
        return (double)k0;
    }
    if (msb < 63) {
        int len = msb + 1;
        uint64_t a = slice_bits(limbs, max_limbs, 0, len);
        uint64_t s = slice_bits(limbs, max_limbs, -r0, len);
        uint64_t mask = (1ULL << len) - 1ULL;
        uint64_t m0_exact = (a - s) & mask;
        return (double)k0 + log2((double)m0_exact) + 1e-11;
    }
    int lo = msb - 63;
    uint64_t a = slice_bits(limbs, max_limbs, lo, 64);
    uint64_t s = slice_bits(limbs, max_limbs, lo - r0, 64);
    uint64_t b = (uint64_t)less_shifted(limbs, max_limbs, lo, r0);
    uint64_t hi64 = a - s - b;
    /* m0 < (hi64 + 1) * 2^lo; use ldexp/log2 with +1e-11 safety for double rounding */
    double log2_hi = (hi64 == ~0ULL) ? 64.0 : log2((double)hi64 + 1.0);
    return (double)k0 + (double)lo + log2_hi + 1e-11;
}

static void solve_B(int B) {
    int total_bits = B + 64;
    int max_limbs = (total_bits + 63) / 64 + 2;
    uint64_t *inv = (uint64_t *)calloc((size_t)max_limbs, sizeof(uint64_t));
    if (!inv) {
        fprintf(stderr, "Allocation failed for B=%d\n", B);
        exit(2);
    }
    inv[0] = 1ULL;

    double best_u2 = -1e300;
    int best_a2 = -1;
    int w_k0 = -1, w_r0 = -1, w_k1 = -1;
    double w_u0 = 0.0;
    int a2_k0 = -1, a2_r0 = -1, a2_k1 = -1;

    const double margin = 1e-8 * (double)B;
    const double dm1 = DELTA_HI - 1.0;

    for (int k0 = 1; k0 < B; k0++) {
        /* Update inv <- inv * 3^{-1} mod 2^{64 * max_limbs} via zero-mul division by 3 */
        uint64_t carry = 0ULL;
        for (int i = 0; i < max_limbs; i++) {
            uint64_t rhs = inv[i] - carry;
            uint64_t q = rhs * INV3_64;
            __uint128_t prod = (__uint128_t)3ULL * (__uint128_t)q + (__uint128_t)carry;
            inv[i] = q;
            carry = (uint64_t)(prod >> 64);
        }

        int w = B - k0;
        uint64_t A = slice_bits(inv, max_limbs, w, 64);

        for (int r0 = 1; r0 < w; r0++) {
            uint64_t S = slice_bits(inv, max_limbs, w - r0, 64);
            uint64_t D = A - S;
            if ((D & 0xFFFULL) > 1ULL) {
                /*
                 * Since borrow in {0, 1}, H = D - borrow cannot be 0 mod 2^12,
                 * so extra = ctzll(H) <= 11. Because u0 < B + 1e-11 strictly,
                 * if both a2 and u2 with extra=11 are <= current best, skip safely.
                 */
                int max_a2_12 = (B - r0) + 11;
                double max_u2_12 = (double)B + 1e-9 + dm1 * (double)max_a2_12 - (double)r0 - 1.0 + margin;
                if (max_a2_12 <= best_a2 && max_u2_12 <= best_u2) {
                    continue;
                }
            }
            uint64_t borrow = (uint64_t)less_shifted(inv, max_limbs, w, r0);
            uint64_t H = D - borrow;
            if (H == 0ULL) {
                printf("FALLBACK %d %d %d\n", B, k0, r0);
                continue;
            }
            int extra = __builtin_ctzll(H);
            int k1 = (w - r0) + extra;
            int a2 = k0 + k1;
            if (a2 > best_a2) {
                best_a2 = a2;
                a2_k0 = k0;
                a2_r0 = r0;
                a2_k1 = k1;
            }
            double u2_fast = (double)B + dm1 * (double)a2 - (double)r0 - 1.0 + margin;
            if (u2_fast > best_u2) {
                double u0 = upper_u0_type_c(inv, max_limbs, w, r0, k0);
                double u2 = u0 + dm1 * (double)a2 - (double)r0 - 1.0 + margin;
                if (u2 > best_u2) {
                    best_u2 = u2;
                    w_k0 = k0;
                    w_r0 = r0;
                    w_k1 = k1;
                    w_u0 = u0;
                }
            }
        }
    }

    printf("RESULT %d %.12f %d %d %d %d %.12f %d %d %d\n",
           B, best_u2, best_a2, w_k0, w_r0, w_k1, w_u0, a2_k0, a2_r0, a2_k1);
    free(inv);
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <B1> [B2 ...]\n", argv[0]);
        return 1;
    }
    for (int i = 1; i < argc; i++) {
        int B = atoi(argv[i]);
        if (B < 4) {
            fprintf(stderr, "B must be >= 4, got %d\n", B);
            return 1;
        }
        solve_B(B);
    }
    return 0;
}
