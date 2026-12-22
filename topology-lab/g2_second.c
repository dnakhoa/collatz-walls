/*
 * g2_second.c -- second, independent implementation of the Type-C part of the
 * two-block lemma G_2(B).  Written without reference to g2_exact.c.
 *
 * Setting.  x_0 odd, x_0 < 2^B, x_0 + 1 = m_0 2^{k_0}, w = B - k_0, so m_0 < 2^w.
 * Block 0 ends at y_0 = m_0 3^{k_0} - 1 = 2^{r_0} x_1, and k_1 = v_2(x_1 + 1).
 * Type C is: 1 <= k_0 <= B - 2, 1 <= r_0 < w, k_0 + r_0 + k_1 >= B.
 *
 * Then 2^w divides m_0 3^{k_0} + 2^{r_0} - 1, which pins m_0:
 *     m_0 = X mod 2^w,   X := (1 - 2^{r_0}) I  (mod 2^{w+64}),  I := 3^{-k_0}.
 * Writing X = m_0 + H 2^w gives m_0 3^{k_0} + 2^{r_0} - 1 = -H 3^{k_0} 2^w
 * (mod 2^{w+64}), hence k_1 = (w - r_0) + v_2(H) whenever H != 0.
 *
 * How this file computes it (all exact, no heuristics, no fallbacks except the
 * H == 0 case which is reported for the caller to settle with big integers):
 *   - I is kept as a little-endian array of 64-bit limbs and divided exactly by
 *     3 once per k_0 (one linear pass).
 *   - X = I - (I << r_0).  A 64-bit window of X at bit position p is
 *         I[p..p+64) - I[p-r_0..p-r_0+64) - borrow(p),
 *     where borrow(p) = [ I mod 2^p < (I << r_0) mod 2^p ].  That comparison is
 *     done exactly by scanning 64-bit chunks downward from p until they differ.
 *   - H is the window at p = w;  the leading bits of m_0 are the window at
 *     p = w - 64 (stepping further down in the rare case that window is zero).
 *
 * Output, one line per width:
 *   C2 B a2 k0 r0 k1 u2 uk0 ur0 uk1 u0 unresolved
 * a2  = max (k_0 + k_1) over Type C, with a witness (k0, r0, k1);
 * u2  = max of  u_0 + (delta-1)(k_0+k_1) - r_0 - 1  with u_0 = k_0 + log2(m_0)
 *       rounded up, witness (uk0, ur0, uk1) and its u0.  No safety margin added.
 * "UNRESOLVED B k0 r0" lines list pairs with H == 0 mod 2^64.
 *
 * Build:  cc -O3 -Wall -Wextra -o g2_second g2_second.c -lm
 * Usage:  ./g2_second B [B ...]
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static uint64_t *I;   /* 3^{-k0} mod 2^(64 n) */
static long n_limbs;

/* 64 bits of I starting at bit position p; positions outside [0, 64 n) read 0 */
static inline uint64_t win(long p) {
    if (p <= -64 || p >= 64 * n_limbs) return 0;
    if (p < 0) return I[0] << (-p);
    const long j = p >> 6;
    const int off = (int)(p & 63);
    uint64_t v = I[j] >> off;
    if (off && j + 1 < n_limbs) v |= I[j + 1] << (64 - off);
    return v;
}

/* borrow(p) = 1 iff (I mod 2^p) < ((I << r) mod 2^p), decided exactly */
static inline int borrow(long p, long r) {
    for (long q = p - 64; q > -64; q -= 64) {
        const uint64_t a = win(q), s = win(q - r);
        if (a != s) return a < s;
    }
    return 0;
}

/* 64-bit window of X = I - (I << r) at bit position p */
static inline uint64_t xwin(long p, long r) {
    return win(p) - win(p - r) - (uint64_t)borrow(p, r);
}

/* I <- I / 3 exactly modulo 2^(64 n) */
static void div3(void) {
    const uint64_t INV3 = 0xAAAAAAAAAAAAAAABULL;
    uint64_t c = 0;
    for (long j = 0; j < n_limbs; j++) {
        const uint64_t a = I[j];
        const uint64_t s = a - c;
        const uint64_t b = a < c;
        const uint64_t q = s * INV3;
        /* 3 q = s + 2^64 h with h in {0, 1, 2} */
        const uint64_t h = (q > 0x5555555555555555ULL) + (q > 0xAAAAAAAAAAAAAAAAULL);
        I[j] = q;
        c = h + b;
    }
}

static void run(long B) {
    const double dm1 = 0.5849625007211563; /* > log2(3) - 1 */
    n_limbs = (B + 64) / 64 + 2;
    I = calloc((size_t)n_limbs, sizeof *I);
    if (!I) { fprintf(stderr, "out of memory\n"); exit(1); }
    I[0] = 1;

    long a2 = -1, ak0 = 0, ar0 = 0, ak1 = 0;
    double u2 = -1e300, wu0 = 0.0;
    long uk0 = 0, ur0 = 0, uk1 = 0, unresolved = 0;

    for (long k0 = 1; k0 <= B - 2; k0++) {
        div3();
        const long w = B - k0;
        for (long r0 = 1; r0 < w; r0++) {
            const uint64_t H = xwin(w, r0);
            if (H == 0) {
                printf("UNRESOLVED %ld %ld %ld\n", B, k0, r0);
                unresolved++;
                continue;
            }
            const long k1 = (w - r0) + __builtin_ctzll(H);
            const long s = k0 + k1;
            if (s > a2) { a2 = s; ak0 = k0; ak1 = k1; ar0 = r0; }

            /* cheap filter with u_0 <= B, then the exact height */
            const double fast = (double)B + dm1 * (double)s - (double)r0 - 1.0;
            if (fast <= u2) continue;
            long base = w - 64;
            uint64_t T = xwin(base, r0);
            while (T == 0 && base > -64) { base -= 64; T = xwin(base, r0); }
            /* m_0 = (T + fraction) 2^base, so log2(m_0) <= base + log2(T + 1) */
            const double lg = (double)base + log2((double)T + 1.0);
            const double u0 = (double)k0 + lg;
            const double cand = u0 + dm1 * (double)s - (double)r0 - 1.0;
            if (cand > u2) { u2 = cand; uk0 = k0; ur0 = r0; uk1 = k1; wu0 = u0; }
        }
    }
    printf("C2 %ld %ld %ld %ld %ld %.9f %ld %ld %ld %.9f %ld\n",
           B, a2, ak0, ar0, ak1, u2, uk0, ur0, uk1, wu0, unresolved);
    fflush(stdout);
    free(I);
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s B [B ...]\n", argv[0]); return 2; }
    for (int i = 1; i < argc; i++) {
        const long B = atol(argv[i]);
        if (B < 4) { fprintf(stderr, "B must be >= 4\n"); return 2; }
        run(B);
    }
    return 0;
}
