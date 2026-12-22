/*
 * g3_prune.c -- Stage 238.  The three-block lemma G_3(B) in O(B^3) instead of O(B^4).
 *
 * CORE_AXES: positivity is the size cut x_0 < 2^B on a positive odd integer (the pruning lemma is
 *   exactly "an integer that small cannot also satisfy a long 2-adic condition unless a window of
 *   3^{-s} repeats"); all-prime integrality is c = 1 in m_i 3^{k_i} - 1 = 2^{r_i} x_{i+1}, every
 *   quantity an exact integer.
 * KILL_GATE_1_STAGE: the pruned program must reproduce every stored exhaustive value of G_3
 *   (57 widths, B <= 1443) and its candidate list must contain every tuple the lemma says it
 *   contains (recall test against the exhaustive loop); one mismatch kills the stage.
 *
 * Setting, classes E3 and E4, window arithmetic and FALLBACK lines: exactly as in g3_exact.c,
 * whose E3 loop and E4 inner step are kept verbatim.  The one change is in class E4.
 *
 * Pruning lemma.  Let (k_0, r_0, k_1, r_1) be an E4 tuple, R = r_0 + r_1, w = B - k_0,
 * s = k_0 + k_1, k_2 = (B - k_0 - r_0 - k_1 - r_1) + e, so k_0 + k_1 + k_2 = B - R + e.
 *  (i)  If e <= R - 3 the tuple cannot beat the generic bounds: k-sum <= B - 3, and
 *       u <= B + (delta-1)(B-3) - R - 1 + 1e-8 B <= generic u  (u_0 <= B, R >= 2).
 *  (ii) e >= W  iff  floor(X / 2^w) = 0 mod 2^W, X = J_{k0} - 2^{r0} J_{k0} + 2^{r0+k1} J_s
 *       - 2^{r0+k1+r1} J_s.  Taking floors term by term costs a correction kappa in {-2,-1,0,1}:
 *           win_s(p) = win_{k0}(w) - win_{k0}(w - r_0) + win_s(q) + kappa   (mod 2^W),
 *       win_j(t) = bits [t, t+W) of J_j,  q = B - s - r_0,  p = q - r_1  (all positions >= 1).
 * So with RD = W + 1: tuples with R <= RD are enumerated directly (pass A, O(B^2 W^2)), and a
 * tuple with R >= W + 2 matters only if e >= R - 2 >= W, hence only if the window of J_s at p
 * equals one of four known values (pass B: one hash table per s, O(B^3) lookups).  Every match
 * is printed as a CAND line and settled in exact integers by the Python driver, like a FALLBACK.
 *
 * Output (pass A handles k_0 % nproc == idx, pass B handles s % nproc == idx):
 *   FALLBACK B type k0 r0 k1 r1
 *   CAND B 4 k0 r0 k1 r1
 *   TRUE B 4 k0 r0 k1 r1        (dump mode only: exhaustive list of R >= W+2 tuples with e >= W)
 *   RESULT B best_a atype ak0 ar0 ak1 ar1 best_u utype uk0 ur0 uk1 ur1 tuples fallbacks
 *   PASSB B lookups candidates
 *
 * Build:  clang -O3 -Wall -Wextra g3_prune.c -o g3_prune -lm
 * Usage:  g3_prune B nproc idx [W [dump]]      W = 32 by default; 3 <= W <= 32
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

#define DELTA_HI 1.5849625007211563

static long NL; /* limbs per J_s */

static inline u64 limb(const u64 *a, long i) { return (i < 0 || i >= NL) ? 0 : a[i]; }

/* 192 bits of a starting at bit q (q may be negative; bits below 0 are 0) */
static inline void window(const u64 *a, long q, u64 out[3]) {
    long li = q >> 6;
    int sh = (int)(q & 63);
    for (int j = 0; j < 3; j++) {
        u64 lo = limb(a, li + j);
        if (sh == 0) {
            out[j] = lo;
        } else {
            u64 hi = limb(a, li + j + 1);
            out[j] = (lo >> sh) | (hi << (64 - sh));
        }
    }
}

/* bits [t, t+64) of a, t >= 0 (limbs past the end read as 0) */
static inline u64 wbits(const u64 *a, long t) {
    long li = t >> 6;
    int sh = (int)(t & 63);
    u64 lo = limb(a, li);
    if (sh == 0) return lo;
    return (lo >> sh) | (limb(a, li + 1) << (64 - sh));
}

static inline u64 bit_at(const u64 *a, long q) {
    if (q < 0) return 0;
    return (a[q >> 6] >> (q & 63)) & 1ULL;
}

static inline void sub3(u64 r[3], const u64 a[3], const u64 b[3]) {
    u128 t = (u128)a[0] - b[0];
    r[0] = (u64)t;
    u64 bo = (u64)(t >> 64) & 1ULL;
    t = (u128)a[1] - b[1] - bo;
    r[1] = (u64)t;
    bo = (u64)(t >> 64) & 1ULL;
    r[2] = a[2] - b[2] - bo;
}

static inline void add3(u64 r[3], const u64 a[3], const u64 b[3]) {
    u128 t = (u128)a[0] + b[0];
    r[0] = (u64)t;
    u64 c = (u64)(t >> 64);
    t = (u128)a[1] + b[1] + c;
    r[1] = (u64)t;
    c = (u64)(t >> 64);
    r[2] = a[2] + b[2] + c;
}

/* could a carry in {-2,-1,0,1} entering the lowest bit reach the top word? */
static inline int ambiguous(const u64 r[3]) {
    if (r[1] == 0 && r[0] <= 1) return 1;
    if (r[1] == ~0ULL && r[0] == ~0ULL) return 1;
    return 0;
}

/* upper bound for log2(m_0); r[1] holds bits [w-64, w) of X */
static inline double log2_m0_hi(const u64 r[3], long w) {
    return (double)(w - 64) + log2((double)r[1] * (1.0 + 4.5e-16) + 2.0) + 1e-11;
}

int main(int argc, char **argv) {
    if (argc < 4 || argc > 6) {
        fprintf(stderr, "usage: %s B nproc idx [W [dump]]\n", argv[0]);
        return 2;
    }
    long WD = (argc >= 5) ? atol(argv[4]) : 32;
    int dump = (argc == 6);
    if (WD < 3 || WD > 32) {
        fprintf(stderr, "W out of range\n");
        return 2;
    }
    const long RD = WD + 1; /* pass A enumerates r0 + r1 <= RD */
    long B = atol(argv[1]);
    long P = atol(argv[2]);
    long idx = atol(argv[3]);
    if (B < 4 || P < 1 || idx < 0 || idx >= P) {
        fprintf(stderr, "bad arguments\n");
        return 2;
    }
    long M = B + 128; /* J_s is kept mod 2^M, rounded up to whole limbs */
    NL = (M + 63) / 64 + 1;

    u64 *J = calloc((size_t)(B + 1) * (size_t)NL, sizeof(u64));
    u64 *P3 = calloc((size_t)(B + 1), sizeof(u64));
    if (!J || !P3) {
        fprintf(stderr, "out of memory\n");
        return 2;
    }
    /* J_0 = 1, J_{s+1} = J_s * inv3 mod 2^(64 NL), inv3 = ...AAAB */
    J[0] = 1;
    P3[0] = 1;
    for (long s = 0; s < B; s++) {
        const u64 *a = J + s * NL;
        u64 *b = J + (s + 1) * NL;
        for (long i = 0; i < NL; i++) b[i] = 0;
        for (long i = 0; i < NL; i++) {
            u64 carry = 0;
            u64 ai = a[i];
            if (ai == 0) continue;
            for (long j = 0; i + j < NL; j++) {
                u64 cj = (j == 0) ? 0xAAAAAAAAAAAAAAABULL : 0xAAAAAAAAAAAAAAAAULL;
                u128 t = (u128)ai * cj + b[i + j] + carry;
                b[i + j] = (u64)t;
                carry = (u64)(t >> 64);
            }
        }
        /* check 3 * J_{s+1} == J_s mod 2^(64 NL) */
        u64 carry = 0;
        for (long i = 0; i < NL; i++) {
            u128 t = (u128)b[i] * 3 + carry;
            if ((u64)t != a[i]) {
                fprintf(stderr, "inverse check failed at s=%ld limb %ld\n", s, i);
                return 3;
            }
            carry = (u64)(t >> 64);
        }
        P3[s + 1] = P3[s] * 3ULL;
    }

    const double dm1 = DELTA_HI - 1.0;
    const double margin = 1e-8 * (double)B;
    long best_a = -1, ak0 = 0, ar0 = 0, ak1 = 0, ar1 = 0;
    int atype = 0;
    double best_u = -1e300;
    long uk0 = 0, ur0 = 0, uk1 = 0, ur1 = 0;
    int utype = 0;
    unsigned long long tuples = 0, fallbacks = 0;

    for (long k0 = 1; k0 <= B - 3; k0++) {
        if (k0 % P != idx) continue;
        long w = B - k0;
        long base = w - 128;
        const u64 *J0 = J + k0 * NL;
        u64 T1[3], T2[3], A[3], T3[3], R0[3], W4[3], R[3];
        window(J0, base, T1);
        for (long r0 = 1; r0 <= B - 2 - k0; r0++) {
            window(J0, base - r0, T2);
            sub3(A, T1, T2);
            for (long k1 = 1; k1 <= B - 1 - k0 - r0; k1++) {
                long s = k0 + k1;
                const u64 *Js = J + s * NL;
                window(Js, base - r0 - k1, T3);
                add3(R0, A, T3);
                /* ---- class E3 ---- */
                tuples++;
                {
                    u64 H = R0[2];
                    int fb = (H == 0) || ambiguous(R0);
                    long e = 0, k2 = 0;
                    if (!fb) {
                        e = __builtin_ctzll(H);
                        u64 t = (0ULL - H * P3[s]) >> e;
                        u64 tt = t + 1ULL;
                        k2 = (tt == 0) ? 64 : __builtin_ctzll(tt);
                        if (k2 >= 64 - e) fb = 1;
                    }
                    if (fb) {
                        printf("FALLBACK %ld 3 %ld %ld %ld 0\n", B, k0, r0, k1);
                        fallbacks++;
                    } else {
                        long r1 = (B - k0 - r0 - k1) + e;
                        long ksum = k0 + k1 + k2;
                        if (ksum > best_a) {
                            best_a = ksum; atype = 3; ak0 = k0; ar0 = r0; ak1 = k1; ar1 = r1;
                        }
                        double uf = (double)B + dm1 * (double)ksum - (double)r0 - (double)r1 - 1.0 + margin;
                        if (uf > best_u) {
                            double u0 = (double)k0 + log2_m0_hi(R0, w);
                            double u3 = u0 + dm1 * (double)ksum - (double)r0 - (double)r1 - 1.0 + margin;
                            if (u3 > best_u) {
                                best_u = u3; utype = 3; uk0 = k0; ur0 = r0; uk1 = k1; ur1 = r1;
                            }
                        }
                    }
                }
                /* ---- class E4 ---- */
                long n = B - 1 - k0 - r0 - k1;
                if (!dump && n > RD - r0) n = RD - r0; /* the rest belongs to pass B */
                if (n < 1) continue;
                long q = base - r0 - k1 - 1;
                window(Js, q, W4);
                for (long r1 = 1; r1 <= n; r1++) {
                    sub3(R, R0, W4);
                    u64 H = R[2];
                    int fb4 = H == 0 || ((R[1] + 1ULL) <= 1ULL && ambiguous(R));
                    if (dump && r0 + r1 > RD) { /* exhaustive list for the recall test; not fed to RESULT */
                        if (fb4 || __builtin_ctzll(H) >= WD) printf("TRUE %ld 4 %ld %ld %ld %ld\n", B, k0, r0, k1, r1);
                    } else if (__builtin_expect(fb4, 0)) {
                        printf("FALLBACK %ld 4 %ld %ld %ld %ld\n", B, k0, r0, k1, r1);
                        fallbacks++;
                    } else {
                        long e = __builtin_ctzll(H);
                        long ksum = B - r0 - r1 + e;
                        if (ksum > best_a) {
                            best_a = ksum; atype = 4; ak0 = k0; ar0 = r0; ak1 = k1; ar1 = r1;
                        }
                        double uf = (double)B + dm1 * (double)ksum - (double)r0 - (double)r1 - 1.0 + margin;
                        if (uf > best_u) {
                            double u0 = (double)k0 + log2_m0_hi(R, w);
                            double u3 = u0 + dm1 * (double)ksum - (double)r0 - (double)r1 - 1.0 + margin;
                            if (u3 > best_u) {
                                best_u = u3; utype = 4; uk0 = k0; ur0 = r0; uk1 = k1; ur1 = r1;
                            }
                        }
                    }
                    /* slide the window of J_s down by one bit */
                    q--;
                    W4[2] = (W4[2] << 1) | (W4[1] >> 63);
                    W4[1] = (W4[1] << 1) | (W4[0] >> 63);
                    W4[0] = (W4[0] << 1) | bit_at(Js, q);
                }
                tuples += (unsigned long long)n;
            }
        }
    }
    /* ---- pass B: window matching for the E4 tuples with r0 + r1 >= WD + 2 ---- */
    unsigned long long lookups = 0, cands = 0;
    {
        const uint32_t mask = (WD == 32) ? 0xFFFFFFFFu : ((1u << WD) - 1u);
        long cap = 16;
        while (cap < 4 * (B + 1)) cap <<= 1;
        uint32_t *hkey = malloc((size_t)cap * sizeof(uint32_t));
        uint32_t *hpos = malloc((size_t)cap * sizeof(uint32_t));
        uint32_t *win = malloc((size_t)(B + 2) * sizeof(uint32_t));
        if (!hkey || !hpos || !win) {
            fprintf(stderr, "out of memory\n");
            return 2;
        }
        for (long s = 2; s <= B - 3; s++) {
            if (s % P != idx) continue;
            const long pmax = B - s - WD - 2; /* p <= pmax  <=>  r0 + r1 >= WD + 2 */
            if (pmax < 1) continue;
            const u64 *Js = J + s * NL;
            const long qmax = B - s - 1; /* q = B - s - r0, r0 >= 1 */
            for (long t = 1; t <= qmax; t++) win[t] = (uint32_t)(wbits(Js, t)) & mask;
            long ts = 16;
            int lg = 4;
            while (ts < 4 * pmax) { ts <<= 1; lg++; }
            memset(hpos, 0, (size_t)ts * sizeof(uint32_t));
            for (long p = 1; p <= pmax; p++) {
                uint32_t h = (uint32_t)((win[p] * 0x9E3779B1u) >> (32 - lg));
                while (hpos[h]) h = (h + 1) & (uint32_t)(ts - 1);
                hkey[h] = win[p];
                hpos[h] = (uint32_t)p;
            }
            for (long k0 = 1; k0 <= s - 1; k0++) {
                const long k1 = s - k0, w = B - k0;
                const u64 *J0 = J + k0 * NL;
                const uint32_t i1 = (uint32_t)wbits(J0, w);
                for (long q = 2; q <= qmax; q++) {
                    /* r0 = B - s - q, and w - r0 = k1 + q */
                    const uint32_t t0 = i1 - (uint32_t)wbits(J0, k1 + q) + win[q];
                    for (int kap = -2; kap <= 1; kap++) {
                        const uint32_t key = (t0 + (uint32_t)kap) & mask;
                        uint32_t h = (uint32_t)((key * 0x9E3779B1u) >> (32 - lg));
                        lookups++;
                        while (hpos[h]) {
                            if (hkey[h] == key && (long)hpos[h] < q) {
                                printf("CAND %ld 4 %ld %ld %ld %ld\n", B, k0, B - s - q, k1, q - (long)hpos[h]);
                                cands++;
                            }
                            h = (h + 1) & (uint32_t)(ts - 1);
                        }
                    }
                }
            }
        }
        free(hkey);
        free(hpos);
        free(win);
    }
    printf("PASSB %ld %llu %llu\n", B, lookups, cands);
    printf("RESULT %ld %ld %d %ld %ld %ld %ld %.17g %d %ld %ld %ld %ld %llu %llu\n", B, best_a, atype, ak0,
           ar0, ak1, ar1, best_u, utype, uk0, ur0, uk1, ur1, tuples, fallbacks);
    free(J);
    free(P3);
    return 0;
}
