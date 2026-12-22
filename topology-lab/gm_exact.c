/*
 * gm_exact.c -- the m-block lemma G_m(B) by exhaustive search over the exceptional classes.
 *
 * For odd x_0 < 2^B, with x_i + 1 = m_i 2^{k_i} and m_i 3^{k_i} - 1 = 2^{r_i} x_{i+1}, the parity word of
 * x_0 is 1^{k_0} 0^{r_0} 1^{k_1} 0^{r_1} ...   A prefix (p_1, ..., p_j) of run lengths with sum s < B and
 * j <= 2m - 2 fixes one x_0 < 2^B: the one whose (j+1)-th run reaches letter B.  Every other odd x_0 < 2^B
 * has 2m - 1 complete runs inside its first B letters (the generic class: k-sum <= B - m).
 *
 * The x_0 of a prefix is m_0 2^{k_0} - 1 with, modulo 2^{B - k_0},
 *     m_0 = 3^{-K_0} - 3^{-K_0} 2^{T_0 + r_0} + 3^{-K_1} 2^{T_1} - 3^{-K_1} 2^{T_1 + r_1} + ...
 * (K_i = k_0 + ... + k_i, T_i = r_0 + k_1 + ... + k_i), one term per run.  Each x_0 is then run through i = 1..m
 * blocks in exact multi-limb integers.  A block whose product would not fit is printed as FALLBACK
 * and settled by the Python side.
 *
 * Usage: gm_exact B m nproc idx        (2 <= m <= 7, 4 <= B <= 190; shard = k_0 % nproc == idx)
 * Output:
 *   FALLBACK j p_1 .. p_j
 *   A i value j p_1 .. p_j             best k_0 + .. + k_{i-1} in this shard (i = 1..m), with its prefix
 *   U i value j p_1 .. p_j             best u_0 + (delta-1) a_i - r_0 - .. - r_{i-2} - 1 + 1e-8 B (i = 2..m)
 *   RESULT B m idx sims
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NL 6
#define NBITS (64 * NL)
#define KMAX 236
#define MMAX 7
#define DELTA_HI 1.5849625007211563
#define DM1 (DELTA_HI - 1.0)

typedef struct { uint64_t v[NL]; } big;

static big INV3[200];
static big POW3[KMAX + 1];
static int BL3[KMAX + 1];

static int B, M, P, IDX;
static double PAD;
static int pre[2 * MMAX];
static long long sims = 0;

static int best_a[MMAX + 1];
static int wit_a[MMAX + 1][2 * MMAX], wit_aj[MMAX + 1];
static double best_u[MMAX + 1];
static int wit_u[MMAX + 1][2 * MMAX], wit_uj[MMAX + 1];

static inline int bitlen(const big *x) {
    for (int i = NL - 1; i >= 0; i--)
        if (x->v[i]) return 64 * i + 64 - __builtin_clzll(x->v[i]);
    return 0;
}

static inline int ctz_big(const big *x) {
    for (int i = 0; i < NL; i++)
        if (x->v[i]) return 64 * i + __builtin_ctzll(x->v[i]);
    return NBITS;
}

static inline void shr_big(big *x, int s) {
    int w = s >> 6, b = s & 63;
    for (int i = 0; i < NL; i++) {
        uint64_t lo = (i + w < NL) ? x->v[i + w] : 0;
        uint64_t hi = (i + w + 1 < NL) ? x->v[i + w + 1] : 0;
        x->v[i] = b ? ((lo >> b) | (hi << (64 - b))) : lo;
    }
}

/* out = a << s (mod 2^NBITS) */
static inline void shl_to(big *out, const big *a, int s) {
    int w = s >> 6, b = s & 63;
    for (int i = NL - 1; i >= 0; i--) {
        uint64_t hi = (i - w >= 0) ? a->v[i - w] : 0;
        uint64_t lo = (i - w - 1 >= 0) ? a->v[i - w - 1] : 0;
        out->v[i] = b ? ((hi << b) | (lo >> (64 - b))) : hi;
    }
}

static inline void add_big(big *x, const big *y) {
    unsigned __int128 c = 0;
    for (int i = 0; i < NL; i++) {
        c += (unsigned __int128)x->v[i] + y->v[i];
        x->v[i] = (uint64_t)c;
        c >>= 64;
    }
}

static inline void sub_big(big *x, const big *y) {
    uint64_t br = 0;
    for (int i = 0; i < NL; i++) {
        uint64_t a = x->v[i], b = y->v[i];
        uint64_t d = a - b - br;
        br = (a < b) || (a == b && br);
        x->v[i] = d;
    }
}

static inline void inc_big(big *x) {
    for (int i = 0; i < NL; i++)
        if (++x->v[i]) break;
}

static inline void dec_big(big *x) {
    for (int i = 0; i < NL; i++)
        if (x->v[i]--) break;
}

/* out = a * b; the caller guarantees bitlen(a) + bitlen(b) <= NBITS */
static inline void mul_big(big *out, const big *a, const big *b) {
    int la = (bitlen(a) + 63) >> 6, lb = (bitlen(b) + 63) >> 6;
    uint64_t r[2 * NL];
    memset(r, 0, sizeof r);
    for (int i = 0; i < la; i++) {
        unsigned __int128 c = 0;
        for (int j = 0; j < lb; j++) {
            c += (unsigned __int128)a->v[i] * b->v[j] + r[i + j];
            r[i + j] = (uint64_t)c;
            c >>= 64;
        }
        r[i + lb] = (uint64_t)c;
    }
    memcpy(out->v, r, sizeof out->v);
}

/* out = a * b (mod 2^NBITS) */
static void mul_trunc(big *out, const big *a, const big *b) {
    uint64_t r[NL];
    memset(r, 0, sizeof r);
    for (int i = 0; i < NL; i++) {
        unsigned __int128 c = 0;
        for (int j = 0; i + j < NL; j++) {
            c += (unsigned __int128)a->v[i] * b->v[j] + r[i + j];
            r[i + j] = (uint64_t)c;
            c >>= 64;
        }
    }
    memcpy(out->v, r, sizeof r);
}

/* strict upper bound for log2 of the odd integer m >= 1 */
static double log2_hi(const big *m) {
    int bl = bitlen(m);
    if (bl <= 53) return log2((double)m->v[0]) + 1e-11;
    big t = *m;
    shr_big(&t, bl - 53);
    return (double)(bl - 53) + log2((double)t.v[0] + 1.0) + 1e-11;
}

/* run the x_0 with x_0 + 1 = X through up to M blocks and feed the records; j = prefix length */
static void simulate(const big *X0, int j) {
    big X = *X0, Mi, Y;
    int a = 0, rsum = 0;
    double u0 = 0.0;
    int have_u0 = 0;
    big m0;
    int k0 = 0;
    sims++;
    for (int i = 0; i < M; i++) {
        int k = ctz_big(&X);
        Mi = X;
        shr_big(&Mi, k);
        if (i == 0) { m0 = Mi; k0 = k; }
        a += k;
        int blocks = i + 1;
        if (a > best_a[blocks]) {
            best_a[blocks] = a;
            wit_aj[blocks] = j;
            memcpy(wit_a[blocks], pre, sizeof(int) * (size_t)j);
        }
        if (blocks >= 2) {
            double quick = (double)B + DM1 * (double)a - (double)rsum - 1.0 + PAD;
            if (quick > best_u[blocks]) {
                if (!have_u0) { u0 = (double)k0 + log2_hi(&m0); have_u0 = 1; }
                double u = u0 + DM1 * (double)a - (double)rsum - 1.0 + PAD;
                if (u > best_u[blocks]) {
                    best_u[blocks] = u;
                    wit_uj[blocks] = j;
                    memcpy(wit_u[blocks], pre, sizeof(int) * (size_t)j);
                }
            }
        }
        if (blocks == M) break;
        if (k > KMAX || bitlen(&Mi) + BL3[k] > NBITS - 2) {
            printf("FALLBACK %d", j);
            for (int t = 0; t < j; t++) printf(" %d", pre[t]);
            printf("\n");
            return;
        }
        mul_big(&Y, &Mi, &POW3[k]);
        dec_big(&Y);
        int r = ctz_big(&Y);
        rsum += r;
        shr_big(&Y, r);
        X = Y;
        inc_big(&X);
    }
}

/* prefix of j runs with sum s; acc = m_0 modulo 2^NBITS; K = sum of the 1-runs; T = s - k_0 */
static void node(int j, int s, const big *acc, int K, int T) {
    int k0 = pre[0];
    int w = B - k0;
    big m0 = *acc, X;
    /* reduce modulo 2^w */
    int wl = w >> 6, wb = w & 63;
    for (int i = wl + 1; i < NL; i++) m0.v[i] = 0;
    if (wl < NL) m0.v[wl] &= wb ? ((1ULL << wb) - 1ULL) : 0ULL;
    shl_to(&X, &m0, k0);
    simulate(&X, j);
    if (j >= 2 * M - 2) return;
    big term, child;
    for (int p = 1; s + p < B; p++) {
        pre[j] = p;
        child = *acc;
        if (j & 1) { /* a 0-run r_i */
            shl_to(&term, &INV3[K], T + p);
            sub_big(&child, &term);
            node(j + 1, s + p, &child, K, T + p);
        } else { /* a 1-run k_i */
            shl_to(&term, &INV3[K + p], T + p);
            add_big(&child, &term);
            node(j + 1, s + p, &child, K + p, T + p);
        }
    }
}

int main(int argc, char **argv) {
    if (argc != 5) {
        fprintf(stderr, "usage: %s B m nproc idx\n", argv[0]);
        return 2;
    }
    B = atoi(argv[1]);
    M = atoi(argv[2]);
    P = atoi(argv[3]);
    IDX = atoi(argv[4]);
    if (B < 4 || B > 190 || M < 2 || M > MMAX || P < 1 || IDX < 0 || IDX >= P) {
        fprintf(stderr, "bad arguments\n");
        return 2;
    }
    PAD = 1e-8 * (double)B;

    big one, inv3;
    memset(&one, 0, sizeof one);
    one.v[0] = 1;
    for (int i = 0; i < NL; i++) inv3.v[i] = 0xAAAAAAAAAAAAAAAAULL;
    inv3.v[0] = 0xAAAAAAAAAAAAAAABULL;
    INV3[0] = one;
    for (int k = 1; k < 200; k++) mul_trunc(&INV3[k], &INV3[k - 1], &inv3);
    big three;
    memset(&three, 0, sizeof three);
    three.v[0] = 3;
    POW3[0] = one;
    BL3[0] = 1;
    for (int k = 1; k <= KMAX; k++) {
        mul_trunc(&POW3[k], &POW3[k - 1], &three);
        BL3[k] = bitlen(&POW3[k]);
    }
    if (BL3[KMAX] > NBITS - 8) {
        fprintf(stderr, "power table overflow\n");
        return 2;
    }

    /* generic class: k-sum <= B - i, u <= B + (delta-1)(B - i) - i + pad */
    for (int i = 1; i <= M; i++) {
        best_a[i] = B - i;
        wit_aj[i] = -1;
        best_u[i] = (double)B + DM1 * (double)(B - i) - (double)i + PAD;
        wit_uj[i] = -1;
    }

    if (IDX == 0) { /* E_0: x_0 = 2^B - 1 */
        big X;
        shl_to(&X, &one, B);
        simulate(&X, 0);
    }
    for (int k0 = 1; k0 < B; k0++) {
        if (k0 % P != IDX) continue;
        pre[0] = k0;
        node(1, k0, &INV3[k0], k0, 0);
    }

    for (int i = 1; i <= M; i++) {
        printf("A %d %d %d", i, best_a[i], wit_aj[i]);
        for (int t = 0; t < wit_aj[i]; t++) printf(" %d", wit_a[i][t]);
        printf("\n");
    }
    for (int i = 2; i <= M; i++) {
        printf("U %d %.12f %d", i, best_u[i], wit_uj[i]);
        for (int t = 0; t < wit_uj[i]; t++) printf(" %d", wit_u[i][t]);
        printf("\n");
    }
    printf("RESULT %d %d %d %lld\n", B, M, IDX, sims);
    return 0;
}
