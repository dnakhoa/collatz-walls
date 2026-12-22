/*
 * rho_k with a 16-bit vector: the program of syracuse_rho.c (ledger Section 32, Proposition 32.B) in a
 * storage format that lets level 20 fit in 16 GB.  Same operator, same certificate, less memory.
 *
 * Residues m = 3j + 2 modulo 3^k, j in [0, N), N = 3^(k-1), M = N / 3; chain j -> (4j + 2) mod N (m -> 4m);
 *   side term:  j = 3t     : (3/4) cb[(4t) mod M]        (m = 2 mod 9, node (4m-2)/3)
 *               j = 3t + 2 : (3/2) cb[(2t+1) mod M]      (m = 8 mod 9, node (2m-1)/3)
 *               j = 3t + 1 : 0                           (m = 5 mod 9)
 *   cb[t] = min over the three lifts t, t + M, t + 2M;   G(c)_j = s_j + G(c)_{4j+2} / 4.
 *
 * Storage.  The vector c is kept as one 16-bit code per residue: code e stands for exp(-(65535 - e) * DELTA),
 * DELTA = LRANGE / 65535, so neighbouring codes differ by a factor 1 + 1.8e-4.  The minimum over lifts is the
 * minimum of the codes.  During the walk round the cycle the value at j is read only when j itself is
 * visited (the children enter through cb, computed before the walk), so c <- sqrt(c G(c)) is done in place.
 * Memory: 2 N + 2 M bytes (3.1 GB at level 20).
 *
 * Certificate (exact, 64-bit and 128-bit integers; the rounding of the vector costs tightness, not validity).
 *   C_j = CT[code_j], CT[e] = floor(exp(-(65535 - e) DELTA) 2^38) + 1, a fixed table of 65536 positive
 *   integers, non-decreasing in e (asserted), so the minimum over lifts of C is CT[minimum code].
 *   H is defined by one walk backwards round the single cycle of m -> 4m:
 *       H_j = floor((S4_j(C) + H_{4j+2}) / 4),   S4_j = 4 * side term in integers,
 *   so 4 H_j <= S4_j(C) + H_{4j+2} holds by construction inside each of the four arcs.  Checked explicitly:
 *   4^-1 has order exactly N modulo 3^k (one cycle through all residues), each step inverts m -> 4m, the
 *   inequality at the four points where the arcs join, and p = min_j floor(2^20 H_j / C_j).
 *   Then H_j <= G(C)_j and 2^20 H_j >= p C_j for every j, so G(C) >= (p / 2^20) C and rho_k >= p / 2^20.
 *   With cert = 1 (small levels) H is also stored and both inequalities are verified in a separate pass over
 *   all j; the two modes must print the same p.
 *
 * Build:  cc -O2 -o syracuse_rho16 syracuse_rho16.c -lpthread
 * Usage:  syracuse_rho16 k [maxit] [cert]        cert = 1 stored and re-verified, 2 streamed (default 2)
 */
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NT 4
#define LRANGE 12.0
static const double DELTA = LRANGE / 65535.0;
static int K;
static uint64_t MOD, N, M;
static uint16_t *c16, *cb16;
static double T[65536];
static int64_t CT[65536];
static int64_t *H;
static double RREF;
static int back_t[4];

static inline uint64_t back(uint64_t m) { return (m + (uint64_t)back_t[m & 3] * MOD) >> 2; }
static inline uint64_t fwd(uint64_t m) { return (4 * m) % MOD; }

static inline double side(uint64_t j) {
    uint64_t t = j / 3; unsigned r = (unsigned)(j - 3 * t);
    if (r == 0) return 0.75 * T[cb16[(4 * t) % M]];
    if (r == 2) return 1.5 * T[cb16[(2 * t + 1) % M]];
    return 0;
}
static inline int64_t side4(uint64_t j) {          /* 4 times the side term, in integers */
    uint64_t t = j / 3; unsigned r = (unsigned)(j - 3 * t);
    if (r == 0) return 3 * CT[cb16[(4 * t) % M]];
    if (r == 2) return 6 * CT[cb16[(2 * t + 1) % M]];
    return 0;
}

typedef struct {
    uint64_t m0, len, mend, bad, clamps;
    int mode;                                       /* 0 iteration, 1 certificate stored, 2 certificate streamed */
    double rmin, rmax;
    int64_t hstart, hend, hmax, p;
} arc_t;

static void *arc_run(void *arg) {
    arc_t *a = (arc_t *)arg;
    uint64_t m = a->m0, f[61];
    f[0] = m;
    for (int i = 1; i <= 60; i++) f[i] = fwd(f[i - 1]);
    a->bad = 0; a->clamps = 0;
    if (a->mode == 0) {
        double v = 0, inv = 0.5 / DELTA, lref = log(RREF);
        for (int i = 60; i >= 0; i--) v = side((f[i] - 2) / 3) + 0.25 * v;
        double prev = v;
        a->rmin = 1e300; a->rmax = 0;
        for (uint64_t n = 0; n < a->len; n++) {
            if (n) { m = back(m); prev = side((m - 2) / 3) + 0.25 * prev; }
            uint64_t j = (m - 2) / 3;
            double r = prev / T[c16[j]];
            if (r < a->rmin) a->rmin = r;
            if (r > a->rmax) a->rmax = r;
            long e = (long)c16[j] + lround((log(r) - lref) * inv);      /* log of sqrt(c G(c)), up to a constant */
            if (e < 0) { e = 0; a->clamps++; }
            if (e > 65535) { e = 65535; a->clamps++; }
            c16[j] = (uint16_t)e;
        }
    } else {
        int64_t v = 0;
        for (int i = 60; i >= 0; i--) v = (side4((f[i] - 2) / 3) + v) / 4;      /* floor: all terms >= 0 */
        int64_t prev = v;
        a->hstart = v; a->p = INT64_MAX; a->hmax = 0;
        for (uint64_t n = 0; n < a->len; n++) {
            if (n) {
                uint64_t mm = back(m);
                if (fwd(mm) != m || mm % 3 != 2) a->bad++;
                m = mm;
                prev = (side4((m - 2) / 3) + prev) / 4;                         /* H at m from H at 4m */
            }
            uint64_t j = (m - 2) / 3;
            int64_t cj = CT[c16[j]];
            if (prev < 0 || cj <= 0) a->bad++;
            if (prev > a->hmax) a->hmax = prev;
            int64_t r = (int64_t)(((unsigned __int128)prev << 20) / (unsigned __int128)cj);
            if (r < a->p) a->p = r;
            if (a->mode == 1) H[j] = prev;
        }
        a->hend = prev; a->mend = m;
    }
    return NULL;
}

static uint64_t powmod(uint64_t b, uint64_t e) {
    unsigned __int128 r = 1, x = b % MOD;
    while (e) { if (e & 1) r = r * x % MOD; x = x * x % MOD; e >>= 1; }
    return (uint64_t)r;
}

static void run(arc_t *arcs, int mode) {
    uint64_t q = back(1);
    pthread_t th[NT];
    for (int a = 0; a < NT; a++) {
        uint64_t start = (uint64_t)a * (N / NT), end = (a == NT - 1) ? N : (uint64_t)(a + 1) * (N / NT);
        arcs[a].m0 = (uint64_t)((unsigned __int128)2 * powmod(q, start) % MOD);
        arcs[a].len = end - start; arcs[a].mode = mode;
        if (pthread_create(&th[a], NULL, arc_run, &arcs[a])) { fprintf(stderr, "thread not started\n"); exit(1); }
    }
    for (int a = 0; a < NT; a++) pthread_join(th[a], NULL);
}

static void lifts(void) {          /* shift the codes so that the largest is 65535, then the minima over lifts */
    uint16_t mx = 0;
    for (uint64_t j = 0; j < N; j++) if (c16[j] > mx) mx = c16[j];
    uint16_t sh = (uint16_t)(65535 - mx);
    if (sh) for (uint64_t j = 0; j < N; j++) c16[j] = (uint16_t)(c16[j] + sh);
    for (uint64_t t = 0; t < M; t++) {
        uint16_t x = c16[t], y = c16[t + M], z = c16[t + 2 * M], mn = x < y ? x : y;
        cb16[t] = mn < z ? mn : z;
    }
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: syracuse_rho16 k [maxit] [cert]\n"); return 2; }
    K = atoi(argv[1]);
    int maxit = argc > 2 ? atoi(argv[2]) : 400, cert = argc > 3 ? atoi(argv[3]) : 2;
    MOD = 1; for (int i = 0; i < K; i++) MOD *= 3;
    N = MOD / 3; M = N / 3;
    for (int r = 0; r < 4; r++) for (int t = 0; t < 4; t++) if (((uint64_t)r + (uint64_t)t * (MOD & 3)) % 4 == 0) back_t[r] = t;
    for (int e = 0; e < 65536; e++) {
        T[e] = exp(-(65535 - e) * DELTA);
        CT[e] = (int64_t)floor(T[e] * 274877906944.0) + 1;                      /* 2^38 */
    }
    for (int e = 1; e < 65536; e++) if (CT[e] < CT[e - 1] || CT[e - 1] <= 0) { fprintf(stderr, "table not monotone\n"); return 1; }
    c16 = malloc(N * sizeof(uint16_t)); cb16 = malloc(M * sizeof(uint16_t));
    if (!c16 || !cb16) { fprintf(stderr, "out of memory\n"); return 1; }
    for (uint64_t j = 0; j < N; j++) c16[j] = 65535;
    arc_t arcs[NT];
    double best = 0, rmin = 0, rmax = 0; int since = 0;
    RREF = 1.6;                                                                 /* above max Z_1 = 11/7 */
    for (int it = 1; it <= maxit; it++) {
        lifts();
        run(arcs, 0);
        rmin = 1e300; rmax = 0; uint64_t clamps = 0;
        for (int a = 0; a < NT; a++) {
            if (arcs[a].rmin < rmin) rmin = arcs[a].rmin;
            if (arcs[a].rmax > rmax) rmax = arcs[a].rmax;
            clamps += arcs[a].clamps;
        }
        RREF = rmax;
        if (rmin > best + 1e-6) { best = rmin; since = 0; } else since++;
        int stop = (it >= 60 && since >= 25) || it == maxit;
        if (it % 20 == 0 || stop) {
            printf("k=%d it=%d min %.9f max %.9f beta<= %.6f clamps %llu\n", K, it, rmin, rmax,
                   1 + log(1 / rmin) / log(3.0), (unsigned long long)clamps);
            fflush(stdout);
        }
        if (stop) break;
    }
    /* the vector now in c16 is the one certified; its own ratios are computed exactly below */
    lifts();
    uint16_t mn = 65535; for (uint64_t j = 0; j < N; j++) if (c16[j] < mn) mn = c16[j];
    printf("RESULT k=%d rho_float(last iteration)=%.9f spread=%.2e kappa=%.3e\n", K, rmin, rmax - rmin, T[mn]);
    uint64_t q = back(1), bad = 0, total = 0;
    if (fwd(q) != 1 || powmod(q, N) != 1 || powmod(q, N / 3) == 1) bad++;       /* one cycle of length N */
    if (cert == 1) { H = calloc(N, sizeof(int64_t)); if (!H) { fprintf(stderr, "out of memory (certificate)\n"); return 1; } }
    run(arcs, cert == 1 ? 1 : 2);
    int64_t p = INT64_MAX, hmax = 0;
    for (int a = 0; a < NT; a++) {
        arc_t *pv = &arcs[(a + NT - 1) % NT];                                   /* the arc that ends at 4 m0 */
        bad += arcs[a].bad; total += arcs[a].len;
        if (fwd(arcs[a].m0) != pv->mend) bad++;
        if (4 * arcs[a].hstart > side4((arcs[a].m0 - 2) / 3) + pv->hend) bad++;
        if (arcs[a].p < p) p = arcs[a].p;
        if (arcs[a].hmax > hmax) hmax = arcs[a].hmax;
    }
    if (total != N || hmax >= ((int64_t)1 << 42) || p <= 0) bad++;
    if (cert == 1) {                               /* separate pass over the stored certificate */
        int64_t p2 = INT64_MAX;
        for (uint64_t j = 0; j < N; j++) {
            int64_t hj = H[j], cj = CT[c16[j]];
            if (hj < 0 || hj >= ((int64_t)1 << 42) || cj <= 0) { bad++; continue; }
            if (4 * hj > side4(j) + H[(4 * j + 2) % N]) bad++;
            int64_t r = (hj << 20) / cj;
            if (r < p2) p2 = r;
        }
        for (uint64_t j = 0; j < N; j++) if (H[j] >= 0 && H[j] < ((int64_t)1 << 42) && (H[j] << 20) < p2 * CT[c16[j]]) bad++;
        if (p2 != p) bad++;
    }
    printf("CERT%d k=%d residues=%llu violations=%llu p=%lld rho>=%.9f beta<=%.6f\n", cert == 1 ? 1 : 2, K,
           (unsigned long long)N, (unsigned long long)bad, (long long)p, (double)p / 1048576.0,
           1 + log(1048576.0 / (double)p) / log(3.0));
    return bad != 0;
}
