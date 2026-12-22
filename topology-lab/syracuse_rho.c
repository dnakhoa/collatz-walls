/*
 * rho_k: the growth factor of the worst-digit row operator at lambda = 2 (ledger Section 32,
 * Proposition 32.B), for levels beyond the reach of syracuse_beta_direct.py.
 *
 * Residues m = 3j + 2 modulo 3^k, j in [0, N), N = 3^(k-1).  M = N / 3.
 *   chain:      j -> (4j + 2) mod N                      (m -> 4m)
 *   side term:  j = 3t     : (3/4) cb[(4t) mod M]        (m = 2 mod 9, node (4m-2)/3)
 *               j = 3t + 2 : (3/2) cb[(2t+1) mod M]      (m = 8 mod 9, node (2m-1)/3)
 *               j = 3t + 1 : 0                           (m = 5 mod 9)
 *   cb[t] = min(c[t], c[t+M], c[t+2M])                   (minimum over the three lifts)
 *   G(c)_j = s_j + G(c)_{4j+2} / 4, solved exactly by one walk backwards round the single cycle of
 *   the chain map (four arcs, one thread each, each started from a 60-term forward sum).
 * Iteration: c <- sqrt(c G(c)), normalised; min_j G(c)_j / c_j is a lower bound for rho_k at every
 * step and the iteration converges to an eigenvector.
 *
 * With CERT=1 (stored; at level 19 about 7 GB in the single-precision build) an exact certificate follows: integers C > 0, H >= 0
 * with 4 H_j <= S4_j(C) + H_{4j+2} and 2^20 H_j >= p C_j for every j, both lines checked in a separate
 * pass over all j in 64-bit integers.  Then rho_k >= p / 2^20.
 *
 * With CERT=2 the same certificate is produced without storing C or H (level 19 fits in 16 GB):
 *   C_j = floor(c_j / cmax * 2^38) + 1 is read off the stored vector c each time it is needed (so the minimum
 *   over lifts of C is the same function of the stored minimum cb), and H is defined along the single cycle
 *   by H_j = floor((S4_j(C) + H_{4j+2}) / 4), walking backwards, so 4 H_j <= S4_j(C) + H_{4j+2} holds by
 *   construction at every point inside an arc.  Checked explicitly: that 4^-1 has order exactly N, that
 *   every step of the walk inverts m -> 4m, that the arcs abut (4 m0 of each arc is the last residue of the
 *   arc before) and their lengths add to N (together: every residue exactly once), the inequality at the
 *   four points where the arcs join, and p = min_j floor(2^20 H_j / C_j), which gives 2^20 H_j >= p C_j.
 *   This mode has no separate pass over a finished certificate; CERT=1 has one.  As a test of the
 *   implementation the two modes are run on the same vector and must print the same p.
 *
 * Build:  cc -O2 -o syracuse_rho syracuse_rho.c -lpthread            (double)
 *         cc -O2 -DREAL=float -o syracuse_rho32 syracuse_rho.c -lpthread   (single, for level 19: syracuse_rho32 19 400 1)
 * Usage:  syracuse_rho k [maxit] [cert]        cert = 0 none, 1 stored, 2 streamed
 */
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef REAL
#define REAL double
#endif
typedef REAL real;

#define NT 4
static int K;
static uint64_t MOD, N, M;
static real *c, *h, *cb;
static int64_t *C, *H, *Cb;
static int back_t[4];                              /* m -> (m + back_t[m & 3] * MOD) / 4 */

static inline uint64_t back(uint64_t m) { return (m + (uint64_t)back_t[m & 3] * MOD) >> 2; }
static inline uint64_t fwd(uint64_t m) { return (4 * m) % MOD; }

static inline real side(uint64_t j) {
    uint64_t t = j / 3; unsigned r = (unsigned)(j - 3 * t);
    if (r == 0) return (real)0.75 * cb[(4 * t) % M];
    if (r == 2) return (real)1.5 * cb[(2 * t + 1) % M];
    return 0;
}
static inline int64_t side4(uint64_t j) {          /* 4 times the side term, in integers */
    uint64_t t = j / 3; unsigned r = (unsigned)(j - 3 * t);
    if (r == 0) return 3 * Cb[(4 * t) % M];
    if (r == 2) return 6 * Cb[(2 * t + 1) % M];
    return 0;
}

typedef struct { uint64_t m0, len; int integer; } arc_t;

static void *arc_run(void *arg) {
    arc_t *a = (arc_t *)arg;
    uint64_t m = a->m0;
    if (!a->integer) {
        uint64_t f[61]; f[0] = m;
        for (int i = 1; i <= 60; i++) f[i] = fwd(f[i - 1]);
        double v = 0;
        for (int i = 60; i >= 0; i--) v = (double)side((f[i] - 2) / 3) + 0.25 * v;
        real prev = (real)v;
        h[(m - 2) / 3] = prev;
        for (uint64_t n = 1; n < a->len; n++) {
            m = back(m);
            uint64_t j = (m - 2) / 3;
            prev = side(j) + (real)0.25 * prev;
            h[j] = prev;
        }
    } else {
        uint64_t f[61]; f[0] = m;
        for (int i = 1; i <= 60; i++) f[i] = fwd(f[i - 1]);
        int64_t v = 0;
        for (int i = 60; i >= 0; i--) v = (side4((f[i] - 2) / 3) + v) / 4;      /* floor: all terms >= 0 */
        int64_t prev = v;
        H[(m - 2) / 3] = prev;
        for (uint64_t n = 1; n < a->len; n++) {
            m = back(m);
            uint64_t j = (m - 2) / 3;
            prev = (side4(j) + prev) / 4;
            H[j] = prev;
        }
    }
    return NULL;
}

/* ---- streamed certificate (CERT=2) ---- */
static double CMAX;
static inline int64_t Cint(real x) { return (int64_t)floor((double)x / CMAX * 274877906944.0) + 1; }   /* 2^38 */
static inline int64_t side4s(uint64_t j) {
    uint64_t t = j / 3; unsigned r = (unsigned)(j - 3 * t);
    if (r == 0) return 3 * Cint(cb[(4 * t) % M]);
    if (r == 2) return 6 * Cint(cb[(2 * t + 1) % M]);
    return 0;
}
typedef struct { uint64_t m0, len, mend, bad; int64_t hstart, hend, hmax, p; } sarc_t;

static void *sarc_run(void *arg) {
    sarc_t *a = (sarc_t *)arg;
    uint64_t m = a->m0;
    uint64_t f[61]; f[0] = m;
    for (int i = 1; i <= 60; i++) f[i] = fwd(f[i - 1]);
    int64_t v = 0;
    for (int i = 60; i >= 0; i--) v = (side4s((f[i] - 2) / 3) + v) / 4;         /* floor: all terms >= 0 */
    int64_t prev = v;
    a->hstart = v; a->p = INT64_MAX; a->hmax = 0; a->bad = 0;
    for (uint64_t n = 0; n < a->len; n++) {
        if (n) {
            uint64_t mm = back(m);
            if (fwd(mm) != m || mm % 3 != 2) a->bad++;
            m = mm;
            prev = (side4s((m - 2) / 3) + prev) / 4;                             /* H at m from H at 4m */
        }
        int64_t cj = Cint(c[(m - 2) / 3]);
        if (prev < 0 || cj <= 0 || cj > ((int64_t)1 << 39)) a->bad++;
        if (prev > a->hmax) a->hmax = prev;
        int64_t r = (int64_t)(((unsigned __int128)prev << 20) / (unsigned __int128)cj);
        if (r < a->p) a->p = r;
    }
    a->hend = prev; a->mend = m;
    return NULL;
}

static uint64_t powmod(uint64_t b, uint64_t e) {
    unsigned __int128 r = 1, x = b % MOD;
    while (e) { if (e & 1) r = r * x % MOD; x = x * x % MOD; e >>= 1; }
    return (uint64_t)r;
}

static void solve(int integer) {
    /* q = 4^(-1) mod 3^k; the arc number a starts at m = 2 q^(a N / NT) and walks backwards */
    uint64_t q = back(1);
    pthread_t th[NT]; arc_t arcs[NT];
    for (int a = 0; a < NT; a++) {
        uint64_t start = (uint64_t)a * (N / NT), end = (a == NT - 1) ? N : (uint64_t)(a + 1) * (N / NT);
        arcs[a].m0 = (uint64_t)((unsigned __int128)2 * powmod(q, start) % MOD);
        arcs[a].len = end - start; arcs[a].integer = integer;
        if (pthread_create(&th[a], NULL, arc_run, &arcs[a])) { fprintf(stderr, "thread not started\n"); exit(1); }
    }
    for (int a = 0; a < NT; a++) pthread_join(th[a], NULL);
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: syracuse_rho k [maxit] [cert]\n"); return 2; }
    K = atoi(argv[1]);
    int maxit = argc > 2 ? atoi(argv[2]) : 300, cert = argc > 3 ? atoi(argv[3]) : 0;
    MOD = 1; for (int i = 0; i < K; i++) MOD *= 3;
    N = MOD / 3; M = N / 3;
    for (int r = 0; r < 4; r++) for (int t = 0; t < 4; t++) if (((uint64_t)r + (uint64_t)t * (MOD & 3)) % 4 == 0) back_t[r] = t;
    c = malloc(N * sizeof(real)); h = malloc(N * sizeof(real)); cb = malloc(M * sizeof(real));
    if (!c || !h || !cb) { fprintf(stderr, "out of memory\n"); return 1; }
    for (uint64_t j = 0; j < N; j++) c[j] = 1;
    double tol = sizeof(real) == 8 ? 1e-9 : 2e-6, rmin = 0, rmax = 0, kappa = 0;
    for (int it = 1; it <= maxit; it++) {
        for (uint64_t t = 0; t < M; t++) { real x = c[t], y = c[t + M], z = c[t + 2 * M]; real mn = x < y ? x : y; cb[t] = mn < z ? mn : z; }
        solve(0);
        rmin = 1e300; rmax = 0; double cmax = 0, cmin = 1e300;
        for (uint64_t j = 0; j < N; j++) {
            double r = (double)h[j] / (double)c[j];
            if (r < rmin) rmin = r;
            if (r > rmax) rmax = r;
            if (c[j] < cmin) cmin = c[j];
            if (c[j] > cmax) cmax = c[j];
        }
        kappa = cmin / cmax;
        if (it % 20 == 0 || rmax - rmin < tol || it == maxit) {
            printf("k=%d it=%d min %.9f max %.9f beta<= %.6f kappa %.3e\n", K, it, rmin, rmax, 1 + log(1 / rmin) / log(3.0), kappa);
            fflush(stdout);
        }
        if (rmax - rmin < tol || it == maxit) break;
        double nmax = 0;
        for (uint64_t j = 0; j < N; j++) { double v = sqrt((double)c[j] * (double)h[j]); c[j] = (real)v; if (v > nmax) nmax = v; }
        real inv = (real)(1.0 / nmax);
        for (uint64_t j = 0; j < N; j++) c[j] *= inv;
    }
    printf("RESULT k=%d rho_float=%.9f spread=%.2e beta_float=%.6f kappa=%.3e\n", K, rmin, rmax - rmin, 1 + log(1 / rmin) / log(3.0), kappa);
    if (cert) {                                    /* the vector must be finite and positive before it is rounded */
        uint64_t badc = 0;
        for (uint64_t j = 0; j < N; j++) if (!(c[j] > 0 && isfinite((double)c[j]))) badc++;
        if (badc) { fprintf(stderr, "vector not finite and positive at %llu residues\n", (unsigned long long)badc); return 1; }
    }
    if (cert == 2) {
        free(h); h = NULL;
        for (uint64_t t = 0; t < M; t++) { real x = c[t], y = c[t + M], z = c[t + 2 * M]; real mn = x < y ? x : y; cb[t] = mn < z ? mn : z; }
        CMAX = 0; for (uint64_t j = 0; j < N; j++) if (c[j] > CMAX) CMAX = c[j];
        uint64_t q = back(1), bad = 0;
        if (fwd(q) != 1 || powmod(q, N) != 1 || powmod(q, N / 3) == 1) bad++;       /* one cycle of length N */
        pthread_t th[NT]; sarc_t arcs[NT]; uint64_t total = 0;
        for (int a = 0; a < NT; a++) {
            uint64_t start = (uint64_t)a * (N / NT), end = (a == NT - 1) ? N : (uint64_t)(a + 1) * (N / NT);
            arcs[a].m0 = (uint64_t)((unsigned __int128)2 * powmod(q, start) % MOD);
            arcs[a].len = end - start; total += end - start;
            if (pthread_create(&th[a], NULL, sarc_run, &arcs[a])) { fprintf(stderr, "thread not started\n"); exit(1); }
        }
        for (int a = 0; a < NT; a++) pthread_join(th[a], NULL);
        if (total != N) bad++;
        int64_t p = INT64_MAX, hmax = 0;
        for (int a = 0; a < NT; a++) {
            sarc_t *pv = &arcs[(a + NT - 1) % NT];                                   /* the arc that ends at 4 m0 */
            bad += arcs[a].bad;
            if (fwd(arcs[a].m0) != pv->mend) bad++;
            if (4 * arcs[a].hstart > side4s((arcs[a].m0 - 2) / 3) + pv->hend) bad++;
            if (arcs[a].p < p) p = arcs[a].p;
            if (arcs[a].hmax > hmax) hmax = arcs[a].hmax;
        }
        if (hmax >= ((int64_t)1 << 42) || p <= 0) bad++;
        printf("CERT2 k=%d residues=%llu violations=%llu p=%lld rho>=%.9f beta<=%.6f\n", K, (unsigned long long)N,
               (unsigned long long)bad, (long long)p, (double)p / 1048576.0, 1 + log(1048576.0 / (double)p) / log(3.0));
        return bad != 0;
    }
    if (cert) {
        free(h); h = NULL;
        C = malloc(N * sizeof(int64_t)); Cb = malloc(M * sizeof(int64_t));
        if (!C || !Cb) { fprintf(stderr, "out of memory (certificate)\n"); return 1; }
        double cmax = 0; for (uint64_t j = 0; j < N; j++) if (c[j] > cmax) cmax = c[j];
        for (uint64_t j = 0; j < N; j++) C[j] = (int64_t)floor((double)c[j] / cmax * 274877906944.0) + 1;     /* 2^38 */
        free(c); free(cb); c = NULL; cb = NULL;
        H = malloc(N * sizeof(int64_t));
        if (!H) { fprintf(stderr, "out of memory (certificate)\n"); return 1; }
        for (uint64_t t = 0; t < M; t++) { int64_t x = C[t], y = C[t + M], z = C[t + 2 * M]; int64_t mn = x < y ? x : y; Cb[t] = mn < z ? mn : z; }
        solve(1);
        /* the two lines of the certificate, checked for every j */
        uint64_t bad = 0; int64_t p = INT64_MAX, hmax = 0;
        for (uint64_t j = 0; j < N; j++) {
            int64_t hj = H[j];
            if (hj < 0 || C[j] <= 0 || C[j] > ((int64_t)1 << 39)) bad++;
            if (4 * hj > side4(j) + H[(4 * j + 2) % N]) bad++;
            if (hj > hmax) hmax = hj;
            int64_t r = (hj << 20) / C[j];
            if (r < p) p = r;
        }
        if (hmax >= ((int64_t)1 << 42)) bad++;
        for (uint64_t j = 0; j < N; j++) if ((H[j] << 20) < p * C[j]) bad++;
        printf("CERT k=%d residues=%llu violations=%llu p=%lld rho>=%.9f beta<=%.6f\n", K, (unsigned long long)N,
               (unsigned long long)bad, (long long)p, (double)p / 1048576.0, 1 + log(1048576.0 / (double)p) / log(3.0));
        return bad != 0;
    }
    return 0;
}
