/*
 * ballot_equidist.c -- archimedean equidistribution of the ballot sets S_K.
 *
 * T(x) = x/2 (x even), (3x+1)/2 (x odd).  S_K = { r in [0,2^K) : the length-K
 * parity vector of r is ballot, i.e. 3^{a_t} > 2^t for 1 <= t <= K }.
 *
 * One depth-first search over the tree of ballot prefixes: a node at depth d is
 * (r, x, a) with r in S_d, a = number of odd steps in the first d, x = T^d(r).
 * Its two lifts to Z/2^{d+1} are (r, x) and (r + 2^d, x + 3^a); a lift with
 * next parity p = x mod 2 becomes (r', T(x), a + p) and survives iff
 * 3^{a+p} > 2^{d+1}.  x < 3^a <= 3^44 < 2^70, so unsigned 128-bit is exact.
 *
 * For every depth K in [KMIN, KMAX] it collects
 *   - |S_K| and counts by a,
 *   - histograms of bin = floor(r 2^J / 2^K), J = 14, for S_K and for the
 *     lowest margin class L_K = { r in S_K : 3^a < 2^{K+1} },
 *   - Fourier coefficients mu_K(l) = sum_{r in S_K} e(l r / 2^K), e(t) = exp(2 pi i t):
 *       (FD) accumulated directly for l in {1,2,3,5,7,11,101,255} (also over L_K),
 *       (FM) for all l = 1..256 from per-bin moments: with r/2^K = (b + 1/2 + v)/2^J,
 *            v in [-1/2,1/2), e(l r/2^K) = e(l (b+1/2)/2^J) sum_k (2 pi i l v/2^J)^k / k!,
 *            and sum_{r in bin b} v^k is stored for k = 1..NMOM.  |2 pi l v/2^J| <= pi/64,
 *            so the truncation after k = NMOM = 8 is below (pi/64)^9/9! * 1.06 < 5e-18
 *            per element; what remains is double rounding, measured against FD.
 *   - the death correlation D_K(l) = sum_{r in L_K} (-1)^x e(-l r / 2^{K+1}), l in {1,3,5,7}.
 * Sums are printed unnormalised; ballot_equidist_lab.py normalises.
 *
 * Phases e(l r/2^K) are computed from the exact 64-bit fixed-point fraction
 * l r 2^{64-K} mod 2^64 with two 4096-entry tables (top 24 bits) and a
 * second-order Taylor step for the remaining 40 bits (error < 1e-19).
 *
 * Build: cc -O3 -Wall -DKMAX=40 -o ballot_equidist topology-lab/ballot_equidist.c -lpthread
 * Run:   ./ballot_equidist > topology-lab/ballot_equidist_data.txt
 */
#include <inttypes.h>
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef KMAX
#define KMAX 36
#endif
#ifndef KMIN
#define KMIN 12
#endif
#ifndef NT
#define NT 4
#endif
#define J 14
#define NB (1 << J)
#define NMOM 8
#define NFD 8
#define NDL 4
#define LMAX 256
#define NDEP (KMAX - KMIN + 1)
#define SPLIT (KMAX < 24 ? KMAX : 24)

#if KMAX > 44
#error "KMAX > 44 overflows the 128-bit state"
#endif

typedef unsigned __int128 u128;

static const uint64_t FDL_[NFD] = {1, 2, 3, 5, 7, 11, 101, 255};
static const uint64_t DL_[NDL] = {1, 3, 5, 7};

typedef struct {
    uint64_t n, nlow;
    uint64_t bya[KMAX + 2];
    uint64_t h[NB], hl[NB];
    double mom[NB][NMOM];
    double fd[NFD][2], fdl[NFD][2];
    double dk[NDL][2];
} Acc;

static Acc *acc[NT + 1]; /* acc[t][K-KMIN]; slot NT for the main thread */
static u128 pow3[KMAX + 2];
static int amin[KMAX + 2]; /* least a with 3^a > 2^t */
static double T1[4096][2], T2[4096][2];

static inline void cis64(uint64_t ph, double *c, double *s) {
    /* e(ph / 2^64) */
    const double *A = T1[ph >> 52], *B = T2[(ph >> 40) & 4095];
    double eps = (double)(ph & ((1ULL << 40) - 1)) * (6.283185307179586476925286766559 / 18446744073709551616.0);
    double ec = 1.0 - 0.5 * eps * eps, es = eps;
    double ac = A[0] * B[0] - A[1] * B[1], as = A[0] * B[1] + A[1] * B[0];
    *c = ac * ec - as * es;
    *s = ac * es + as * ec;
}

static void record(Acc *A, uint64_t r, u128 x, int a, int d) {
    int low = a < amin[d + 1]; /* 3^a < 2^{d+1}: the even lift dies */
    uint64_t b, lo = 0;
    double v = 0;
    if (d >= J) {
        b = r >> (d - J);
        lo = r & ((1ULL << (d - J)) - 1);
        v = (double)lo / (double)(1ULL << (d - J)) - 0.5; /* in [-1/2,1/2), exact */
    } else {
        b = r << (J - d);
        v = -0.5; /* r/2^d = b/2^J exactly = (b + 1/2 - 1/2)/2^J */
    }
    A->n++;
    A->bya[a]++;
    A->h[b]++;
    double *m = A->mom[b], p = v;
    for (int k = 0; k < NMOM; k++) { m[k] += p; p *= v; }
    uint64_t frac = r << (64 - d); /* r / 2^d, d >= KMIN > 0 */
    double c, s;
    for (int i = 0; i < NFD; i++) {
        cis64(FDL_[i] * frac, &c, &s);
        A->fd[i][0] += c; A->fd[i][1] += s;
        if (low) { A->fdl[i][0] += c; A->fdl[i][1] += s; }
    }
    if (low) {
        A->nlow++;
        A->hl[b]++;
        uint64_t f2 = r << (63 - d); /* r / 2^{d+1} */
        double sg = (x & 1) ? -1.0 : 1.0;
        for (int i = 0; i < NDL; i++) {
            cis64((uint64_t)0 - DL_[i] * f2, &c, &s);
            A->dk[i][0] += sg * c; A->dk[i][1] += sg * s;
        }
    }
}

static void dfs(Acc *Ab, uint64_t r, u128 x, int a, int d) {
    if (d >= KMIN) record(&Ab[d - KMIN], r, x, a, d);
    if (d == KMAX) return;
    u128 xs[2] = {x, x + pow3[a]};
    uint64_t rs[2] = {r, r + (1ULL << d)};
    for (int j = 0; j < 2; j++) {
        int p = (int)(xs[j] & 1);
        if (a + p < amin[d + 1]) continue;
        u128 nx = p ? (3 * xs[j] + 1) >> 1 : xs[j] >> 1;
        dfs(Ab, rs[j], nx, a + p, d + 1);
    }
}

/* frontier at depth SPLIT */
typedef struct { uint64_t r; u128 x; int a; } Node;
static Node *front;
static size_t nfront, capfront;
static volatile size_t next_idx;
static pthread_mutex_t mtx = PTHREAD_MUTEX_INITIALIZER;

static void collect(uint64_t r, u128 x, int a, int d) {
    if (d == SPLIT) {
        if (nfront == capfront) {
            capfront = capfront ? 2 * capfront : 1024;
            front = realloc(front, capfront * sizeof(Node));
            if (!front) { fprintf(stderr, "oom\n"); exit(2); }
        }
        front[nfront++] = (Node){r, x, a};
        return;
    }
    if (d >= KMIN) record(&acc[NT][d - KMIN], r, x, a, d);
    u128 xs[2] = {x, x + pow3[a]};
    uint64_t rs[2] = {r, r + (1ULL << d)};
    for (int j = 0; j < 2; j++) {
        int p = (int)(xs[j] & 1);
        if (a + p < amin[d + 1]) continue;
        u128 nx = p ? (3 * xs[j] + 1) >> 1 : xs[j] >> 1;
        collect(rs[j], nx, a + p, d + 1);
    }
}

static void *worker(void *arg) {
    int t = (int)(intptr_t)arg;
    for (;;) {
        size_t i;
        pthread_mutex_lock(&mtx);
        i = next_idx;
        next_idx += 16;
        pthread_mutex_unlock(&mtx);
        if (i >= nfront) break;
        size_t e = i + 16 < nfront ? i + 16 : nfront;
        for (; i < e; i++) dfs(acc[t], front[i].r, front[i].x, front[i].a, SPLIT);
    }
    return NULL;
}

int main(void) {
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    pow3[0] = 1;
    for (int i = 1; i < KMAX + 2; i++) pow3[i] = pow3[i - 1] * 3;
    for (int t = 0; t < KMAX + 2; t++) {
        int a = 0;
        while (pow3[a] <= ((u128)1 << t)) a++;
        amin[t] = a;
    }
    for (int k = 0; k < 4096; k++) {
        long double th1 = 6.28318530717958647692528676655900577L * (long double)k / 4096.0L;
        long double th2 = 6.28318530717958647692528676655900577L * (long double)k / 16777216.0L;
        T1[k][0] = (double)cosl(th1); T1[k][1] = (double)sinl(th1);
        T2[k][0] = (double)cosl(th2); T2[k][1] = (double)sinl(th2);
    }
    for (int t = 0; t <= NT; t++) {
        acc[t] = calloc(NDEP, sizeof(Acc));
        if (!acc[t]) { fprintf(stderr, "oom\n"); return 2; }
    }
    collect(0, 0, 0, 0);
    fprintf(stderr, "frontier at depth %d: %zu nodes\n", SPLIT, nfront);
    pthread_t th[NT];
    for (int t = 0; t < NT; t++) pthread_create(&th[t], NULL, worker, (void *)(intptr_t)t);
    for (int t = 0; t < NT; t++) pthread_join(th[t], NULL);
    for (int t = 0; t < NT; t++) {
        for (int k = 0; k < NDEP; k++) {
            Acc *D = &acc[NT][k], *S = &acc[t][k];
            D->n += S->n; D->nlow += S->nlow;
            for (int a = 0; a < KMAX + 2; a++) D->bya[a] += S->bya[a];
            for (int b = 0; b < NB; b++) {
                D->h[b] += S->h[b]; D->hl[b] += S->hl[b];
                for (int q = 0; q < NMOM; q++) D->mom[b][q] += S->mom[b][q];
            }
            for (int i = 0; i < NFD; i++)
                for (int z = 0; z < 2; z++) { D->fd[i][z] += S->fd[i][z]; D->fdl[i][z] += S->fdl[i][z]; }
            for (int i = 0; i < NDL; i++)
                for (int z = 0; z < 2; z++) D->dk[i][z] += S->dk[i][z];
        }
    }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double secs = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);

    printf("# ballot_equidist KMIN=%d KMAX=%d J=%d NT=%d NMOM=%d wall_seconds=%.1f\n", KMIN, KMAX, J, NT, NMOM, secs);
    printf("# lines: K N NLOW | BYA a:count | H/HL 2^J bin counts | FD/FDL l re im (direct, unnormalised)\n");
    printf("#        FM l re im for l=1..%d (from moments) | DK l re im | CHK max|FD-FM|/N\n", LMAX);
    for (int k = 0; k < NDEP; k++) {
        int K = k + KMIN;
        Acc *A = &acc[NT][k];
        printf("K %d N %" PRIu64 " NLOW %" PRIu64 "\n", K, A->n, A->nlow);
        printf("BYA %d", K);
        for (int a = 0; a < KMAX + 2; a++) if (A->bya[a]) printf(" %d:%" PRIu64, a, A->bya[a]);
        printf("\nH %d", K);
        for (int b = 0; b < NB; b++) printf(" %" PRIu64, A->h[b]);
        printf("\nHL %d", K);
        for (int b = 0; b < NB; b++) printf(" %" PRIu64, A->hl[b]);
        printf("\nFD %d", K);
        for (int i = 0; i < NFD; i++) printf(" %" PRIu64 " %.17g %.17g", FDL_[i], A->fd[i][0], A->fd[i][1]);
        printf("\nFDL %d", K);
        for (int i = 0; i < NFD; i++) printf(" %" PRIu64 " %.17g %.17g", FDL_[i], A->fdl[i][0], A->fdl[i][1]);
        printf("\nDK %d", K);
        for (int i = 0; i < NDL; i++) printf(" %" PRIu64 " %.17g %.17g", DL_[i], A->dk[i][0], A->dk[i][1]);
        /* Fourier from moments */
        static double fm[LMAX + 1][2];
        for (int l = 1; l <= LMAX; l++) {
            long double re = 0, im = 0;
            long double w = 6.28318530717958647692528676655900577L * l / NB; /* 2 pi l / 2^J */
            for (int b = 0; b < NB; b++) {
                if (!A->h[b]) continue;
                /* S = sum_k (i w)^k/k! M_k, M_0 = count */
                long double sr = (long double)A->h[b], si = 0, cr = 1, ci = 0;
                for (int q = 1; q <= NMOM; q++) {
                    long double nr = -ci * w / q, ni = cr * w / q; /* (cr+i ci) * i w / q */
                    cr = nr; ci = ni;
                    sr += cr * A->mom[b][q - 1]; si += ci * A->mom[b][q - 1];
                }
                long double th = w * ((long double)b + 0.5L);
                long double ec = cosl(th), es = sinl(th);
                re += ec * sr - es * si; im += ec * si + es * sr;
            }
            fm[l][0] = (double)re; fm[l][1] = (double)im;
        }
        printf("\nFM %d", K);
        for (int l = 1; l <= LMAX; l++) printf(" %d %.17g %.17g", l, fm[l][0], fm[l][1]);
        double chk = 0;
        for (int i = 0; i < NFD; i++) {
            double dr = fm[FDL_[i]][0] - A->fd[i][0], di = fm[FDL_[i]][1] - A->fd[i][1];
            double e = sqrt(dr * dr + di * di) / (double)A->n;
            if (e > chk) chk = e;
        }
        printf("\nCHK %d %.3e\n", K, chk);
        fprintf(stderr, "K=%d N=%" PRIu64 " NLOW=%" PRIu64 " max|FD-FM|/N=%.3e\n", K, A->n, A->nlow, chk);
    }
    fprintf(stderr, "wall %.1f s\n", secs);
    return 0;
}
