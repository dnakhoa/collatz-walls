/*
 * kl_scale.c -- Krasikov-Lagarias linear program L_k^{NT}(lambda) at large k.
 *
 * System (Krasikov & Lagarias, Acta Arith. 109 (2003), eqs. (2.8)-(2.12)):
 * for every residue m mod 3^k with m = 2 (mod 3),
 *
 *   m = 2 (mod 9):  c[m] <= c[4m] L^-2 + cbar[(4m-2)/3] L^(alpha-2)
 *   m = 5 (mod 9):  c[m] <= c[4m] L^-2
 *   m = 8 (mod 9):  c[m] <= c[4m] L^-2 + cbar[(2m-1)/3] L^(alpha-1)
 *
 * with alpha = log2(3) and cbar[u] = min over the three lifts of u mod 3^(k-1)
 * to residues mod 3^k.  Their Theorem 2.2: a positive feasible c at L = lambda
 * gives pi_a(x) >= x^gamma for gamma = log2(lambda), all large x, a != 0 mod 3.
 *
 * Indexing: m = 3i + 2, i in [0, N), N = 3^(k-1), M = N / 3.
 *   4m           -> index (4i + 2) mod N
 *   i = 3t       -> lifts of (4m-2)/3 are indices (4t mod M) + j M
 *   i = 3t + 2   -> lifts of (2m-1)/3 are indices ((2t+1) mod M) + j M
 *
 * Method: the right-hand side F_L(c) is monotone, concave and homogeneous, so
 * the largest feasible L is where its nonlinear Perron eigenvalue equals 1.
 * We run damped value iteration c <- F_L(c), steering L so the growth rate is 1.
 * Whatever the iteration does, the final answer is certified independently:
 * one extra pass checks F_L(c)[m] >= (1 + MARGIN) c[m] for every m at the
 * reported L, with MARGIN = 1e-9 >> double rounding error (~1e-15).
 *
 * Build:  cc -O3 -o kl_scale kl_scale.c -lm
 * Usage:  ./kl_scale k [tol=1e-11] [max_sweeps=200000] [dump_path|-] [inplace=0]
 *         inplace=1 drops the second buffer (needed for k >= 19 on 16 GB).
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define MARGIN 1e-9

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

typedef struct {
    double lo, hi, sum_f, sum_c;
} Stats;

/* cb[s] = min(c[s], c[s+M], c[s+2M]) */
static void fill_cbar(const double *c, double *cb, uint64_t M) {
    const double *c1 = c + M, *c2 = c + 2 * M;
    for (uint64_t s = 0; s < M; s++) {
        double v = c[s];
        if (c1[s] < v) v = c1[s];
        if (c2[s] < v) v = c2[s];
        cb[s] = v;
    }
}

/*
 * One pass of F_L over the vector c.  Returns min/max of F_L(c)[i] / c[i] and
 * the two sums used for the growth-rate estimate.
 *
 * If out != NULL the damped update
 *     out[i] = scale * ((1 - damp) c[i] + damp F_L(c)[i] / r)
 * is written as the pass goes.  out may be a second buffer (Jacobi sweep) or c
 * itself (in-place Gauss-Seidel sweep, which halves memory; later rows then
 * read partly updated entries).  Either way this only steers the iteration:
 * the reported certificate comes from a final pass with out == NULL.
 */
static Stats apply_F(double *c, const double *cb, double *out, uint64_t N,
                     double lam, double scale, double r, double damp) {
    const double alpha = log2(3.0);
    const double w1 = pow(lam, -2.0);
    const double w2 = pow(lam, alpha - 2.0);
    const double w3 = pow(lam, alpha - 1.0);
    const uint64_t M = N / 3;
    const double keep = scale * (1.0 - damp), mix = scale * damp / r;
    Stats st = {INFINITY, 0.0, 0.0, 0.0};

    /* running indices, all kept reduced without division */
    uint64_t a0 = 2 % N, a1 = 6 % N, a2 = 10 % N; /* (12t + {2,6,10}) mod N */
    uint64_t b0 = 0;                              /* 4t mod M              */
    uint64_t b2 = 1 % M;                          /* (2t + 1) mod M        */
    const uint64_t s12 = 12 % N, s4 = 4 % M, s2 = 2 % M;

    for (uint64_t t = 0; t < M; t++) {
        const uint64_t i = 3 * t;
        const double c0 = c[i], c1 = c[i + 1], c2 = c[i + 2];
        const double f0 = w1 * c[a0] + w2 * cb[b0];
        const double f1 = w1 * c[a1];
        const double f2 = w1 * c[a2] + w3 * cb[b2];
        const double r0 = f0 / c0, r1 = f1 / c1, r2 = f2 / c2;

        if (r0 < st.lo) st.lo = r0;
        if (r1 < st.lo) st.lo = r1;
        if (r2 < st.lo) st.lo = r2;
        if (r0 > st.hi) st.hi = r0;
        if (r1 > st.hi) st.hi = r1;
        if (r2 > st.hi) st.hi = r2;
        st.sum_f += f0 + f1 + f2;
        st.sum_c += c0 + c1 + c2;
        if (out) {
            out[i] = keep * c0 + mix * f0;
            out[i + 1] = keep * c1 + mix * f1;
            out[i + 2] = keep * c2 + mix * f2;
        }

        a0 += s12; if (a0 >= N) a0 -= N;
        a1 += s12; if (a1 >= N) a1 -= N;
        a2 += s12; if (a2 >= N) a2 -= N;
        b0 += s4;  if (b0 >= M) b0 -= M;
        b2 += s2;  if (b2 >= M) b2 -= M;
    }
    return st;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "usage: %s k [tol] [max_sweeps] [dump_path|-] [inplace]\n", argv[0]);
        return 2;
    }
    const int k = atoi(argv[1]);
    const double tol = argc > 2 ? atof(argv[2]) : 1e-11;
    const long max_sweeps = argc > 3 ? atol(argv[3]) : 200000;
    const char *dump = argc > 4 && argv[4][0] != '-' ? argv[4] : NULL;
    const int inplace = argc > 5 ? atoi(argv[5]) : 0;
    if (k < 2 || k > 20) {
        fprintf(stderr, "k must be in [2, 20]\n");
        return 2;
    }

    uint64_t N = 1;
    for (int j = 1; j < k; j++) N *= 3;
    const uint64_t M = N / 3;

    double *c = malloc(N * sizeof *c);
    double *buf = inplace ? NULL : malloc(N * sizeof *buf);
    double *cb = malloc(M * sizeof *cb);
    if (!c || (!inplace && !buf) || !cb) {
        fprintf(stderr, "out of memory for k=%d\n", k);
        return 1;
    }
    for (uint64_t i = 0; i < N; i++) c[i] = 1.0;

    const double t0 = now_s();
    const double damp = 0.5; /* averaging kills period-2 modes */
    const double eta = 0.8;  /* ~ -1 / (d ln r / d ln lambda)   */
    double lam = 1.7;
    double scale = 1.0, r = 1.0; /* normalisation lags one sweep */
    long sweeps = 0;
    Stats st = {0, 0, 0, 0};

    /* ---- phase 1: find the critical lambda (eigenvalue r = 1) ---- */
    for (sweeps = 1; sweeps <= max_sweeps; sweeps++) {
        fill_cbar(c, cb, M);
        double *out = inplace ? c : buf;
        st = apply_F(c, cb, out, N, lam, scale, r, damp);
        if (!inplace) { buf = c; c = out; }
        r = st.sum_f / st.sum_c;
        scale = (double)N / st.sum_c;
        if (st.hi / st.lo - 1.0 < tol) break;
        lam *= pow(r, eta);
    }

    /*
     * ---- phase 2: certificate ----
     * At the critical lambda the eigenvector has every ratio equal to 1, and
     * moving lambda with c held fixed pushes the advanced (m = 8 mod 9) rows
     * and the retarded rows in opposite directions, so no margin can be bought
     * that way.  Instead freeze lambda slightly below critical, where the
     * eigenvalue is r > 1, and keep iterating c at that fixed lambda until
     * every row satisfies F(c)[m] >= (1 + MARGIN) c[m].
     */
    const double lam_cert = lam * (1.0 - 1e-8);
    Stats cert = {0, 0, 0, 0};
    long cert_sweeps = 0;
    for (cert_sweeps = 1; cert_sweeps <= max_sweeps; cert_sweeps++) {
        fill_cbar(c, cb, M);
        cert = apply_F(c, cb, NULL, N, lam_cert, 1.0, 1.0, 0.0);
        if (cert.lo >= 1.0 + MARGIN) break;
        r = cert.sum_f / cert.sum_c;
        scale = (double)N / cert.sum_c;
        double *out = inplace ? c : buf;
        apply_F(c, cb, out, N, lam_cert, scale, r, damp);
        if (!inplace) { buf = c; c = out; }
    }
    /* the reported numbers come from a read-only pass over the final vector */
    fill_cbar(c, cb, M);
    cert = apply_F(c, cb, NULL, N, lam_cert, 1.0, 1.0, 0.0);

    double cmin = INFINITY, cmax = 0.0, csum = 0.0, cbsum = 0.0;
    for (uint64_t i = 0; i < N; i++) {
        if (c[i] < cmin) cmin = c[i];
        if (c[i] > cmax) cmax = c[i];
        csum += c[i];
    }
    for (uint64_t s = 0; s < M; s++) cbsum += cb[s];

    printf("k=%d N=%llu inplace=%d sweeps=%ld cert_sweeps=%ld spread=%.3e lam_iter=%.12f gamma_iter=%.12f\n",
           k, (unsigned long long)N, inplace, sweeps, cert_sweeps,
           st.hi / st.lo - 1.0, lam,
           log2(lam));
    printf("CERT k=%d lam=%.12f gamma=%.12f min_ratio=%.15f ok=%d "
           "Cmax=%.7f cbar_k=%.7f cbar_km1=%.7f time=%.2fs\n",
           k, lam_cert, log2(lam_cert), cert.lo, cert.lo >= 1.0 + MARGIN,
           cmax / cmin, csum / (double)N / cmin, cbsum / (double)M / cmin,
           now_s() - t0);

    if (dump) {
        FILE *fp = fopen(dump, "wb");
        if (!fp) {
            perror("dump");
            return 1;
        }
        fwrite(&lam_cert, sizeof lam_cert, 1, fp);
        fwrite(c, sizeof *c, N, fp);
        fclose(fp);
    }
    free(c);
    free(buf);
    free(cb);
    return cert.lo >= 1.0 + MARGIN ? 0 : 1;
}
