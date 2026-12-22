/*
 * kl_scale32.c -- single-precision, in-place, multi-threaded variant of
 * kl_scale.c for the Krasikov-Lagarias program L_k^{NT}(lambda) at level 20,
 * where the double-precision solver no longer fits in 16 GB.
 *
 * Memory is exactly 4 * 3^(k-1) bytes (4.65 GB at k = 20): one float per
 * residue, no second buffer and no cbar array (the minimum over the three
 * lifts is taken on the fly).
 *
 * This program only SEARCHES for a feasible vector.  Nothing it prints is a
 * certificate: single-precision rounding (~6e-8 per entry) is far too coarse
 * for that, and the threads update the vector concurrently without locking
 * (chaotic relaxation), so even the sweep order is not reproducible.  The
 * vector it dumps is certified afterwards by kl_exact_cert.c, which reads the
 * floats as exact rationals and checks every inequality in integer arithmetic.
 *
 * The system, the indexing (m = 3i + 2, N = 3^(k-1), M = N/3) and the damped
 * value iteration are those of kl_scale.c.  Differences:
 *   - lambda is frozen 4e-6 below the located critical value for phase 2
 *     (kl_scale uses 1e-8), so the certified exponent is about 1e-5 below
 *     the true gamma_k;
 *   - optional warm start from the level k-1 vector, c_k[m] = c_{k-1}[m mod
 *     3^(k-1)], which is itself feasible at lambda_{k-1}.
 *
 * Build:  cc -O3 -o kl_scale32 kl_scale32.c -lm -lpthread
 * Usage:  ./kl_scale32 k dump_path [threads=4] [warm_dump|-] [tol=2e-6] [max_sweeps=20000]
 *         warm_dump is a kl_scale dump (doubles) of level k-1.
 */
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

typedef struct {
    double lo, hi, sum_f, sum_c;
} Stats;

typedef struct {
    float *c;
    uint64_t N, t0, t1;
    double lam, keep, mix;
    int update;
    Stats st;
} Job;

static inline float min3(const float *c, uint64_t b, uint64_t M) {
    float v = c[b];
    const float v1 = c[b + M], v2 = c[b + 2 * M];
    if (v1 < v) v = v1;
    if (v2 < v) v = v2;
    return v;
}

static void *sweep(void *arg) {
    Job *job = (Job *)arg;
    float *c = job->c;
    const uint64_t N = job->N, M = N / 3;
    const double alpha = log2(3.0);
    const double w1 = pow(job->lam, -2.0);
    const double w2 = pow(job->lam, alpha - 2.0);
    const double w3 = pow(job->lam, alpha - 1.0);
    const double keep = job->keep, mix = job->mix;
    Stats st = {INFINITY, 0.0, 0.0, 0.0};

    const uint64_t t0 = job->t0;
    uint64_t a0 = (12 * t0 + 2) % N, a1 = (12 * t0 + 6) % N, a2 = (12 * t0 + 10) % N;
    uint64_t b0 = (4 * t0) % M, b2 = (2 * t0 + 1) % M;
    const uint64_t s12 = 12 % N, s4 = 4 % M, s2 = 2 % M;

    for (uint64_t t = t0; t < job->t1; t++) {
        const uint64_t i = 3 * t;
        const double c0 = c[i], c1 = c[i + 1], c2 = c[i + 2];
        const double f0 = w1 * c[a0] + w2 * min3(c, b0, M);
        const double f1 = w1 * c[a1];
        const double f2 = w1 * c[a2] + w3 * min3(c, b2, M);
        const double r0 = f0 / c0, r1 = f1 / c1, r2 = f2 / c2;
        if (r0 < st.lo) st.lo = r0;
        if (r1 < st.lo) st.lo = r1;
        if (r2 < st.lo) st.lo = r2;
        if (r0 > st.hi) st.hi = r0;
        if (r1 > st.hi) st.hi = r1;
        if (r2 > st.hi) st.hi = r2;
        st.sum_f += f0 + f1 + f2;
        st.sum_c += c0 + c1 + c2;
        if (job->update) {
            c[i] = (float)(keep * c0 + mix * f0);
            c[i + 1] = (float)(keep * c1 + mix * f1);
            c[i + 2] = (float)(keep * c2 + mix * f2);
        }
        a0 += s12; if (a0 >= N) a0 -= N;
        a1 += s12; if (a1 >= N) a1 -= N;
        a2 += s12; if (a2 >= N) a2 -= N;
        b0 += s4;  if (b0 >= M) b0 -= M;
        b2 += s2;  if (b2 >= M) b2 -= M;
    }
    job->st = st;
    return NULL;
}

static Stats pass(float *c, uint64_t N, int threads, double lam, double scale, double r,
                  double damp, int update) {
    pthread_t th[64];
    Job jobs[64];
    const uint64_t M = N / 3;
    for (int j = 0; j < threads; j++) {
        jobs[j] = (Job){c, N, M * (uint64_t)j / (uint64_t)threads,
                        M * (uint64_t)(j + 1) / (uint64_t)threads, lam,
                        scale * (1.0 - damp), scale * damp / r, update,
                        {0, 0, 0, 0}};
        pthread_create(&th[j], NULL, sweep, &jobs[j]);
    }
    Stats st = {INFINITY, 0.0, 0.0, 0.0};
    for (int j = 0; j < threads; j++) {
        pthread_join(th[j], NULL);
        if (jobs[j].st.lo < st.lo) st.lo = jobs[j].st.lo;
        if (jobs[j].st.hi > st.hi) st.hi = jobs[j].st.hi;
        st.sum_f += jobs[j].st.sum_f;
        st.sum_c += jobs[j].st.sum_c;
    }
    return st;
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "usage: %s k dump_path [threads] [warm_dump|-] [tol] [max_sweeps]\n", argv[0]);
        return 2;
    }
    const int k = atoi(argv[1]);
    const char *dump = argv[2];
    const int threads = argc > 3 ? atoi(argv[3]) : 4;
    const char *warm = argc > 4 && argv[4][0] != '-' ? argv[4] : NULL;
    const double tol = argc > 5 ? atof(argv[5]) : 2e-6;
    const long max_sweeps = argc > 6 ? atol(argv[6]) : 20000;
    if (k < 4 || k > 20 || threads < 1 || threads > 64) {
        fprintf(stderr, "k must be in [4, 20], threads in [1, 64]\n");
        return 2;
    }
    uint64_t N = 1;
    for (int j = 1; j < k; j++) N *= 3;

    float *c = malloc(N * sizeof *c);
    if (!c) {
        fprintf(stderr, "out of memory for k=%d\n", k);
        return 1;
    }
    double lam = 1.7;
    if (warm) {
        const uint64_t Np = N / 3;
        FILE *fp = fopen(warm, "rb");
        double *buf = malloc((1u << 20) * sizeof *buf);
        if (!fp || !buf || fread(&lam, sizeof lam, 1, fp) != 1) {
            fprintf(stderr, "cannot read warm start %s\n", warm);
            return 1;
        }
        uint64_t done = 0;
        while (done < Np) {
            uint64_t want = Np - done;
            if (want > (1u << 20)) want = 1u << 20;
            if (fread(buf, sizeof *buf, want, fp) != want) {
                fprintf(stderr, "short warm start\n");
                return 1;
            }
            for (uint64_t i = 0; i < want; i++) {
                const float v = (float)buf[i];
                c[done + i] = v;
                c[done + i + Np] = v;
                c[done + i + 2 * Np] = v;
            }
            done += want;
        }
        fclose(fp);
        free(buf);
    } else {
        for (uint64_t i = 0; i < N; i++) c[i] = 1.0f;
    }

    const double t_start = now_s();
    const double damp = 0.5, eta = 0.8;
    double scale = 1.0, r = 1.0;
    long sweeps = 0;
    Stats st = {0, 0, 0, 0};

    /* ---- phase 1: locate the critical lambda ---- */
    for (sweeps = 1; sweeps <= max_sweeps; sweeps++) {
        st = pass(c, N, threads, lam, scale, r, damp, 1);
        r = st.sum_f / st.sum_c;
        scale = (double)N / st.sum_c;
        if (sweeps % 50 == 0) {
            fprintf(stderr, "sweep %ld lam=%.9f gamma=%.9f spread=%.3e t=%.0fs\n", sweeps, lam,
                    log2(lam), st.hi / st.lo - 1.0, now_s() - t_start);
        }
        if (st.hi / st.lo - 1.0 < tol) break;
        lam *= pow(r, eta);
    }

    /* ---- phase 2: push every row above 1 at a slightly smaller lambda ---- */
    const double lam_cert = lam * (1.0 - 4e-6);
    const double margin = 1e-6;
    Stats cert = {0, 0, 0, 0};
    long cert_rounds = 0;
    for (cert_rounds = 1; cert_rounds <= max_sweeps; cert_rounds++) {
        cert = pass(c, N, threads, lam_cert, 1.0, 1.0, 0.0, 0); /* read-only */
        if (cert.lo >= 1.0 + margin) break;
        r = cert.sum_f / cert.sum_c;
        scale = (double)N / cert.sum_c;
        for (int rep = 0; rep < 3; rep++) {
            const Stats u = pass(c, N, threads, lam_cert, scale, r, damp, 1);
            r = u.sum_f / u.sum_c;
            scale = (double)N / u.sum_c;
        }
    }

    float cmin = INFINITY, cmax = 0.0f;
    for (uint64_t i = 0; i < N; i++) {
        if (c[i] < cmin) cmin = c[i];
        if (c[i] > cmax) cmax = c[i];
    }
    printf("k=%d N=%llu threads=%d warm=%d sweeps=%ld cert_rounds=%ld spread=%.3e lam_iter=%.12f gamma_iter=%.12f\n",
           k, (unsigned long long)N, threads, warm != NULL, sweeps, cert_rounds,
           st.hi / st.lo - 1.0, lam, log2(lam));
    printf("FLOAT k=%d lam=%.12f gamma=%.12f min_ratio=%.12f ok=%d Cmax=%.5f time=%.2fs\n",
           k, lam_cert, log2(lam_cert), cert.lo, cert.lo >= 1.0 + margin,
           (double)cmax / (double)cmin, now_s() - t_start);

    FILE *fp = fopen(dump, "wb");
    if (!fp) {
        perror("dump");
        return 1;
    }
    fwrite(&lam_cert, sizeof lam_cert, 1, fp);
    fwrite(c, sizeof *c, N, fp);
    fclose(fp);
    free(c);
    return cert.lo >= 1.0 + margin ? 0 : 1;
}
