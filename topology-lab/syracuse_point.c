/*
 * The minimum of the Syracuse density beyond the level that fits in memory (ledger Section 33).
 *
 * Z_D(a) for a = 2 mod 3 modulo 3^(D+1) is the weight of the depth-D backward tree of a at exponent 1
 * (Z_D(a) = (3^(D+1)/2) p_(D+1)(a) with p_n the law of the n-step Syracuse offset; min_a Z_D(a) = 3^n c_n
 * with n = D + 1 in the notation of Tao's note).  Recursion, with m = 3j + 2:
 *     Z_D(m) = side(m) + Z_D(4m) / 4,
 *     side(m) = (3/4) Z_(D-1)((4m-2)/3)   if m = 2 mod 9,
 *               (3/2) Z_(D-1)((2m-1)/3)   if m = 8 mod 9,     0 if m = 5 mod 9.
 * No minimum over lifts is taken anywhere: this is the true density, not the relaxation of Section 32.
 *
 * Three stages.
 *  1. Dense tables Z_0, ..., Z_E (only the last is kept).  Each pass walks the single cycle of m -> 4m
 *     backwards, so it needs the previous level only.  Printed per level: minimum, where, mean (must be 1),
 *     and the share of unit residues with V_n below 0.1, 0.06, 0.05, 0.04 (V_n = 2 Z on the class 2 mod 3
 *     and V_n(b) = Z(2b) on the class 1 mod 3).
 *  2. One further pass for depth E + 1 that stores nothing: exact minimum and the B smallest residues.
 *  3. From those B residues, a beam search: each survivor is extended by one 3-adic digit in the three
 *     possible ways and Z at the new depth is evaluated for that single residue by summing over all paths of
 *     the tree down to depth E, where the table is read.  Chain tails of weight below EPS are cut.  Two
 *     values are returned for the residue a: "lo" drops the tails (lo <= Z(a)), and "hi" replaces each
 *     tail cw Z_d(x) by cw (11/7)^r Z_E(x mod 3^(E+1)), which is at least as large because one more level
 *     multiplies Z by at most the largest one-step sum 11/7 (hi >= Z(a)).  So
 *         lo <= Z(a) <= hi   and   min over all residues <= Z(a) <= hi :
 *     "hi" at any residue is an UPPER bound for the true minimum at that depth, "lo" is not a bound for
 *     the minimum at all (the beam may miss the true minimiser, and lo is below Z(a)).  Both statements
 *     are up to the rounding of the stored table (single precision unless -DREAL=double).
 *
 * With VAL > 0 the beam starts VAL levels below E and its values are compared with the exact minima of
 * stage 1, which tests both the evaluator and how well a beam tracks the true minimum.
 *
 * Arithmetic: REAL (float by default; -DREAL=double) for the tables, double for the path sums.  Nothing here
 * is interval arithmetic.
 *
 * Further arguments P/Q (Q prime to 3, P/Q = 2 mod 3; a negative P is allowed, write -1/1) are 3-adic
 * rationals: Z_D(P/Q) is printed for every depth from E + 1 to DMAX by the same path sum.
 *
 * Build:  cc -O2 -o syracuse_point syracuse_point.c -lpthread
 * Usage:  syracuse_point E DMAX B [EPS] [VAL] [P/Q ...]
 *         E = depth of the stored table (E = 18: 1.6 GB in float), DMAX = last beam depth, B = beam width
 *         (B = 0: no beam, only the points).
 */
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef REAL
#define REAL float
#endif
typedef REAL real;

#define NT 4
#define NTH 4
static const double TH[NTH] = {0.1, 0.06, 0.05, 0.04};
static uint64_t P3[41];

typedef struct { double v; uint64_t m; } cand_t;

static int cand_cmp(const void *a, const void *b) {
    double x = ((const cand_t *)a)->v, y = ((const cand_t *)b)->v;
    return x < y ? -1 : x > y;
}

/* ---------- stage 1 and 2: one level by a walk round the cycle of m -> 4m ---------- */

typedef struct {
    const real *prev; real *out; uint64_t MOD, N, M; int back_t[4];
    uint64_t m0, len; double sum, mn; uint64_t argmn; uint64_t lo[NTH], hi[NTH];
    cand_t *best; int B, nb;
} arc_t;

static inline double side(const arc_t *a, uint64_t j) {
    uint64_t t = j / 3; unsigned r = (unsigned)(j - 3 * t);
    if (r == 0) return 0.75 * (double)a->prev[(4 * t) % a->M];
    if (r == 2) return 1.5 * (double)a->prev[(2 * t + 1) % a->M];
    return 0;
}

static void *arc_run(void *arg) {
    arc_t *a = (arc_t *)arg;
    uint64_t m = a->m0, f[61];
    f[0] = m;
    for (int i = 1; i <= 60; i++) f[i] = (4 * f[i - 1]) % a->MOD;
    double v = 0;
    for (int i = 60; i >= 0; i--) v = side(a, (f[i] - 2) / 3) + 0.25 * v;
    a->sum = 0; a->mn = 1e300; a->argmn = 0; a->nb = 0;
    memset(a->lo, 0, sizeof a->lo); memset(a->hi, 0, sizeof a->hi);
    for (uint64_t n = 0; n < a->len; n++) {
        uint64_t j = (m - 2) / 3;
        if (n) v = side(a, j) + 0.25 * v;
        if (a->out) a->out[j] = (real)v;
        a->sum += v;
        if (v < a->mn) { a->mn = v; a->argmn = m; }
        if (v < TH[0]) for (int q = 0; q < NTH; q++) { if (v < TH[q]) a->hi[q]++; if (2 * v < TH[q]) a->lo[q]++; }
        if (a->B && (a->nb < a->B || v < a->best[a->nb - 1].v)) {
            int p = a->nb < a->B ? a->nb++ : a->B - 1;
            while (p > 0 && a->best[p - 1].v > v) { a->best[p] = a->best[p - 1]; p--; }
            a->best[p].v = v; a->best[p].m = m;
        }
        m = (m + (uint64_t)a->back_t[m & 3] * a->MOD) >> 2;
    }
    return NULL;
}

static uint64_t powmod(uint64_t b, uint64_t e, uint64_t mod) {
    unsigned __int128 r = 1, x = b % mod;
    while (e) { if (e & 1) r = r * x % mod; x = x * x % mod; e >>= 1; }
    return (uint64_t)r;
}

/* depth D: residues modulo 3^(D+1), N = 3^D of them; prev = Z_(D-1) with 3^(D-1) entries.
   Returns the number of candidates written to best (at most B). */
static int level_pass(int D, const real *prev, real *out, cand_t *best, int B, double *mn_out) {
    arc_t arcs[NT]; pthread_t th[NT];
    uint64_t MOD = P3[D + 1], N = P3[D], M = P3[D - 1];
    int bt[4];
    for (int r = 0; r < 4; r++) for (int t = 0; t < 4; t++) if (((uint64_t)r + (uint64_t)t * (MOD & 3)) % 4 == 0) bt[r] = t;
    uint64_t q = (1 + (uint64_t)bt[1] * MOD) >> 2;                       /* 4^(-1) mod 3^(D+1) */
    int nt = N < 64 ? 1 : NT;
    for (int a = 0; a < nt; a++) {
        uint64_t start = (uint64_t)a * (N / nt), end = (a == nt - 1) ? N : (uint64_t)(a + 1) * (N / nt);
        arcs[a].prev = prev; arcs[a].out = out; arcs[a].MOD = MOD; arcs[a].N = N; arcs[a].M = M;
        memcpy(arcs[a].back_t, bt, sizeof bt);
        arcs[a].m0 = (uint64_t)((unsigned __int128)2 * powmod(q, start, MOD) % MOD);
        arcs[a].len = end - start; arcs[a].B = B;
        arcs[a].best = B ? malloc((size_t)B * sizeof(cand_t)) : NULL;
        pthread_create(&th[a], NULL, arc_run, &arcs[a]);
    }
    double sum = 0, mn = 1e300; uint64_t arg = 0, lo[NTH] = {0}, hi[NTH] = {0};
    int nb = 0; cand_t *all = B ? malloc((size_t)B * nt * sizeof(cand_t)) : NULL;
    for (int a = 0; a < nt; a++) {
        pthread_join(th[a], NULL);
        sum += arcs[a].sum;
        if (arcs[a].mn < mn) { mn = arcs[a].mn; arg = arcs[a].argmn; }
        for (int qd = 0; qd < NTH; qd++) { lo[qd] += arcs[a].lo[qd]; hi[qd] += arcs[a].hi[qd]; }
        if (B) { memcpy(all + nb, arcs[a].best, (size_t)arcs[a].nb * sizeof(cand_t)); nb += arcs[a].nb; free(arcs[a].best); }
    }
    if (B) { qsort(all, (size_t)nb, sizeof(cand_t), cand_cmp); if (nb > B) nb = B; memcpy(best, all, (size_t)nb * sizeof(cand_t)); free(all); }
    printf("exact D=%2d n=%2d  min %.6f at %llu  mean %.9f  share V<0.1 %.4e  <0.06 %.4e  <0.05 %.4e  <0.04 %.4e%s\n",
           D, D + 1, mn, (unsigned long long)arg, sum / (double)N,
           (double)(lo[0] + hi[0]) / (2.0 * N), (double)(lo[1] + hi[1]) / (2.0 * N),
           (double)(lo[2] + hi[2]) / (2.0 * N), (double)(lo[3] + hi[3]) / (2.0 * N), out ? "" : "  (not stored)");
    fflush(stdout);
    if (mn_out) *mn_out = mn;
    return nb;
}

/* ---------- stage 3: Z at one residue by a sum over paths down to the table ---------- */

static const real *TAB; static int TABD; static double EPS;

static double GROW[64];                              /* (11/7)^r */

/* m modulo 3^e with e = TABD + 1 + r; w = weight of the path so far (for the cut only).
 * Returns lo <= Z(m) and adds to *slack an upper bound for Z(m) - lo, so that Z(m) <= lo + slack. */
static double eval2(uint64_t m, int e, int r, double w, double *slack) {
    if (r == 0) return (double)TAB[(m - 2) / 3];
    uint64_t mod = P3[e], cm = P3[e - 1], mm = m;
    double acc = 0, cw = 1.0, sl = 0, s1;
    while (w * cw * 1.5 >= EPS) {
        unsigned c = (unsigned)(mm % 9);
        if (c == 2) { s1 = 0; acc += cw * 0.75 * eval2(((4 * mm - 2) / 3) % cm, e - 1, r - 1, w * cw * 0.75, &s1); sl += cw * 0.75 * s1; }
        else if (c == 8) { s1 = 0; acc += cw * 1.5 * eval2(((2 * mm - 1) / 3) % cm, e - 1, r - 1, w * cw * 1.5, &s1); sl += cw * 1.5 * s1; }
        mm = (4 * mm) % mod; cw *= 0.25;
    }
    /* the cut tail is cw Z_{TABD+r}(mm) <= cw (11/7)^r Z_TABD(mm mod 3^(TABD+1)) */
    sl += cw * GROW[r] * (double)TAB[(mm % P3[TABD + 1] - 2) / 3];
    *slack += sl;
    return acc;
}
static double eval(uint64_t m, int e, int r, double w) { double sl = 0; return eval2(m, e, r, w, &sl); }

typedef struct { cand_t *in; int nin, D, part; cand_t *out; } beam_t;


static void *beam_run(void *arg) {
    beam_t *b = (beam_t *)arg;                       /* in: residues modulo 3^(D+1); out: modulo 3^(D+2) */
    for (int i = b->part; i < b->nin; i += NT)
        for (int t = 0; t < 3; t++) {
            uint64_t y = b->in[i].m + (uint64_t)t * P3[b->D + 1];
            b->out[3 * i + t].m = y;
            b->out[3 * i + t].v = eval(y, b->D + 2, b->D + 1 - TABD, 1.0);
        }
    return NULL;
}

static void digits(uint64_t m, int n, char *buf) {  /* base-3 digits, least significant first */
    for (int i = 0; i < n; i++) { buf[i] = (char)('0' + m % 3); m /= 3; }
    buf[n] = 0;
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: syracuse_point E DMAX B [EPS] [VAL]\n"); return 2; }
    int E = atoi(argv[1]), DMAX = atoi(argv[2]), B = atoi(argv[3]);
    EPS = argc > 4 ? atof(argv[4]) : 1e-10;
    int VAL = argc > 5 ? atoi(argv[5]) : 0;
    P3[0] = 1; for (int i = 1; i <= 40; i++) P3[i] = P3[i - 1] * 3;
    GROW[0] = 1; for (int i = 1; i < 64; i++) GROW[i] = GROW[i - 1] * 11.0 / 7.0;
    if (E < 3 || E > 19 || DMAX > 36 || VAL >= E - 1) { fprintf(stderr, "bad arguments\n"); return 2; }
    int ET = E - VAL;                                 /* depth of the table the beam reads */
    double *exact = calloc(64, sizeof(double));
    real *prev = malloc(sizeof(real)), *keep = NULL; prev[0] = 1;
    cand_t *seed = malloc((size_t)(B + 1) * sizeof(cand_t)); int nseed = 0;
    for (int D = 1; D <= E; D++) {
        real *cur = malloc(P3[D] * sizeof(real));
        if (!cur) { fprintf(stderr, "out of memory at depth %d\n", D); return 1; }
        int nb = level_pass(D, prev, cur, D == ET + 1 ? seed : NULL, D == ET + 1 ? B : 0, &exact[D]);
        if (D == ET + 1) nseed = nb;
        if (prev != keep) free(prev);
        prev = cur;
        if (D == ET) keep = cur;
    }
    if (VAL == 0 && B > 0) nseed = level_pass(E + 1, prev, NULL, seed, B, &exact[E + 1]);
    TAB = keep; TABD = ET;
    for (int ai = 6; ai < argc; ai++) {             /* points P/Q */
        long long P, Q;
        if (sscanf(argv[ai], "%lld/%lld", &P, &Q) != 2 || Q <= 0 || Q % 3 == 0) { fprintf(stderr, "bad point %s\n", argv[ai]); return 2; }
        printf("point %s:", argv[ai]);
        for (int D = ET + 1; D <= DMAX; D++) {
            uint64_t mod = P3[D + 1];
            uint64_t pm = (uint64_t)(((P % (long long)mod) + (long long)mod) % (long long)mod);
            uint64_t qi = powmod((uint64_t)Q % mod, 2 * P3[D] - 1, mod);       /* Q^(phi - 1) */
            uint64_t y = (uint64_t)((unsigned __int128)pm * qi % mod);
            if (y % 3 != 2) { printf(" (not 2 mod 3)"); break; }
            double sl = 0, lo = eval2(y, D + 1, D - ET, 1.0, &sl);
            printf(" %d:%.6g(+%.1e)", D, lo, sl);
        }
        printf("\n"); fflush(stdout);
    }
    if (B == 0) return 0;
    printf("beam: table depth %d, width %d, EPS %.1e, %d seeds at depth %d\n", ET, B, EPS, nseed, ET + 1);
    cand_t *cur = seed; int ncur = nseed;
    char buf[64];
    for (int D = ET + 1; D < DMAX; D++) {            /* extend from depth D to depth D + 1 */
        cand_t *nxt = malloc((size_t)ncur * 3 * sizeof(cand_t));
        pthread_t th[NT]; beam_t bt[NT];
        for (int p = 0; p < NT; p++) { bt[p].in = cur; bt[p].nin = ncur; bt[p].D = D; bt[p].part = p; bt[p].out = nxt; pthread_create(&th[p], NULL, beam_run, &bt[p]); }
        for (int p = 0; p < NT; p++) pthread_join(th[p], NULL);
        qsort(nxt, (size_t)ncur * 3, sizeof(cand_t), cand_cmp);
        int keepn = ncur * 3 < B ? ncur * 3 : B;
        digits(nxt[0].m, D + 2, buf);
        double sl = 0, lo = eval2(nxt[0].m, D + 2, D + 1 - TABD, 1.0, &sl);      /* bracket Z at the beam's argmin */
        printf("beam  D=%2d n=%2d  lo %.6f  hi %.6f  (10th %.6f, last kept %.6f)", D + 1, D + 2, lo, lo + sl, nxt[keepn > 9 ? 9 : keepn - 1].v, nxt[keepn - 1].v);
        if (exact[D + 1] > 0 && lo + sl < exact[D + 1] * (1 - 1e-5)) { printf("  UPPER BOUND VIOLATED"); }
        if (exact[D + 1] > 0) printf("  exact %.6f  ratio %.6f", exact[D + 1], nxt[0].v / exact[D + 1]);
        printf("  digits %s\n", buf);
        fflush(stdout);
        free(cur); cur = nxt; ncur = keepn;
    }
    return 0;
}
