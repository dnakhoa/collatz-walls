/*
 * core_incr_cert.c  --  Stage 24: second, independent certificate for the
 * firewall-free Core, by an incremental algorithm.
 *
 * The Stage 18 / Stage 23 program (core10_dfs_cert.c) re-traces every node
 * from time 0 with its own 2048-bit arithmetic. This program shares no code
 * with it and uses a different recurrence:
 *
 *     T^A(R + 2^A) = T^A(R) + 3^{a_A(R)}        (A >= bit length of R)
 *
 * so a child R' = R + 2^A is born at time A with state x' = x_A(R) + 3^{a_A}
 * and is traced only from its birth to its death. A node R costs
 * sigma_c(R) - bits(R) steps instead of sigma_c(R).
 *
 * Definitions (T(x) = x/2 for even x, (3x+1)/2 for odd x):
 *   sigma_c(R) = least t >= 1 with 3^{a_t} < 2^t   (coefficient stopping time)
 *   Core(1) = {1};  Core(w+1) = { R + 2^A : R in Core(w),
 *                                 bits(R) <= A < sigma_c(R) }.
 *
 * For every node the program also checks sigma(R) = sigma_c(R), i.e. that
 * T^{sigma_c}(R) < R (a "coefficient mismatch" otherwise). For t < sigma_c
 * one has T^t(R) > R automatically, so one comparison per node suffices.
 *
 * Parallel use: NW worker processes, worker ID takes the weight-SPLITW nodes
 * whose preorder index is congruent to ID mod NW. Statistics for weights
 * below SPLITW are written by worker 0 only.
 *
 * Build:  cc -O3 -Wall -Wextra -DMAX_W=11 topology-lab/core_incr_cert.c -o core_incr_cert
 * Run:    ./core_incr_cert ID NW > part_ID.txt        (ID = 0 .. NW-1)
 * Output: "H w K count"   nodes of weight w with top bit K (w <= MAX_W+1)
 *         "S w count max_sigma_c sum_sigma_c mismatches witness_bits..."
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef MAX_W
#define MAX_W 10
#endif
#ifndef SPLITW
#define SPLITW 7
#endif
#define NL 40            /* limbs: 2560 bits */
#define HK 2560

typedef struct { int n; uint64_t d[NL]; } big;

static int ID = 0, NW = 1;
static uint64_t split_index = 0;

static uint64_t hist[MAX_W + 2][HK];
static uint64_t cnt[MAX_W + 2], sigsum[MAX_W + 2], mism[MAX_W + 2];
static int maxsig[MAX_W + 2];
static int wit[MAX_W + 2][MAX_W + 2];
static int bitpos[MAX_W + 2];          /* bit positions of the current node */

static void die(const char *m) { fprintf(stderr, "FATAL: %s\n", m); exit(2); }

static inline int big_bits(const big *a) {
    return a->n == 0 ? 0 : 64 * (a->n - 1) + 64 - __builtin_clzll(a->d[a->n - 1]);
}

/* x <- (3x + 1) / 2, x odd */
static inline void step_odd(big *x) {
    unsigned __int128 c = 1;
    uint64_t prev = 0;
    int n = x->n;
    for (int i = 0; i < n; i++) {
        c += (unsigned __int128)x->d[i] * 3u;
        uint64_t lo = (uint64_t)c;
        c >>= 64;
        if (i) x->d[i - 1] = (prev >> 1) | (lo << 63);
        prev = lo;
    }
    uint64_t top = (uint64_t)c;                    /* 0, 1 or 2 */
    x->d[n - 1] = (prev >> 1) | (top << 63);
    top >>= 1;
    if (top) {
        if (n >= NL) die("x overflow");
        x->d[n] = top;
        x->n = n + 1;
    } else if (x->d[n - 1] == 0) {
        x->n = n - 1;
    }
}

/* x <- x / 2, x even */
static inline void step_even(big *x) {
    int n = x->n;
    for (int i = 0; i + 1 < n; i++) x->d[i] = (x->d[i] >> 1) | (x->d[i + 1] << 63);
    x->d[n - 1] >>= 1;
    if (x->d[n - 1] == 0) x->n = n - 1;
}

static inline void mul3(big *p) {
    unsigned __int128 c = 0;
    int n = p->n;
    for (int i = 0; i < n; i++) {
        c += (unsigned __int128)p->d[i] * 3u;
        p->d[i] = (uint64_t)c;
        c >>= 64;
    }
    if (c) {
        if (n >= NL) die("p3 overflow");
        p->d[n] = (uint64_t)c;
        p->n = n + 1;
    }
}

/* r <- a + b */
static inline void add(big *r, const big *a, const big *b) {
    const big *l = a->n >= b->n ? a : b, *s = a->n >= b->n ? b : a;
    unsigned __int128 c = 0;
    int i = 0;
    for (; i < s->n; i++) { c += (unsigned __int128)l->d[i] + s->d[i]; r->d[i] = (uint64_t)c; c >>= 64; }
    for (; i < l->n; i++) { c += l->d[i]; r->d[i] = (uint64_t)c; c >>= 64; }
    r->n = l->n;
    if (c) {
        if (r->n >= NL) die("add overflow");
        r->d[r->n++] = (uint64_t)c;
    }
}

/* is x < R, where R = sum of 2^bitpos[1..w] (bitpos increasing) */
static int less_than_R(const big *x, int w) {
    int top = bitpos[w];
    int xb = big_bits(x);
    if (xb != top + 1) return xb < top + 1;
    big r;
    r.n = top / 64 + 1;
    memset(r.d, 0, sizeof(uint64_t) * (size_t)r.n);
    for (int i = 1; i <= w; i++) r.d[bitpos[i] / 64] |= 1ull << (bitpos[i] % 64);
    for (int i = r.n - 1; i >= 0; i--) {
        if (x->d[i] != r.d[i]) return x->d[i] < r.d[i];
    }
    return 0;
}

/* Node of weight w born at time t0 = its top bit, with x = T^{t0}(R) and
 * p3 = 3^{a_{t0}(R)}. The caller has set bitpos[w] = t0. */
static void node(const big *xin, const big *p3in, int t0, int w) {
    int record = 1;
    if (w == SPLITW) {
        if (split_index++ % (uint64_t)NW != (uint64_t)ID) return;
    } else if (w < SPLITW) {
        record = (ID == 0);
    }
    big x, p3;
    x.n = xin->n;
    memcpy(x.d, xin->d, sizeof(uint64_t) * (size_t)xin->n);
    p3.n = p3in->n;
    memcpy(p3.d, p3in->d, sizeof(uint64_t) * (size_t)p3in->n);
    int p3bits = big_bits(&p3);
    int t = t0;
    if (record) { hist[w][t0]++; cnt[w]++; }

    for (;;) {
        if (x.d[0] & 1) {
            step_odd(&x);
            mul3(&p3);
            p3bits = big_bits(&p3);
        } else {
            step_even(&x);
        }
        t++;
        if (p3bits <= t) break;                    /* 3^a < 2^t : dead */
        if (t >= HK) die("time overflow");
        if (w < MAX_W) {
            big cx;
            add(&cx, &x, &p3);
            bitpos[w + 1] = t;
            node(&cx, &p3, t, w + 1);
        } else {
            hist[w + 1][t]++;
            cnt[w + 1]++;
        }
    }
    if (record) {
        sigsum[w] += (uint64_t)t;
        if (!less_than_R(&x, w)) mism[w]++;
        if (t > maxsig[w]) {
            maxsig[w] = t;
            for (int i = 1; i <= w; i++) wit[w][i] = bitpos[i];
        }
    }
}

int main(int argc, char **argv) {
    if (argc >= 3) { ID = atoi(argv[1]); NW = atoi(argv[2]); }
    if (NW < 1 || ID < 0 || ID >= NW) die("usage: core_incr_cert ID NW");
    big x, p3;
    x.n = 1; x.d[0] = 1;
    p3.n = 1; p3.d[0] = 1;
    bitpos[1] = 0;
    node(&x, &p3, 0, 1);

    for (int w = 1; w <= MAX_W + 1; w++)
        for (int k = 0; k < HK; k++)
            if (hist[w][k]) printf("H %d %d %llu\n", w, k, (unsigned long long)hist[w][k]);
    for (int w = 1; w <= MAX_W + 1; w++) {
        printf("S %d %llu %d %llu %llu", w, (unsigned long long)cnt[w], maxsig[w],
               (unsigned long long)sigsum[w], (unsigned long long)mism[w]);
        if (w <= MAX_W) for (int i = 1; i <= w; i++) printf(" %d", wit[w][i]);
        printf("\n");
    }
    return 0;
}
