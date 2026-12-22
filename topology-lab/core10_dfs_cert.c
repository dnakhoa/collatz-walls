/*
 * core10_dfs_cert.c -- Stage 23: the Stage 18 carry-firewall DFS (core9_dfs_cert.c)
 * with the weight limit as a compile-time parameter and two extra outputs:
 *
 *   core_hist.txt   lines "w K count": number of Core(w) nodes whose top bit is K.
 *                   By the Core = Ballot identity this must equal the number of
 *                   residues r in S_K of Hamming weight w - 1, which
 *                   global_carry_attempt_lab.py recounts independently.
 *   sigsum[w]       sum of sigma over Core(w); sigsum[w] - (bits) gives |Core(w+1)|.
 *
 * Compile: cc -O3 -Wall -Wextra -DMAX_W=10 topology-lab/core10_dfs_cert.c -o core10_dfs_cert
 * Run:     ./core10_dfs_cert          (MAX_W=9: ~11 s; MAX_W=10: see GLOBAL_CARRY_ATTEMPT.md)
 */

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NLIMBS 32  /* 2048 bits */
#ifndef MAX_W
#define MAX_W 10
#endif
#define HK 2048
#define MAX_AT 1000

typedef struct {
    uint64_t w[NLIMBS];
} u2048;

static int min_t_for_a[MAX_AT + 1];

static inline u2048 u_zero(void) {
    u2048 r;
    memset(&r, 0, sizeof(r));
    return r;
}

static inline u2048 u_one(void) {
    u2048 r = u_zero();
    r.w[0] = 1ULL;
    return r;
}

static inline int u_top_limb(const u2048 *a) {
    for (int i = NLIMBS - 1; i >= 0; --i) {
        if (a->w[i] != 0) return i;
    }
    return 0;
}

static inline int u_bit_length(const u2048 *a) {
    int top = u_top_limb(a);
    if (a->w[top] == 0) return 0;
    return (top << 6) + (64 - __builtin_clzll(a->w[top]));
}

static inline int u_lt_fast(const u2048 *a, int top_a, const u2048 *b, int top_b) {
    if (top_a != top_b) return top_a < top_b;
    for (int i = top_a; i >= 0; --i) {
        if (a->w[i] != b->w[i]) return a->w[i] < b->w[i];
    }
    return 0;
}

static void init_min_t_table(void) {
    u2048 p2 = u_one();
    u2048 p3 = u_one();
    int top2 = 0, top3 = 0, t = 0;
    for (int a = 0; a <= MAX_AT; ++a) {
        while (!u_lt_fast(&p3, top3, &p2, top2)) {
            t += 1;
            uint64_t c2 = 0;
            for (int i = 0; i <= top2; ++i) {
                uint64_t v = p2.w[i];
                p2.w[i] = (v << 1) | c2;
                c2 = v >> 63;
            }
            if (c2) {
                if (top2 + 1 >= NLIMBS) { fprintf(stderr, "p2 overflow\n"); exit(2); }
                p2.w[++top2] = c2;
            }
        }
        min_t_for_a[a] = t;
        /* p3 *= 3 */
        __uint128_t c3 = 0;
        for (int i = 0; i <= top3; ++i) {
            __uint128_t v = (__uint128_t)p3.w[i] * 3U + c3;
            p3.w[i] = (uint64_t)v;
            c3 = v >> 64;
        }
        if (c3) {
            if (top3 + 1 >= NLIMBS) { fprintf(stderr, "p3 overflow\n"); exit(2); }
            p3.w[++top3] = (uint64_t)c3;
        }
    }
}

static inline void trace_stopping_times(const u2048 *x0, int top0, int *out_sig, int *out_sig_c) {
    u2048 x = *x0;
    int top = top0;
    int t = 0;
    int a = 0;
    int sig_c = -1;

    while (!u_lt_fast(&x, top, x0, top0)) {
        t += 1;
        if (x.w[0] & 1ULL) {
            a += 1;
            __uint128_t carry = 1;
            for (int i = 0; i <= top; ++i) {
                __uint128_t val = (__uint128_t)x.w[i] * 3U + carry;
                x.w[i] = (uint64_t)val;
                carry = val >> 64;
            }
            if (carry) {
                if (top + 1 >= NLIMBS) {
                    fprintf(stderr, "FATAL: 2048-bit overflow!\n");
                    exit(2);
                }
                x.w[++top] = (uint64_t)carry;
            }
            /* >> 1 */
            uint64_t rc = 0;
            for (int i = top; i >= 0; --i) {
                uint64_t nc = (x.w[i] & 1ULL) << 63;
                x.w[i] = (x.w[i] >> 1) | rc;
                rc = nc;
            }
            while (top > 0 && x.w[top] == 0) top--;
        } else {
            uint64_t rc = 0;
            for (int i = top; i >= 0; --i) {
                uint64_t nc = (x.w[i] & 1ULL) << 63;
                x.w[i] = (x.w[i] >> 1) | rc;
                rc = nc;
            }
            while (top > 0 && x.w[top] == 0) top--;
        }

        if (sig_c < 0 && a <= MAX_AT && t >= min_t_for_a[a]) {
            sig_c = t;
        }
    }
    *out_sig = t;
    *out_sig_c = sig_c;
}

static uint64_t core_counts[MAX_W + 1];
static uint64_t mismatches[MAX_W + 1];
static int max_sig_at_w[MAX_W + 1];
static u2048 best_x_at_w[MAX_W + 1];
static uint64_t next_cap = 0;
static uint64_t hist[MAX_W + 1][HK];   /* hist[w][K] = #Core(w) with top bit K */
static uint64_t sigsum[MAX_W + 1];

static void dfs(int w, const u2048 *x, int top_x, int max_bit, int sig) {
    core_counts[w]++;
    hist[w][max_bit]++;
    sigsum[w] += (uint64_t)sig;
    if (sig > max_sig_at_w[w]) {
        max_sig_at_w[w] = sig;
        best_x_at_w[w] = *x;
    }
    if (w == MAX_W) {
        if (sig > max_bit + 1) {
            next_cap += (uint64_t)(sig - max_bit - 1);
        }
        return;
    }
    for (int A = max_bit + 1; A < sig; ++A) {
        u2048 child = *x;
        int limb = A >> 6;
        child.w[limb] |= (1ULL << (A & 63));
        int child_top = limb > top_x ? limb : top_x;
        int csig = 0, csig_c = 0;
        trace_stopping_times(&child, child_top, &csig, &csig_c);
        if (csig != csig_c) {
            mismatches[w + 1]++;
        }
        dfs(w + 1, &child, child_top, A, csig);
    }
}

static void print_bits(const u2048 *a) {
    int first = 1;
    for (int i = 0; i < NLIMBS; ++i) {
        uint64_t v = a->w[i];
        while (v) {
            int b = __builtin_ctzll(v);
            if (!first) printf("+");
            printf("2^%d", (i << 6) + b);
            first = 0;
            v &= v - 1;
        }
    }
}

int main(void) {
    clock_t t0 = clock();
    init_min_t_table();
    u2048 root = u_one();
    max_sig_at_w[1] = 2;
    best_x_at_w[1] = root;
    dfs(1, &root, 0, 0, 2);

    printf("w |  |Core(w)| | Sigma(w) | MaxBitLen | CoeffMismatches | Extremal x* (2-adic bits)\n");
    int running_max = 0;
    u2048 running_x = u_one();
    for (int w = 1; w <= MAX_W; ++w) {
        if (max_sig_at_w[w] > running_max) {
            running_max = max_sig_at_w[w];
            running_x = best_x_at_w[w];
        }
        printf("%d | %10" PRIu64 " | %8d | %9d | %15" PRIu64 " | ",
               w, core_counts[w], running_max, u_bit_length(&running_x), mismatches[w]);
        print_bits(&running_x);
        printf("\n");
        if (mismatches[w] != 0) {
            fprintf(stderr, "FATAL: Coeff mismatch at w=%d!\n", w);
            return 3;
        }
    }
    double elapsed = (double)(clock() - t0) / CLOCKS_PER_SEC;
    FILE *f = fopen("core_hist.txt", "w");
    for (int w = 1; w <= MAX_W; ++w) for (int K = 0; K < HK; ++K) if (hist[w][K]) fprintf(f, "%d %d %" PRIu64 "\n", w, K, hist[w][K]);
    fclose(f);
    for (int w = 1; w <= MAX_W; ++w) printf("sigsum[%d]=%" PRIu64 "\n", w, sigsum[w]);
    printf("Next horizon |Core(MAX_W+1)| count = %" PRIu64 " (elapsed=%.3fs)\n", next_cap, elapsed);
    return 0;
}
