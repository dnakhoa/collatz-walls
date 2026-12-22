/*
 * core_hamming_cert.c — Exact Carry-Firewall Induction Solver up to Hamming Weight w = 8
 *
 * Uses exact 24-limb (1536-bit) unsigned arithmetic to trace accelerated Collatz T_acc
 * without overflow, proving exact universal stopping-time ceilings Sigma(w) over ALL
 * infinitely many odd integers of binary Hamming weight w <= 8.
 *
 * Compile: cc -O3 -Wall -Wextra topology-lab/core_hamming_cert.c -o topology-lab/core_hamming_cert
 * Run:     ./topology-lab/core_hamming_cert
 */

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NLIMBS 24  /* 1536 bits: safe up to >1000-step climbs */

typedef struct {
    uint64_t w[NLIMBS];
} u1536;

typedef struct {
    u1536 x;
    uint16_t max_bit;
    uint16_t sig;
} CoreNode;

static inline u1536 u_zero(void) {
    u1536 r;
    memset(&r, 0, sizeof(r));
    return r;
}

static inline u1536 u_one(void) {
    u1536 r = u_zero();
    r.w[0] = 1ULL;
    return r;
}

static inline void u_set_bit(u1536 *a, int b) {
    a->w[b >> 6] |= (1ULL << (b & 63));
}

static inline int u_bit_length(const u1536 *a) {
    for (int i = NLIMBS - 1; i >= 0; --i) {
        if (a->w[i] != 0) {
            return (i << 6) + (64 - __builtin_clzll(a->w[i]));
        }
    }
    return 0;
}

/* Return 1 if a < b, 0 otherwise */
static inline int u_lt(const u1536 *a, const u1536 *b) {
    for (int i = NLIMBS - 1; i >= 0; --i) {
        if (a->w[i] != b->w[i]) {
            return a->w[i] < b->w[i];
        }
    }
    return 0;
}

static inline void u_rshift1(u1536 *a) {
    uint64_t carry = 0;
    for (int i = NLIMBS - 1; i >= 0; --i) {
        uint64_t next_carry = (a->w[i] & 1ULL) << 63;
        a->w[i] = (a->w[i] >> 1) | carry;
        carry = next_carry;
    }
}

/* Compute (3*a + 1) / 2 in-place; abort on top-limb overflow */
static inline void u_collatz_odd(u1536 *a) {
    /* First compute 3*a + 1 using __uint128_t, then >> 1 */
    __uint128_t carry = 1;
    for (int i = 0; i < NLIMBS; ++i) {
        __uint128_t val = (__uint128_t)a->w[i] * 3U + carry;
        a->w[i] = (uint64_t)val;
        carry = val >> 64;
    }
    if (carry != 0) {
        fprintf(stderr, "FATAL: 1536-bit overflow in u_collatz_odd!\n");
        exit(2);
    }
    u_rshift1(a);
}

/* Check 2^t > 3^{a_t} safely by tracking 2^t vs 3^a directly in u1536 */
static void trace_stopping_times(const u1536 *x0, int *out_sig, int *out_sig_c) {
    u1536 x = *x0;
    u1536 p2 = u_one();
    u1536 p3 = u_one();
    int t = 0;
    int sig_c = -1;

    while (!u_lt(&x, x0)) {
        t += 1;
        /* p2 *= 2 */
        uint64_t c2 = 0;
        for (int i = 0; i < NLIMBS; ++i) {
            uint64_t v = p2.w[i];
            p2.w[i] = (v << 1) | c2;
            c2 = v >> 63;
        }
        if (c2 != 0) {
            fprintf(stderr, "FATAL: 2^t overflow at t=%d\n", t);
            exit(2);
        }

        if (x.w[0] & 1ULL) {
            u_collatz_odd(&x);
            /* p3 *= 3 */
            __uint128_t c3 = 0;
            for (int i = 0; i < NLIMBS; ++i) {
                __uint128_t v = (__uint128_t)p3.w[i] * 3U + c3;
                p3.w[i] = (uint64_t)v;
                c3 = v >> 64;
            }
            if (c3 != 0) {
                fprintf(stderr, "FATAL: 3^a overflow at t=%d\n", t);
                exit(2);
            }
        } else {
            u_rshift1(&x);
        }

        if (sig_c < 0 && u_lt(&p3, &p2)) {
            sig_c = t;
        }
    }
    *out_sig = t;
    *out_sig_c = sig_c;
}

static void print_u1536_bits(const u1536 *a) {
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
    CoreNode *core = (CoreNode *)malloc(sizeof(CoreNode));
    core[0].x = u_one();
    core[0].max_bit = 0;
    core[0].sig = 2;
    size_t core_len = 1;

    printf("w | Core(w) | Sigma(w) | MaxBitLen | CoeffMismatches | Extremal x* (2-adic bits)\n");
    printf("1 |       1 |        2 |         1 |               0 | 2^0\n");

    int best_sig = 2;
    u1536 best_x = u_one();

    for (int w = 2; w <= 8; ++w) {
        size_t next_cap = 0;
        for (size_t i = 0; i < core_len; ++i) {
            if (core[i].sig > core[i].max_bit + 1) {
                next_cap += (size_t)(core[i].sig - core[i].max_bit - 1);
            }
        }
        CoreNode *nxt = (CoreNode *)malloc(next_cap * sizeof(CoreNode));
        if (!nxt) {
            fprintf(stderr, "OOM allocating %zu nodes at w=%d\n", next_cap, w);
            return 1;
        }

        size_t pos = 0;
        uint64_t mismatches = 0;
        for (size_t i = 0; i < core_len; ++i) {
            int mb = core[i].max_bit;
            int sr = core[i].sig;
            for (int A = mb + 1; A < sr; ++A) {
                u1536 x = core[i].x;
                u_set_bit(&x, A);
                int sig = 0, sig_c = 0;
                trace_stopping_times(&x, &sig, &sig_c);
                if (sig != sig_c) mismatches++;
                nxt[pos].x = x;
                nxt[pos].max_bit = (uint16_t)A;
                nxt[pos].sig = (uint16_t)sig;
                pos++;
                if (sig > best_sig) {
                    best_sig = sig;
                    best_x = x;
                }
            }
        }

        free(core);
        core = nxt;
        core_len = pos;
        printf("%d | %7zu | %8d | %9d | %15" PRIu64 " | ",
               w, core_len, best_sig, u_bit_length(&best_x), mismatches);
        print_u1536_bits(&best_x);
        printf("\n");
        if (mismatches != 0) {
            fprintf(stderr, "Coeff mismatch at w=%d!\n", w);
            return 3;
        }
    }

    size_t core9_cap = 0;
    for (size_t i = 0; i < core_len; ++i) {
        if (core[i].sig > core[i].max_bit + 1) {
            core9_cap += (size_t)(core[i].sig - core[i].max_bit - 1);
        }
    }
    printf("Next horizon |Core(9)| count = %zu\n", core9_cap);
    free(core);
    return 0;
}
