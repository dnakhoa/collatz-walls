/*
 * gm_prune.c -- Stage 247: window-pruned exact m-block lemma G_m(B) for 3 <= m <= 6.
 *
 * CORE_AXES: positivity is the size cut x_0 < 2^B on a positive odd integer (an integer
 *   that small cannot satisfy a long 2-adic alignment at run j = 2m - 2 unless a W-bit
 *   window of 3^{-s} matches the accumulated sum modulo 2^W); all-prime integrality is
 *   c = 1 in m_i 3^{k_i} - 1 = 2^{r_i} x_{i+1}.  Every candidate hit and witness is
 *   settled in exact integers by Python's sim_m.
 * KILL_GATE_1_STAGE: (a) recall test in dump mode must find 100% of j = 2m - 2 tuples
 *   with R >= RD + 1 and e >= W (0 misses on m=4, B=10..28 and m=5, B=10..20);
 *   (b) pruned results settled in exact Python must match exhaustive gm_exact.c on
 *   every tested (B, m), including G_4(74).  One mismatch kills the stage.
 *
 * Pruning Lemma (generalizing g3_prune.c to arbitrary m >= 3):
 *   A prefix (k_0, r_0, ..., k_{m-2}, r_{m-2}) of length j = 2m - 2 with sum S = s + R < B
 *   (s = sum k_t, R = sum r_t >= m - 1, w = B - k_0) fixes one x_0 < 2^B with
 *   k_{m-1} = (B - S) + e, a_m = B - R + e, and
 *     u_m <= B + (DELTA_HI - 1)(B - R + e) - R - 1 + PAD.
 *   Here e = v_2(floor(X / 2^w)) where
 *     X = sum_{t=0}^{m-2} 2^{T_t} J_{K_t} - sum_{t=0}^{m-2} 2^{T_t + r_t} J_{K_t}.
 *   With floor(sum frac_pos - sum frac_neg) = kappa in {-(m-1), ..., m-2} (2m-2 values),
 *   e >= W implies:
 *     win_s(p) == acc_win + kappa  (mod 2^W),  p = B - s - R >= 1.
 *
 * Modes:
 *   gm_prune pass1 B m nproc idx           -- prefixes j <= 2m - 3 (prints A, U, RESULT)
 *   gm_prune full  B m nproc idx W RD [dump]
 *       pass1: prefixes j <= 2m - 3 (sharded by k_0 % nproc == idx)
 *       passA2: prefixes j = 2m - 2 with R <= RD (sharded by k_0 % nproc == idx)
 *       passB: hash-matching for j = 2m - 2 with R >= RD + 1 (sharded by s % nproc == idx)
 *       In dump mode, passA2 also emits TRUE lines for every R >= RD + 1 tuple with e >= W.
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NL 6
#define NBITS (64 * NL)
#define KMAX 260
#define MMAX 6
#define DELTA_HI 1.5849625007211563
#define DM1 (DELTA_HI - 1.0)

typedef uint64_t u64;
typedef unsigned __int128 u128;
typedef struct { u64 v[NL]; } big;

static big INV3[260];
static big POW3[KMAX + 1];
static int BL3[KMAX + 1];

static int B, M, P, IDX;
static int WD = 28, RD = 30;
static int DUMP = 0, PASS1_ONLY = 0;
static u64 W_MASK = 0;
static int W_NL = 0; /* limbs in Jtab */
static u64 *JTAB = NULL; /* J_s mod 2^(B + 128) for s = 0..B */
static double PAD;

static int pre[2 * MMAX];
static long long sims = 0, pass_a2 = 0, lookups = 0, cands = 0, fallbacks = 0;

static int best_a[MMAX + 1];
static int wit_a[MMAX + 1][2 * MMAX], wit_aj[MMAX + 1];
static double best_u[MMAX + 1];
static int wit_u[MMAX + 1][2 * MMAX], wit_uj[MMAX + 1];

/* -------------------- multi-limb helpers (for pass1 and witness checks) -------------------- */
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
        u64 lo = (i + w < NL) ? x->v[i + w] : 0;
        u64 hi = (i + w + 1 < NL) ? x->v[i + w + 1] : 0;
        x->v[i] = b ? ((lo >> b) | (hi << (64 - b))) : lo;
    }
}

static inline void shl_to(big *out, const big *a, int s) {
    int w = s >> 6, b = s & 63;
    for (int i = NL - 1; i >= 0; i--) {
        u64 hi = (i - w >= 0) ? a->v[i - w] : 0;
        u64 lo = (i - w - 1 >= 0) ? a->v[i - w - 1] : 0;
        out->v[i] = b ? ((hi << b) | (lo >> (64 - b))) : hi;
    }
}

static inline void add_big(big *x, const big *y) {
    u128 c = 0;
    for (int i = 0; i < NL; i++) {
        c += (u128)x->v[i] + y->v[i];
        x->v[i] = (u64)c;
        c >>= 64;
    }
}

static inline void sub_big(big *x, const big *y) {
    u64 br = 0;
    for (int i = 0; i < NL; i++) {
        u64 a = x->v[i], b = y->v[i];
        u64 d = a - b - br;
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

static inline void mul_big(big *out, const big *a, const big *b) {
    int la = (bitlen(a) + 63) >> 6, lb = (bitlen(b) + 63) >> 6;
    u64 r[2 * NL];
    memset(r, 0, sizeof r);
    for (int i = 0; i < la; i++) {
        u128 c = 0;
        for (int j = 0; j < lb; j++) {
            c += (u128)a->v[i] * b->v[j] + r[i + j];
            r[i + j] = (u64)c;
            c >>= 64;
        }
        r[i + lb] = (u64)c;
    }
    memcpy(out->v, r, sizeof out->v);
}

static void mul_trunc(big *out, const big *a, const big *b) {
    u64 r[NL];
    memset(r, 0, sizeof r);
    for (int i = 0; i < NL; i++) {
        u128 c = 0;
        for (int j = 0; i + j < NL; j++) {
            c += (u128)a->v[i] * b->v[j] + r[i + j];
            r[i + j] = (u64)c;
            c >>= 64;
        }
    }
    memcpy(out->v, r, sizeof out->v);
}

static double log2_hi(const big *m) {
    int bl = bitlen(m);
    if (bl <= 53) return log2((double)m->v[0]) + 1e-11;
    big t = *m;
    shr_big(&t, bl - 53);
    return (double)(bl - 53) + log2((double)t.v[0] + 1.0) + 1e-11;
}

/* -------------------- 192-bit window helpers (for fast exact passA2) -------------------- */
static inline u64 limb(const u64 *a, int i) { return (i < 0 || i >= W_NL) ? 0ULL : a[i]; }

static inline void window3(const u64 *a, int q, u64 out[3]) {
    int li = q >> 6;
    int sh = q & 63;
    for (int j = 0; j < 3; j++) {
        u64 lo = limb(a, li + j);
        if (sh == 0) out[j] = lo;
        else out[j] = (lo >> sh) | (limb(a, li + j + 1) << (64 - sh));
    }
}

static inline u64 wbits64(const u64 *a, int t) {
    int li = t >> 6;
    int sh = t & 63;
    u64 lo = limb(a, li);
    if (sh == 0) return lo;
    return (lo >> sh) | (limb(a, li + 1) << (64 - sh));
}

static inline void add3(u64 r[3], const u64 a[3], const u64 b[3]) {
    u128 t = (u128)a[0] + b[0];
    r[0] = (u64)t;
    u64 c = (u64)(t >> 64);
    t = (u128)a[1] + b[1] + c;
    r[1] = (u64)t;
    c = (u64)(t >> 64);
    r[2] = a[2] + b[2] + c;
}

static inline void sub3(u64 r[3], const u64 a[3], const u64 b[3]) {
    u128 t = (u128)a[0] - b[0];
    r[0] = (u64)t;
    u64 bo = (u64)(t >> 64) & 1ULL;
    t = (u128)a[1] - b[1] - bo;
    r[1] = (u64)t;
    bo = (u64)(t >> 64) & 1ULL;
    r[2] = a[2] - b[2] - bo;
}

/* Could a carry in {-(M-1), ..., M-2} from bits below r[0] affect r[2]? */
static inline int ambig_m(const u64 r[3]) {
    u64 lo = (u64)(M - 1);
    if (r[1] == 0ULL && r[0] <= lo) return 1;
    if (r[1] == ~0ULL && r[0] >= ~lo) return 1;
    return 0;
}

/* Strict upper bound on log2(m_0) from r[1] holding bits [w-64, w) of X with carry margin M. */
static inline double log2_m0_hi_m(const u64 r[3], int w) {
    return (double)(w - 64) + log2((double)r[1] * (1.0 + 4.5e-16) + (double)(M + 1)) + 1e-11;
}

/* -------------------- exact simulation for pass1 -------------------- */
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
            fallbacks++;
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

/* -------------------- pass1 + passA2 recursion -------------------- */
static void node_pass1(int j, int s, const big *acc, int K, int T) {
    int k0 = pre[0];
    int w = B - k0;
    big m0 = *acc, X;
    int wl = w >> 6, wb = w & 63;
    for (int i = wl + 1; i < NL; i++) m0.v[i] = 0;
    if (wl < NL) m0.v[wl] &= wb ? ((1ULL << wb) - 1ULL) : 0ULL;
    shl_to(&X, &m0, k0);
    simulate(&X, j);
    if (j >= 2 * M - 3) return;
    big term, child;
    for (int p = 1; s + p < B; p++) {
        pre[j] = p;
        child = *acc;
        if (j & 1) {
            shl_to(&term, &INV3[K], T + p);
            sub_big(&child, &term);
            node_pass1(j + 1, s + p, &child, K, T + p);
        } else {
            shl_to(&term, &INV3[K + p], T + p);
            add_big(&child, &term);
            node_pass1(j + 1, s + p, &child, K + p, T + p);
        }
    }
}

/*
 * Fast 192-bit recursion for j = 2M - 2 with R <= RD (and dump mode for R >= RD + 1).
 * Note: R_cur is sum of r_0..r_{t-1}, S_cur is sum of all runs chosen so far,
 *       K_cur is sum of k_0..k_{t}, base = B - k_0 - 128.
 *       acc3 tracks the 192-bit window of X centered at bit w = B - k_0 (top limb = bits [w, w+64)).
 */
static void node_a2(int j, int S_cur, int K_cur, int R_cur, int base, const u64 acc3[3]) {
    const int k0 = pre[0];
    const int w = B - k0;
    const int rem_runs = (2 * M - 2) - j; /* >= 1 */
    u64 term[3], child[3];

    if (j == 2 * M - 3) {
        /* Choosing the last even run r_{M-2}; must satisfy S_cur + r <= B - 1 */
        int r_max = B - 1 - S_cur;
        int r_cap = DUMP ? r_max : (RD - R_cur);
        if (r_cap > r_max) r_cap = r_max;
        if (r_cap < 1) return;
        const u64 *Js = JTAB + (size_t)K_cur * (size_t)W_NL;
        /* Slide position q = base - (S_cur - k0) - r = (B - 128) - S_cur - r */
        int q = (B - 128) - S_cur - 1;
        window3(Js, q, term);
        for (int r = 1; r <= r_cap; r++) {
            sub3(child, acc3, term);
            u64 H = child[2];
            int fb = (H == 0ULL) || ambig_m(child);
            int R_tot = R_cur + r;
            if (DUMP && R_tot > RD) {
                if (fb || __builtin_ctzll(H) >= WD) {
                    printf("TRUE %d", j + 1);
                    for (int t = 0; t < j; t++) printf(" %d", pre[t]);
                    printf(" %d\n", r);
                }
            } else if (__builtin_expect(fb, 0)) {
                printf("FALLBACK %d", j + 1);
                for (int t = 0; t < j; t++) printf(" %d", pre[t]);
                printf(" %d\n", r);
                fallbacks++;
            } else {
                int e = __builtin_ctzll(H);
                int am = B - R_tot + e;
                if (am > best_a[M]) {
                    best_a[M] = am;
                    wit_aj[M] = j + 1;
                    memcpy(wit_a[M], pre, sizeof(int) * (size_t)j);
                    wit_a[M][j] = r;
                }
                double uf = (double)B + DM1 * (double)am - (double)R_tot - 1.0 + PAD;
                if (uf > best_u[M]) {
                    double u0 = (double)k0 + log2_m0_hi_m(child, w);
                    double um = u0 + DM1 * (double)am - (double)R_tot - 1.0 + PAD;
                    if (um > best_u[M]) {
                        best_u[M] = um;
                        wit_uj[M] = j + 1;
                        memcpy(wit_u[M], pre, sizeof(int) * (size_t)j);
                        wit_u[M][j] = r;
                    }
                }
            }
            if (r < r_cap) {
                q--;
                term[2] = (term[2] << 1) | (term[1] >> 63);
                term[1] = (term[1] << 1) | (term[0] >> 63);
                term[0] = (term[0] << 1) | ((q >= 0 && ((Js[q >> 6] >> (q & 63)) & 1ULL)) ? 1ULL : 0ULL);
            }
        }
        pass_a2 += r_cap;
        return;
    }

    if (j & 1) {
        /* Choosing an even run r_i; there are (M - 1) - (j + 1)/2 more even runs after this one */
        int rem_even_after = (M - 2) - (j / 2);
        int r_max = B - rem_runs - S_cur;
        if (!DUMP) {
            int r_lim = RD - R_cur - rem_even_after;
            if (r_lim < r_max) r_max = r_lim;
        }
        const u64 *Js = JTAB + (size_t)K_cur * (size_t)W_NL;
        for (int r = 1; r <= r_max; r++) {
            pre[j] = r;
            int q = (B - 128) - (S_cur + r);
            window3(Js, q, term);
            sub3(child, acc3, term);
            node_a2(j + 1, S_cur + r, K_cur, R_cur + r, base, child);
        }
    } else {
        /* Choosing an odd run k_i */
        int k_max = B - rem_runs - S_cur;
        for (int k = 1; k <= k_max; k++) {
            pre[j] = k;
            int K_next = K_cur + k;
            const u64 *Js = JTAB + (size_t)K_next * (size_t)W_NL;
            int q = (B - 128) - (S_cur + k);
            window3(Js, q, term);
            add3(child, acc3, term);
            node_a2(j + 1, S_cur + k, K_next, R_cur, base, child);
        }
    }
}

/* -------------------- passB: hash lookup for j = 2M - 2 with R >= RD + 1 -------------------- */
static uint32_t *HKEY = NULL, *HPOS = NULL;
static int TS = 0, LG = 0;

static void dfs_passB(int j, int s_target, int S_cur, int K_cur, int R_cur, uint32_t acc_w) {
    /* Prefix has length j; we must reach j = 2M - 3 with K_cur == s_target. */
    if (j == 2 * M - 3) {
        /* Last even run r_{M-2} gives p = B - S_cur - r_{M-2}. We need r_{M-2} >= 1 and p >= 1
         * and R_cur + r_{M-2} >= RD + 1  <=>  p <= min(B - S_cur - 1, B - s_target - RD - 1). */
        int pmax = B - S_cur - 1;
        int p_rd = B - s_target - RD - 1;
        if (p_rd < pmax) pmax = p_rd;
        if (pmax < 1) return;
        for (int kap = -(M - 1); kap <= M - 2; kap++) {
            uint32_t key = (acc_w + (uint32_t)kap) & (uint32_t)W_MASK;
            uint32_t h = (key * 0x9E3779B1u) >> (32 - LG);
            lookups++;
            while (HPOS[h]) {
                if (HKEY[h] == key && (int)HPOS[h] <= pmax) {
                    int p = (int)HPOS[h];
                    int r_last = B - S_cur - p;
                    if (r_last >= 1 && R_cur + r_last > RD) {
                        printf("CAND %d", j + 1);
                        for (int t = 0; t < j; t++) printf(" %d", pre[t]);
                        printf(" %d\n", r_last);
                        cands++;
                    }
                }
                h = (h + 1u) & (uint32_t)(TS - 1);
            }
        }
        return;
    }

    int odds_left = 0, evens_after = 0;
    for (int t = j; t < 2 * M - 3; t++) if ((t & 1) == 0) odds_left++;
    for (int t = j + 1; t < 2 * M - 3; t++) if (t & 1) evens_after++;

    if (j & 1) {
        /* Choosing even run r_i (before r_{M-2}). Need room for remaining odd runs (s_target - K_cur)
         * plus evens_after + 1 (for r_{M-2}) plus p >= 1. */
        int k_rem = s_target - K_cur;
        int r_max = B - S_cur - k_rem - evens_after - 2;
        if (r_max < 1) return;
        const u64 *Js = JTAB + (size_t)K_cur * (size_t)W_NL;
        for (int r = 1; r <= r_max; r++) {
            pre[j] = r;
            int pos = B - (S_cur + r);
            uint32_t subw = (uint32_t)wbits64(Js, pos);
            dfs_passB(j + 1, s_target, S_cur + r, K_cur, R_cur + r, acc_w - subw);
        }
    } else {
        /* Choosing odd run k_i. If this is the last odd run (odds_left == 1), k MUST equal s_target - K_cur! */
        int k_rem = s_target - K_cur;
        if (odds_left == 1) {
            int k = k_rem;
            if (k < 1) return;
            /* Check room for evens_after + 1 + p >= 1 */
            if (S_cur + k + evens_after + 2 > B) return;
            pre[j] = k;
            const u64 *Js = JTAB + (size_t)s_target * (size_t)W_NL;
            int pos = B - (S_cur + k);
            uint32_t addw = (uint32_t)wbits64(Js, pos);
            dfs_passB(j + 1, s_target, S_cur + k, s_target, R_cur, acc_w + addw);
        } else {
            int k_max = k_rem - (odds_left - 1);
            int k_room = B - S_cur - (odds_left - 1) - evens_after - 2;
            if (k_room < k_max) k_max = k_room;
            for (int k = 1; k <= k_max; k++) {
                pre[j] = k;
                int K_next = K_cur + k;
                const u64 *Js = JTAB + (size_t)K_next * (size_t)W_NL;
                int pos = B - (S_cur + k);
                uint32_t addw = (uint32_t)wbits64(Js, pos);
                dfs_passB(j + 1, s_target, S_cur + k, K_next, R_cur, acc_w + addw);
            }
        }
    }
}

static void init_jtab(void) {
    int Mbits = B + 128;
    W_NL = (Mbits + 63) / 64 + 1;
    JTAB = (u64 *)calloc((size_t)(B + 1) * (size_t)W_NL, sizeof(u64));
    if (!JTAB) { fprintf(stderr, "out of memory for JTAB\n"); exit(2); }
    JTAB[0] = 1ULL;
    for (int s = 0; s < B; s++) {
        const u64 *a = JTAB + (size_t)s * (size_t)W_NL;
        u64 *b = JTAB + (size_t)(s + 1) * (size_t)W_NL;
        for (int i = 0; i < W_NL; i++) {
            u64 carry = 0ULL, ai = a[i];
            if (!ai) continue;
            for (int j = 0; i + j < W_NL; j++) {
                u64 cj = (j == 0) ? 0xAAAAAAAAAAAAAAABULL : 0xAAAAAAAAAAAAAAAAULL;
                u128 t = (u128)ai * cj + b[i + j] + carry;
                b[i + j] = (u64)t;
                carry = (u64)(t >> 64);
            }
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 6) {
        fprintf(stderr, "usage: %s pass1 B m nproc idx | %s full B m nproc idx W RD [dump]\n", argv[0], argv[0]);
        return 2;
    }
    const char *mode = argv[1];
    if (strcmp(mode, "pass1") == 0) {
        PASS1_ONLY = 1;
    } else if (strcmp(mode, "full") == 0) {
        if (argc < 8) { fprintf(stderr, "missing W RD\n"); return 2; }
        WD = atoi(argv[6]);
        RD = atoi(argv[7]);
        DUMP = (argc >= 9 && strcmp(argv[8], "dump") == 0);
        if (WD < 3 || WD > 32) { fprintf(stderr, "W out of range\n"); return 2; }
    } else {
        fprintf(stderr, "bad mode\n");
        return 2;
    }
    B = atoi(argv[2]);
    M = atoi(argv[3]);
    P = atoi(argv[4]);
    IDX = atoi(argv[5]);
    if (B < 4 || B > 220 || M < 3 || M > MMAX || P < 1 || IDX < 0 || IDX >= P) {
        fprintf(stderr, "bad arguments\n");
        return 2;
    }
    PAD = 1e-8 * (double)B;
    W_MASK = (WD == 32) ? 0xFFFFFFFFULL : ((1ULL << WD) - 1ULL);

    /* Init multi-limb tables */
    big one, inv3, three;
    memset(&one, 0, sizeof one);
    one.v[0] = 1;
    for (int i = 0; i < NL; i++) inv3.v[i] = 0xAAAAAAAAAAAAAAAAULL;
    inv3.v[0] = 0xAAAAAAAAAAAAAAABULL;
    INV3[0] = one;
    for (int k = 1; k < 260; k++) mul_trunc(&INV3[k], &INV3[k - 1], &inv3);
    memset(&three, 0, sizeof three);
    three.v[0] = 3;
    POW3[0] = one;
    BL3[0] = 1;
    for (int k = 1; k <= KMAX; k++) {
        mul_trunc(&POW3[k], &POW3[k - 1], &three);
        BL3[k] = bitlen(&POW3[k]);
    }

    for (int i = 1; i <= M; i++) {
        best_a[i] = B - i;
        wit_aj[i] = -1;
        best_u[i] = (double)B + DM1 * (double)(B - i) - (double)i + PAD;
        wit_uj[i] = -1;
    }

    /* pass1: j <= 2M - 3 */
    if (IDX == 0) {
        big X;
        shl_to(&X, &one, B);
        simulate(&X, 0);
    }
    for (int k0 = 1; k0 < B; k0++) {
        if (k0 % P != IDX) continue;
        pre[0] = k0;
        node_pass1(1, k0, &INV3[k0], k0, 0);
    }

    if (!PASS1_ONLY) {
        init_jtab();
        /* passA2: j = 2M - 2 with R <= RD (or all R in dump mode) */
        for (int k0 = 1; k0 <= B - (2 * M - 2); k0++) {
            if (k0 % P != IDX) continue;
            pre[0] = k0;
            u64 acc3[3];
            window3(JTAB + (size_t)k0 * (size_t)W_NL, B - k0 - 128, acc3);
            node_a2(1, k0, k0, 0, B - k0 - 128, acc3);
        }

        /* passB: hash lookup for j = 2M - 2 with R >= RD + 1 */
        int cap = 16;
        while (cap < 4 * (B + 2)) cap <<= 1;
        HKEY = (uint32_t *)malloc((size_t)cap * sizeof(uint32_t));
        HPOS = (uint32_t *)malloc((size_t)cap * sizeof(uint32_t));
        uint32_t *win = (uint32_t *)malloc((size_t)(B + 4) * sizeof(uint32_t));
        if (!HKEY || !HPOS || !win) { fprintf(stderr, "out of memory\n"); return 2; }
        for (int s = M - 1; s <= B - M; s++) {
            if (s % P != IDX) continue;
            int pmax = B - s - RD - 1;
            if (pmax < 1) continue;
            const u64 *Js = JTAB + (size_t)s * (size_t)W_NL;
            for (int t = 1; t <= pmax; t++) win[t] = (uint32_t)(wbits64(Js, t) & W_MASK);
            TS = 16; LG = 4;
            while (TS < 4 * pmax) { TS <<= 1; LG++; }
            memset(HPOS, 0, (size_t)TS * sizeof(uint32_t));
            for (int p = 1; p <= pmax; p++) {
                uint32_t h = (win[p] * 0x9E3779B1u) >> (32 - LG);
                while (HPOS[h]) h = (h + 1u) & (uint32_t)(TS - 1);
                HKEY[h] = win[p];
                HPOS[h] = (uint32_t)p;
            }
            int k0_max = s - (M - 2);
            for (int k0 = 1; k0 <= k0_max; k0++) {
                pre[0] = k0;
                uint32_t w0 = (uint32_t)wbits64(JTAB + (size_t)k0 * (size_t)W_NL, B - k0);
                dfs_passB(1, s, k0, k0, 0, w0);
            }
        }
        free(HKEY); free(HPOS); free(win); free(JTAB);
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
    printf("PASSB %d %lld %lld\n", B, lookups, cands);
    printf("RESULT %d %d %d %lld %lld %lld\n", B, M, IDX, sims, pass_a2, fallbacks);
    return 0;
}
