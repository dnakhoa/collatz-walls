/*
 * Longest prefix with at most R runs: a brute-force check of multi-block "prefix ladder" steps
 * (ledger Section 32).
 *
 * For odd x0 let N_R(x0) be the total length of the first R runs of its parity word under
 * T(x) = x/2, (3x+1)/2  (R = 2r - 1 for r blocks: r runs of odd steps and r - 1 runs of even steps).
 * The program computes   max { N_R(x0) : x0 odd, x0 < 2^B }   and a witness.
 *
 * Method.  The first S parity bits of x0 determine x0 mod 2^S (Terras).  A depth-first walk over the
 * parity prefixes with at most R runs keeps, for the least residue rho of the prefix, the exact value
 * y = T^S(rho) and the number K of odd steps; the two children of a prefix are rho and rho + 2^S, and
 * T^S(rho + 2^S) = y + 3^K.  At depth B the residue is the integer x0 itself and its orbit is followed
 * exactly until run R + 1 begins.  Integers whose first B parity bits have more than R runs have
 * N_R < B and are never visited.  Arithmetic: NL limbs of 64 bits (default 3; compile with -DNL=8 for B <= 288); B <= 36 NL keeps
 * every value below 2^(64 NL).
 *
 * Build:  cc -O2 [-DNL=8] -o prefix_runs_check prefix_runs_check.c
 * Usage:  prefix_runs_check B R [nproc id]     walk (the shard `id` of `nproc`, split at depth 20)
 *         prefix_runs_check test               compare with direct simulation for B <= 22
 * Output: one line  "B R shard leaves maxN witness_hi witness_lo".
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef NL
#define NL 3                                               /* 64-bit limbs; B <= 36 NL */
#endif
typedef struct { uint64_t w[NL]; } u192;                   /* w[0] = low limb (the name is historical) */
typedef unsigned __int128 u128;

static inline u192 add(u192 x, u192 y) {
    u192 z; uint64_t carry = 0;
    for (int i = 0; i < NL; i++) { u128 t = (u128)x.w[i] + y.w[i] + carry; z.w[i] = (uint64_t)t; carry = (uint64_t)(t >> 64); }
    return z;
}
static inline u192 shr1(u192 x) {
    u192 z;
    for (int i = 0; i < NL - 1; i++) z.w[i] = (x.w[i] >> 1) | (x.w[i + 1] << 63);
    z.w[NL - 1] = x.w[NL - 1] >> 1; return z;
}
static inline u192 small(uint64_t v) { u192 z; memset(&z, 0, sizeof z); z.w[0] = v; return z; }
static inline u192 inc(u192 x) { return add(x, small(1)); }
static inline u192 Tstep(u192 y) {                         /* one step of T */
    if (y.w[0] & 1) return inc(add(y, shr1(y)));           /* (3y+1)/2 = y + (y-1)/2 + 1 */
    return shr1(y);
}

static u192 pow3[40 * NL];
static int B, R, NPROC = 1, SHARD = 0;
static const int SPLIT = 20;
static uint64_t leaves = 0, split_index = 0;
static int maxN = 0;
static u128 witness = 0;

static void leaf(u128 rho, u192 y, int last, int runs) {
    int depth = B;
    leaves++;
    for (;;) {
        int b = (int)(y.w[0] & 1);
        if (b != last) { runs++; if (runs > R) break; }
        depth++;
        y = Tstep(y);
        last = b;
        if (depth > 60 * NL) { fprintf(stderr, "depth limit\n"); exit(3); }
    }
    if (depth > maxN) { maxN = depth; witness = rho; }
}

/* state: the first S parity bits are fixed; rho = least residue mod 2^S; y = T^S(rho) */
static void walk(int S, u128 rho, u192 y, int K, int last, int runs) {
    if (S == B) { leaf(rho, y, last, runs); return; }
    if (S == SPLIT && NPROC > 1) { if ((split_index++ % (uint64_t)NPROC) != (uint64_t)SHARD) return; }
    for (int b = 0; b < 2; b++) {
        int nr = runs + (b != last);
        if (nr > R) continue;
        u192 cur = y; u128 r2 = rho;
        if ((int)(y.w[0] & 1) != b) { cur = add(y, pow3[K]); r2 = rho + ((u128)1 << S); }
        walk(S + 1, r2, Tstep(cur), K + b, b, nr);
    }
}

static int direct_N(u128 x0, int Rr) {                     /* N_R by simulation, 128-bit (small x0 only) */
    u128 x = x0; int last = 1, runs = 1, depth = 0;
    for (;;) {
        int b = (int)(x & 1);
        if (b != last) { runs++; if (runs > Rr) break; }
        depth++;
        x = b ? (3 * x + 1) / 2 : x / 2;
        last = b;
    }
    return depth;
}

int main(int argc, char **argv) {
    pow3[0] = small(1);
    for (int i = 1; i < 40 * NL; i++) pow3[i] = add(pow3[i - 1], add(pow3[i - 1], pow3[i - 1]));
    u192 two = small(2);
    if (argc == 2 && !strcmp(argv[1], "test")) {
        int bad = 0;
        for (int Rr = 1; Rr <= 9; Rr += 2)
            for (int b = 2; b <= 22; b++) {
                B = b; R = Rr; leaves = 0; maxN = 0; witness = 0; NPROC = 1;
                walk(1, 1, two, 1, 1, 1);                  /* first bit: x0 odd; T(1) = 2 */
                int best = 0; uint64_t cnt = 0; u128 arg = 0;
                for (u128 x0 = 1; x0 < ((u128)1 << b); x0 += 2) {
                    int n = direct_N(x0, Rr);
                    if (n >= b) cnt++;
                    if (n > best) { best = n; arg = x0; }
                }
                int ok = (cnt == leaves) && (best == maxN || (best < b && leaves == 0));
                if (!ok) { bad++; printf("MISMATCH B=%d R=%d: walk leaves %llu max %d, direct count %llu max %d\n", b, Rr,
                                         (unsigned long long)leaves, maxN, (unsigned long long)cnt, best); }
                if (ok && b == 22) printf("B=22 R=%d: leaves %llu, max N = %d at x0 = %llu (direct: %d at %llu)  ok\n", Rr,
                                          (unsigned long long)leaves, maxN, (unsigned long long)witness, best, (unsigned long long)arg);
            }
        printf(bad ? "TEST FAILED\n" : "test passed: R = 1, 3, 5, 7, 9 and B = 2..22 agree with direct simulation\n");
        return bad != 0;
    }
    if (argc < 3) { fprintf(stderr, "usage: prefix_runs_check B R [nproc id] | test\n"); return 2; }
    B = atoi(argv[1]); R = atoi(argv[2]);
    if (argc >= 5) { NPROC = atoi(argv[3]); SHARD = atoi(argv[4]); }
    if (B < SPLIT + 1 || B > 36 * NL) { fprintf(stderr, "need %d < B <= %d (compile with a larger -DNL)\n", SPLIT, 36 * NL); return 2; }
    walk(1, 1, two, 1, 1, 1);
    printf("%d %d %d %llu %d %llu %llu\n", B, R, SHARD, (unsigned long long)leaves, maxN,
           (unsigned long long)(witness >> 64), (unsigned long long)witness);
    return 0;
}
