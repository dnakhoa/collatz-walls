/*
 * Second implementation of the three-block quantities G_3(B) (ledger Sections 31 and 33).
 * Shares no code and no method with g3_exact.c / g3_lab.py: no class formulas, no 2-adic windows,
 * no carries.  It walks the parity prefixes directly.
 *
 * For odd x0 < 2^B write the parity word of x0 under T(x) = x/2, (3x+1)/2 as
 *     1^{k0} 0^{r0} 1^{k1} 0^{r1} 1^{k2} 0 ...
 * x0 is "exceptional" when the first B letters lie inside these five runs (k0+r0+k1+r1+k2 >= B).
 * For the other x0 the lemma uses the generic bounds  k0+k1+k2 <= B - 3  and
 * u <= B + (delta-1)(B-3) - 3 + 1e-8 B.  This program computes, over the exceptional x0,
 *     maxK = max (k0 + k1 + k2),
 *     maxU = max ( log2(x0 + 1) + (delta - 1)(k0 + k1 + k2) - r0 - r1 - 1 + 1e-8 B ).
 *
 * Method.  The first S parity bits of x0 determine x0 mod 2^S.  A depth-first walk over the prefixes
 * with at most five runs keeps the least residue rho, y = T^S(rho) and the number K of odd steps; the
 * children are rho and rho + 2^S, and T^S(rho + 2^S) = y + 3^K.  At depth B the residue is x0 itself;
 * its orbit is followed exactly to the end of the fifth run.  All arithmetic is exact in NL limbs of
 * 64 bits, and any carry out of the top limb aborts the run.
 *
 * Build:  cc -O2 -DNL=<limbs> -o g3_second g3_second.c -lm        (NL >= B/30 + 2 is ample)
 * Usage:  g3_second B [nproc id]      one shard; prints "B shard leaves maxK maxU"
 *         g3_second test              against direct enumeration of all odd x0 < 2^B, B = 6..20
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef NL
#define NL 4
#endif
typedef struct { uint64_t w[NL]; } big;
typedef unsigned __int128 u128;
#define DM1 (1.5849625007211563 - 1.0)

static int overflow = 0;
static inline big add(big x, big y) {
    big z; uint64_t carry = 0;
    for (int i = 0; i < NL; i++) { u128 t = (u128)x.w[i] + y.w[i] + carry; z.w[i] = (uint64_t)t; carry = (uint64_t)(t >> 64); }
    if (carry) overflow = 1;
    return z;
}
static inline big shr1(big x) {
    big z;
    for (int i = 0; i < NL - 1; i++) z.w[i] = (x.w[i] >> 1) | (x.w[i + 1] << 63);
    z.w[NL - 1] = x.w[NL - 1] >> 1; return z;
}
static inline big small(uint64_t v) { big z; memset(&z, 0, sizeof z); z.w[0] = v; return z; }
static inline big Tstep(big y) {
    if (y.w[0] & 1) return add(add(y, shr1(y)), small(1));     /* (3y+1)/2 = y + (y-1)/2 + 1 */
    return shr1(y);
}
static double log2_big(big x) {                                /* x >= 1 */
    int i = NL - 1;
    while (i > 0 && x.w[i] == 0) i--;
    if (i == 0) return log2((double)x.w[0]);
    return log2((double)x.w[i] * 18446744073709551616.0 + (double)x.w[i - 1]) + 64.0 * (i - 1);
}

static big *pow3;
static int B, NPROC = 1, SHARD = 0;
static const int SPLIT = 20;
static uint64_t leaves = 0, split_index = 0;
static int maxK = 0;
static double maxU = -1e300;

static void leaf(big rho, big y, int K, int last, int runs) {
    int ones = K, zeros = B - K, guard = 0;
    leaves++;
    for (;;) {
        int b = (int)(y.w[0] & 1);
        if (b != last) { runs++; if (runs > 5) break; }
        if (b) ones++; else zeros++;
        y = Tstep(y);
        last = b;
        if (++guard > 64 * NL) { fprintf(stderr, "guard\n"); exit(3); }
    }
    double u = log2_big(add(rho, small(1))) + DM1 * ones - zeros - 1.0 + 1e-8 * B;
    if (ones > maxK) maxK = ones;
    if (u > maxU) maxU = u;
}

static void walk(int S, big rho, big y, int K, int last, int runs) {
    if (S == B) { leaf(rho, y, K, last, runs); return; }
    if (S == SPLIT && NPROC > 1) { if ((split_index++ % (uint64_t)NPROC) != (uint64_t)SHARD) return; }
    for (int b = 0; b < 2; b++) {
        int nr = runs + (b != last);
        if (nr > 5) continue;
        big cur = y, r2 = rho;
        if ((int)(y.w[0] & 1) != b) { cur = add(y, pow3[K]); r2.w[S / 64] |= (uint64_t)1 << (S % 64); }
        walk(S + 1, r2, Tstep(cur), K + b, b, nr);
    }
}

int main(int argc, char **argv) {
    int np = 64 * NL;
    pow3 = malloc((size_t)np * sizeof(big));
    pow3[0] = small(1);
    int valid = np;
    for (int i = 1; i < np; i++) {
        overflow = 0;
        pow3[i] = add(pow3[i - 1], add(pow3[i - 1], pow3[i - 1]));
        if (overflow) { valid = i; break; }
    }
    overflow = 0;
    if (argc == 2 && !strcmp(argv[1], "test")) {
        int bad = 0;
        for (int b = 6; b <= 20; b++) {
            B = b; leaves = 0; maxK = 0; maxU = -1e300; NPROC = 1;
            walk(1, small(1), small(2), 1, 1, 1);
            int dK = 0, gen_ok = 1; double dU = -1e300; uint64_t cnt = 0;
            for (uint64_t x0 = 1; x0 < ((uint64_t)1 << b); x0 += 2) {
                u128 x = x0; int k[3], r[3];
                for (int i = 0; i < 3; i++) {
                    k[i] = 0; while (x & 1) { x = (3 * x + 1) / 2; k[i]++; }
                    r[i] = 0; while (!(x & 1)) { x /= 2; r[i]++; }
                }
                int ks = k[0] + k[1] + k[2];
                double u = log2((double)x0 + 1.0) + DM1 * ks - r[0] - r[1] - 1.0 + 1e-8 * b;
                if (k[0] + r[0] + k[1] + r[1] + k[2] >= b) { cnt++; if (ks > dK) dK = ks; if (u > dU) dU = u; }
                else if (ks > b - 3 || u > b + DM1 * (b - 3) - 3.0 + 1e-8 * b + 1e-9) gen_ok = 0;
            }
            int ok = cnt == leaves && dK == maxK && fabs(dU - maxU) < 1e-9 && gen_ok && !overflow;
            if (!ok) { bad++; printf("MISMATCH B=%d: walk %llu %d %.9f, direct %llu %d %.9f, generic %d\n", b,
                                     (unsigned long long)leaves, maxK, maxU, (unsigned long long)cnt, dK, dU, gen_ok); }
            if (ok && (b == 12 || b == 20)) printf("B=%d: %llu exceptional, maxK %d, maxU %.9f; generic bounds hold  ok\n", b,
                                                  (unsigned long long)leaves, maxK, maxU);
        }
        printf(bad ? "TEST FAILED\n" : "test passed: B = 6..20 agree with direct enumeration\n");
        return bad != 0;
    }
    if (argc < 2) { fprintf(stderr, "usage: g3_second B [nproc id] | test\n"); return 2; }
    B = atoi(argv[1]);
    if (argc >= 4) { NPROC = atoi(argv[2]); SHARD = atoi(argv[3]); }
    if (B <= SPLIT || B >= valid || B > 30 * (NL - 2))        /* powers 3^K are needed for K <= B only */ { fprintf(stderr, "B out of range for NL=%d\n", NL); return 2; }
    walk(1, small(1), small(2), 1, 1, 1);
    if (overflow) { fprintf(stderr, "overflow: rebuild with a larger NL\n"); return 4; }
    printf("%d %d %llu %d %.12f\n", B, SHARD, (unsigned long long)leaves, maxK, maxU);
    return 0;
}
