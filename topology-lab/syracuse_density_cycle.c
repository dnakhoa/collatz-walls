/*
 * Second implementation of V_n(a) = 3^n P(Syrac(Z/3^n) = a)   (ledger Section 31).
 *
 * Uses the one-cycle form of the recursion instead of the sum over g:
 *     phi(b) = 4b + 1 is a single cycle of length 3^n on Z/3^n,
 *     S_n(b) = V_n(b) + S_n(phi(b)) / 4,
 *     V_{n+1}((3b+1)/2) = (3/2) S_n(b),   V_{n+1}((3b+1)/4) = (3/4) S_n(b),   V_{n+1} = 0 on multiples of 3,
 * where b runs over Z/3^(n+1) and V_n(b) is read at b mod 3^n.
 * S is obtained by walking the cycle backwards; the first WARM steps only warm up the recursion
 * (the error decays by 4 per step).
 *
 * Output per level: mean over all residues, minimum over units with its residue (signed), and the
 * fraction of unit residues with V_n below each threshold.
 *
 * Build: cc -O2 -o /tmp/syracuse_density_cycle syracuse_density_cycle.c
 * Usage: /tmp/syracuse_density_cycle NMAX        (NMAX <= 18; level 18 needs about 3.2 GB)
 *        /tmp/syracuse_density_cycle NMAX unit   starts from the indicator of the units on Z/3 instead of 1:
 *            after n steps the array lives on Z/3^(n+1) and holds V_n^unit(a), the part of V_n(a) carried by
 *            paths whose last node is a unit; its minimum v_n satisfies v_(n+m) >= v_n v_m exactly
 *            (NMAX <= 17 in this mode).
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define WARM 64

static uint64_t inv_mod(uint64_t x, uint64_t mod) {            /* x^-1 mod 3^k by Newton iteration */
    uint64_t y = 1;                                            /* valid mod 3 when x = 1 or 4 ...  */
    while ((x * y) % 3 != 1) y++;
    for (int i = 0; i < 8; i++) {
        uint64_t t = (x % mod) * y % mod;                      /* y <- y (2 - x y)                 */
        t = (2 + mod - t) % mod;
        y = (unsigned __int128)y * t % mod;
    }
    return y;
}

int main(int argc, char **argv) {
    int nmax = argc > 1 ? atoi(argv[1]) : 14;
    int unit = argc > 2;
    if (nmax > 18 - unit) nmax = 18 - unit;
    static const double th[] = {0.3, 0.2, 0.15, 0.1, 0.08, 0.07, 0.06, 0.05, 0.04};
    const int nth = 9;
    uint64_t mod = 1;
    float *V = malloc(3 * sizeof(float));
    V[0] = 1.0f;
    if (unit) { V[0] = 0.0f; V[1] = 1.0f; V[2] = 1.0f; mod = 3; }
    for (int n = 1; n <= nmax; n++) {
        uint64_t newmod = mod * 3;
        float *W = calloc(newmod, sizeof(float));
        if (!W) { fprintf(stderr, "out of memory at level %d\n", n); return 1; }
        uint64_t i4 = inv_mod(4, newmod), i2 = inv_mod(2, newmod);
        uint64_t b = 0;
        double S = 0.0;
        /* walk the cycle backwards: b <- phi^-1(b) = (b - 1)/4 */
        for (uint64_t s = 0; s < newmod + WARM; s++) {
            S = (double)V[b % mod] + S / 4.0;
            if (s >= WARM) {
                uint64_t c = (3 * b + 1) % newmod;
                W[(unsigned __int128)c * i2 % newmod] = (float)(1.5 * S);
                W[(unsigned __int128)c * i4 % newmod] = (float)(0.75 * S);
            }
            b = (unsigned __int128)((b + newmod - 1) % newmod) * i4 % newmod;
        }
        free(V);
        V = W;
        mod = newmod;
        double sum = 0.0, mn = 1e300;
        uint64_t arg = 0, cnt[9] = {0}, units = 0;
        for (uint64_t a = 0; a < mod; a++) {
            double v = V[a];
            sum += v;
            if (a % 3 == 0) continue;
            units++;
            if (v < mn) { mn = v; arg = a; }
            for (int t = 0; t < nth; t++) if (v < th[t]) cnt[t]++;
        }
        long long sarg = arg <= mod / 2 ? (long long)arg : (long long)arg - (long long)mod;
        printf("%3d  mean=%.6f  min=%.6f  argmin=%lld  tails:", n, sum / (double)mod, mn, sarg);
        for (int t = 0; t < nth; t++) printf(" %.2e", (double)cnt[t] / (double)units);
        printf("\n");
        fflush(stdout);
    }
    return 0;
}
