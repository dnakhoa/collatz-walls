/*
 * kl_exact_cert.c -- exact integer verification of a feasible vector for the
 * Krasikov-Lagarias program L_k^{NT}(lambda), for levels too large for the
 * pure-Python check in kl_scale_lab.py.
 *
 * Input: a dump written by kl_scale (8-byte lambda, then 3^(k-1) doubles) or
 * by kl_scale32 (8-byte lambda, then 3^(k-1) floats), and three integers
 * W1, W2, W3 with
 *
 *     W1 / 2^62 <= lambda^-2,
 *     W2 / 2^62 <= lambda^(alpha-2),
 *     W3 / 2^62 <= lambda^(alpha-1),        alpha = log2(3),
 *
 * supplied by the caller (kl_asymptotics_lab.py derives them by interval
 * arithmetic on exact rationals and cross-checks them against 70-digit
 * decimals).  This program does not compute any weight itself.
 *
 * What is checked.  Each stored value is multiplied by a power of two (exact
 * in binary floating point) and truncated to an integer C[m] with
 * 0 < C[m] < 2^62.  Then for every residue m = 2 (mod 3) modulo 3^k:
 *
 *   m = 2 (mod 9):  C[m] 2^62 <= W1 C[4m] + W2 min_j C[(4m-2)/3 + j 3^(k-1)]
 *   m = 5 (mod 9):  C[m] 2^62 <= W1 C[4m]
 *   m = 8 (mod 9):  C[m] 2^62 <= W3 min_j C[(2m-1)/3 + j 3^(k-1)] + W1 C[4m]
 *
 * in unsigned 128-bit integer arithmetic (every product is below 2^125, every
 * sum below 2^126).  Because the weights are lower bounds and the program is
 * homogeneous in c, zero violations proves that the integer vector C is a
 * positive feasible point of L_k^{NT}(lambda) for the real number lambda.
 *
 * Residues are handled directly from their definition with the % operator:
 * m, 4m mod 3^k, (4m-2)/3 mod 3^(k-1), (2m-1)/3 mod 3^(k-1), and the index of
 * a residue r = 2 (mod 3) is (r-2)/3.  None of the stride arithmetic of
 * kl_scale.c is reused.
 *
 * Build:  cc -O2 -o kl_exact_cert kl_exact_cert.c
 * Usage:  ./kl_exact_cert k dump_path W1 W2 W3 [f32=0]
 * Exit status 0 iff there are zero violations.
 */
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef unsigned __int128 u128;

static uint64_t parse_u64(const char *s) {
    char *end = NULL;
    uint64_t v = strtoull(s, &end, 10);
    if (!end || *end != '\0') {
        fprintf(stderr, "bad integer: %s\n", s);
        exit(2);
    }
    return v;
}

int main(int argc, char **argv) {
    if (argc < 6) {
        fprintf(stderr, "usage: %s k dump_path W1 W2 W3 [f32]\n", argv[0]);
        return 2;
    }
    const int k = atoi(argv[1]);
    const uint64_t W1 = parse_u64(argv[3]);
    const uint64_t W2 = parse_u64(argv[4]);
    const uint64_t W3 = parse_u64(argv[5]);
    const int f32 = argc > 6 ? atoi(argv[6]) : 0;
    if (k < 3 || k > 21) {
        fprintf(stderr, "k must be in [3, 21]\n");
        return 2;
    }
    const uint64_t LIM62 = (uint64_t)1 << 62, LIM63 = (uint64_t)1 << 63;
    if (W1 == 0 || W2 == 0 || W3 == 0 || W1 >= LIM63 || W2 >= LIM63 || W3 >= LIM63) {
        fprintf(stderr, "weights must be in (0, 2^63)\n");
        return 2;
    }

    uint64_t mod = 1;
    for (int j = 0; j < k; j++) mod *= 3;
    const uint64_t prev = mod / 3; /* 3^(k-1) = number of residues 2 mod 3 */
    const uint64_t N = prev;

    FILE *fp = fopen(argv[2], "rb");
    if (!fp) {
        perror("dump");
        return 2;
    }
    double lam = 0.0;
    if (fread(&lam, sizeof lam, 1, fp) != 1) {
        fprintf(stderr, "short read (lambda)\n");
        return 2;
    }
    uint64_t lam_bits;
    memcpy(&lam_bits, &lam, sizeof lam_bits);

    /* ---- load and convert to integers ---- */
    const size_t esz = f32 ? sizeof(float) : sizeof(double);
    void *raw = malloc(N * esz);
    if (!raw) {
        fprintf(stderr, "out of memory\n");
        return 2;
    }
    if (fread(raw, esz, N, fp) != N) {
        fprintf(stderr, "short read (vector)\n");
        return 2;
    }
    if (fgetc(fp) != EOF) {
        fprintf(stderr, "dump is longer than 3^(k-1) entries\n");
        return 2;
    }
    fclose(fp);

    double vmax = 0.0, vmin = INFINITY;
    for (uint64_t i = 0; i < N; i++) {
        const double v = f32 ? (double)((float *)raw)[i] : ((double *)raw)[i];
        if (!(v > 0.0) || !isfinite(v)) {
            fprintf(stderr, "entry %" PRIu64 " is not a positive finite number\n", i);
            return 2;
        }
        if (v > vmax) vmax = v;
        if (v < vmin) vmin = v;
    }
    /* largest power of two s with vmax * 2^s < 2^62 */
    int e = 0;
    (void)frexp(vmax, &e); /* vmax = f * 2^e with f in [0.5, 1) */
    const int shift = 62 - e;

    /*
     * Doubles are converted in place (a double and a uint64 have the same
     * width).  Floats stay as they are and are converted on the fly, which
     * keeps memory at 4 bytes per entry for level 20; that conversion is
     * exact, since a float has 24 significant bits and shift leaves at least
     * 2^62 / (Cmax/Cmin) / 2^24 > 1 as the weight of its last bit.
     */
    uint64_t *C64 = NULL;
    const float *F = NULL;
    if (!f32) {
        C64 = (uint64_t *)raw;
        double *D = (double *)raw;
        for (uint64_t i = 0; i < N; i++) {
            const double scaled = ldexp(D[i], shift); /* exact: power of two */
            const uint64_t c = (uint64_t)scaled;      /* truncation */
            C64[i] = c;
        }
    } else {
        F = (const float *)raw;
    }
#define CVAL(i) (f32 ? (uint64_t)ldexp((double)F[(i)], shift) : C64[(i)])

    uint64_t cmin = UINT64_MAX, cmax = 0, fnv = 1469598103934665603ULL;
    for (uint64_t i = 0; i < N; i++) {
        const uint64_t c = CVAL(i);
        if (c == 0 || c >= LIM62) {
            fprintf(stderr, "integer entry %" PRIu64 " out of range (0, 2^62)\n", i);
            return 2;
        }
        if (c < cmin) cmin = c;
        if (c > cmax) cmax = c;
        fnv = (fnv ^ c) * 1099511628211ULL;
    }

    /* ---- the check ---- */
    uint64_t rows[3] = {0, 0, 0}, violations = 0;
    long double min_slack = INFINITY; /* informational only */
    uint64_t arg_min = 0;
    for (uint64_t m = 2; m < mod; m += 3) {
        const uint64_t im = (m - 2) / 3;
        const uint64_t m4 = (4 * m) % mod;
        if (m4 % 3 != 2) {
            fprintf(stderr, "internal: 4m not 2 mod 3\n");
            return 2;
        }
        const uint64_t cm = CVAL(im);
        u128 rhs = (u128)W1 * CVAL((m4 - 2) / 3);
        const unsigned r9 = (unsigned)(m % 9);
        if (r9 == 2 || r9 == 8) {
            const uint64_t num = r9 == 2 ? 4 * m - 2 : 2 * m - 1;
            if (num % 3 != 0) {
                fprintf(stderr, "internal: numerator not divisible by 3\n");
                return 2;
            }
            const uint64_t u = (num / 3) % prev;
            if (u % 3 != 2) {
                fprintf(stderr, "internal: side residue not 2 mod 3\n");
                return 2;
            }
            uint64_t best = UINT64_MAX;
            for (unsigned j = 0; j < 3; j++) {
                const uint64_t lift = u + (uint64_t)j * prev; /* < 3^k */
                const uint64_t v = CVAL((lift - 2) / 3);
                if (v < best) best = v;
            }
            rhs += (u128)(r9 == 2 ? W2 : W3) * best;
            rows[r9 == 2 ? 0 : 2]++;
        } else if (r9 == 5) {
            rows[1]++;
        } else {
            fprintf(stderr, "internal: residue class\n");
            return 2;
        }
        const u128 lhs = (u128)cm << 62;
        if (lhs > rhs) violations++;
        const long double slack = (long double)rhs / (long double)lhs;
        if (slack < min_slack) {
            min_slack = slack;
            arg_min = m;
        }
    }

    printf("EXACT k=%d rows=%" PRIu64 " rows2=%" PRIu64 " rows5=%" PRIu64 " rows8=%" PRIu64
           " f32=%d lam=%.17g lam_bits=%016" PRIx64 " shift=%d Cmin=%" PRIu64 " Cmax=%" PRIu64
           " ratio=%.7f fnv=%016" PRIx64 " violations=%" PRIu64 " min_slack_minus_1=%.6Le argmin=%" PRIu64 "\n",
           k, rows[0] + rows[1] + rows[2], rows[0], rows[1], rows[2], f32, lam, lam_bits, shift,
           cmin, cmax, (double)cmax / (double)cmin, fnv, violations, min_slack - 1.0L, arg_min);
    free(raw);
    return violations == 0 ? 0 : 1;
}
