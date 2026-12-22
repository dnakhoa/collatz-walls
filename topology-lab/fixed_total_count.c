/* Words with a fixed length and a fixed total valuation, counted by residue class.
 *
 * For words w = (w_1, ..., w_n) of positive integers with w_1 + ... + w_n = A put
 *     B(w) = sum_i 3^(i-1) 2^(A - (w_1 + ... + w_i)).
 * B(w) is never divisible by 3, and for an odd a prime to 3 the words with B(w) = 2^A a mod 3^n
 * are exactly the odd integers whose Syracuse orbit reaches a after n steps with total valuation A
 * (ledger Section 36, Lemma 36.1; checked in fixed_total_check.py).  Multiplication by 2^A permutes
 * the unit classes, so the smallest count over unit classes of B is the smallest count over targets.
 *
 * The program enumerates all C(A-1, n-1) words, counts them by B(w) mod 3^n, and prints the smallest,
 * the mean and the largest count over the 2 * 3^(n-1) unit classes, and the number of empty classes.
 * A sanity check only: the theorem it illustrates holds from an astronomically large depth on.
 *
 * Build: cc -O3 -o fixed_total_count fixed_total_count.c
 * Usage: ./fixed_total_count n [shift=0]        (total A = 2n + shift)
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static int n, A;
static uint64_t M;            /* 3^n */
static uint64_t p2[256];      /* 2^e mod 3^n */
static uint64_t p3[64];       /* 3^i */
static uint64_t tp[24][256];  /* 3^i 2^e mod 3^n */
static uint8_t *cnt;
static uint64_t leaves, saturated;

/* i letters chosen, partial sum s, acc = sum of the first i terms mod M */
static void rec(int i, int s, uint64_t acc) {
    if (i == n - 1) {                       /* last letter is forced: w_n = A - s, term 3^(n-1) */
        uint64_t b = acc + p3[n - 1];
        if (b >= M) b -= M;
        if (cnt[b] == 255) saturated++; else cnt[b]++;
        leaves++;
        return;
    }
    int rest = n - i - 1;                   /* letters still to choose after this one */
    for (int x = 1; s + x + rest <= A; x++) {
        uint64_t b = acc + tp[i][A - s - x];
        if (b >= M) b -= M;
        rec(i + 1, s + x, b);
    }
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s n [shift]\n", argv[0]); return 2; }
    n = atoi(argv[1]);
    A = 2 * n + (argc > 2 ? atoi(argv[2]) : 0);
    if (n < 2 || n > 21 || A < n || A > 250) { fprintf(stderr, "out of range\n"); return 2; }
    M = 1; for (int i = 0; i < n; i++) { p3[i] = M; M *= 3; }
    p3[n] = M;
    p2[0] = 1; for (int e = 1; e <= A; e++) p2[e] = (p2[e - 1] * 2) % M;
    for (int i = 0; i < n; i++) for (int e = 0; e <= A; e++) tp[i][e] = (p3[i] * p2[e]) % M;
    cnt = calloc(M, 1);
    if (!cnt) { fprintf(stderr, "no memory\n"); return 1; }
    rec(0, 0, 0);
    uint64_t mn = 255, mx = 0, zeros = 0, units = 0, total = 0, nonunit = 0;
    for (uint64_t b = 0; b < M; b++) {
        if (b % 3 == 0) { nonunit += cnt[b]; continue; }
        units++; total += cnt[b];
        if (cnt[b] < mn) mn = cnt[b];
        if (cnt[b] > mx) mx = cnt[b];
        if (cnt[b] == 0) zeros++;
    }
    double mean = (double)leaves / (double)units;
    printf("n=%d A=%d words=%llu units=%llu mean=%.3f min=%llu max=%llu empty=%llu min/mean=%.4f "
           "nonunit=%llu saturated=%llu sum_ok=%d\n",
           n, A, (unsigned long long)leaves, (unsigned long long)units, mean,
           (unsigned long long)mn, (unsigned long long)mx, (unsigned long long)zeros,
           (double)mn / mean, (unsigned long long)nonunit, (unsigned long long)saturated,
           (int)(total + saturated == leaves));
    return 0;
}
