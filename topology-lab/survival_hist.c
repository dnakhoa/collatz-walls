/*
 * survival_hist.c -- Stage 23, Method 3.  Histogram of the coefficient stopping time
 * sigma_c(n) = min{t : 2^t > 3^{a_t(n)}} over all odd n < 2^BMAX, by bit-length of n.
 * Output lines "bits sigma_c count" (survival_hist_36.txt is the BMAX=36 run).
 * global_carry_attempt_lab.py compares the tail counts with the 2-adic Haar measure of S_T.
 *
 * Compile: cc -O3 -Wall -DBMAX=36 topology-lab/survival_hist.c -o survival_hist
 * Run:     ./survival_hist > survival_hist_36.txt      (BMAX=30: 5 s; BMAX=36: 6 min)
 */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#ifndef BMAX
#define BMAX 30
#endif
#define SMAX 1024
typedef unsigned __int128 u128;
static uint64_t hist[BMAX+1][SMAX];
static int tmin[SMAX];   // least t with 2^t > 3^a
int main(void){
    // 3^a < 2^t  <=> t > a*log2(3); compute exactly with big-ish arithmetic via long double guard + exact check up to a<=80, beyond use 128-bit pairs
    // exact: maintain p3 as array of 64-bit limbs
    static uint64_t p3[32]; int n3=1; p3[0]=1; int t=0;
    for(int a=0;a<SMAX;a++){
        // bit length of 3^a = L  => 2^(L-1) <= 3^a < 2^L ; least t with 2^t>3^a is L (3^a is never a power of 2 for a>=1; a=0: 3^0=1, 2^t>1 => t=1 = L)
        int top=n3-1; int L=top*64 + (64-__builtin_clzll(p3[top]));
        tmin[a]=L; (void)t;
        unsigned __int128 c=0; for(int i=0;i<n3;i++){ c+= (u128)p3[i]*3; p3[i]=(uint64_t)c; c>>=64; } if(c){p3[n3++]=(uint64_t)c;}
        if(n3>=31) { for(int b=a+1;b<SMAX;b++) tmin[b]=1<<30; break; }
    }
    for(uint64_t n=1;n<(1ULL<<BMAX);n+=2){
        u128 x=n; int a=0,tt=0;
        for(;;){
            if(x&1){ if(x>>125){fprintf(stderr,"overflow n=%llu\n",(unsigned long long)n);return 2;} x=(3*x+1)>>1; a++; }
            else x>>=1;
            tt++;
            if(tt>=tmin[a]) break;
            if(tt>=SMAX-1){fprintf(stderr,"cap n=%llu\n",(unsigned long long)n);return 3;}
        }
        hist[64-__builtin_clzll(n)][tt]++;
    }
    for(int b=1;b<=BMAX;b++) for(int s=0;s<SMAX;s++) if(hist[b][s]) printf("%d %d %llu\n",b,s,(unsigned long long)hist[b][s]);
    return 0;
}
