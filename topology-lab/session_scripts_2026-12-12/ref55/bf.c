// brute force cycles of U_d and rho (distinct-orbit-size) histogram
// usage: bf dlo dhi Xmult Bmult [list of d via stdin if dlo==0]
// for each d (odd, prime to 3) in [dlo,dhi): starts odd j<=max(Xmult*dmax?,..)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef uint64_t u64;
static u64 *K; static int32_t *V; static u64 HM; static u64 used;
static inline u64 h(u64 x){x^=x>>33;x*=0xff51afd7ed558ccdULL;x^=x>>33;return x;}
static int32_t* get(u64 x,int ins){u64 i=h(x)&HM;while(K[i]){if(K[i]==x)return &V[i];i=(i+1)&HM;}if(!ins)return NULL;K[i]=x;V[i]=-1;used++;return &V[i];}
static long gcd(long a,long b){while(b){long t=a%b;a=b;b=t;}return a;}
#define PMAX 2000000
static u64 path[PMAX];
int main(int argc,char**argv){
  long dlo=atol(argv[1]),dhi=atol(argv[2]); long X=atol(argv[3]); long Bm=atol(argv[4]); int RC=atoi(argv[5]); int lg=atoi(argv[6]);
  // X absolute start bound for cycles; S starts odd j<=Bm*d
  HM=(1ULL<<lg)-1; K=calloc(HM+1,8); V=malloc((HM+1)*4);
  long *hist=malloc(sizeof(long)*(RC+2));
  for(long d=dlo; d<dhi; d++){
    if(d%2==0||d%3==0) continue;
    memset(K,0,(HM+1)*8); used=0; memset(hist,0,sizeof(long)*(RC+2));
    long B=Bm*d; long J= X>B?X:B;
    for(long j=1;j<=J;j+=2){
      if(gcd(j,d)!=1) continue;
      // walk
      long L=0; u64 x=j; int32_t *v;
      int32_t *pv=get(x,0);
      if(!pv){
        while(1){
          v=get(x,1);
          if(*v>=0){ // known
            int32_t r=*v; for(long i=L-1;i>=0;i--){ r++; *get(path[i],0)=r; } break; }
          if(*v==-2){ // in current path -> cycle
            long m; for(m=0;m<L;m++) if(path[m]==x) break;
            long c=L-m; int odd=0; u64 mn=x;
            for(long i=m;i<L;i++){ if(path[i]&1) odd++; if(path[i]<mn) mn=path[i]; *get(path[i],0)=(int32_t)c; }
            for(long i=m-1;i>=0;i--) *get(path[i],0)=(int32_t)(c+(m-i));
            printf("C %ld %ld %d %llu %d\n",d,c,odd,(unsigned long long)mn, j<=X?1:0);
            break; }
          *v=-2; if(L>=PMAX){fprintf(stderr,"path overflow\n");exit(1);} path[L++]=x;
          if(x&1){ __uint128_t y=(__uint128_t)3*x+d; y>>=1; if(y>>62){fprintf(stderr,"overflow d=%ld j=%ld\n",d,j);exit(1);} x=(u64)y; }
          else x>>=1;
        }
        if(used*10>(HM+1)*7){fprintf(stderr,"table full d=%ld\n",d);exit(1);}
      }
      if(j<=B){ int32_t r=*get((u64)j,0); if(r>RC) r=RC+1; hist[r]++; }
    }
    printf("R %ld",d); for(int r=0;r<=RC+1;r++) printf(" %ld",hist[r]); printf("\n");
    fflush(stdout);
  }
  return 0;
}
