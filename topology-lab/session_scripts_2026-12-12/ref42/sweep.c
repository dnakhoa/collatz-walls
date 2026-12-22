#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef unsigned __int128 u128;
typedef unsigned long long u64;
static int K; static int amin[4000]; static u128 p3[200];
static long long hist[4000]; static long long total=0, two=0;
static u64 topn[64]; static int topt[64]; static int ntop=0;
static int THR;
static void finish(u64 r, u128 y, int a){
  int t=K; total++; if(r%3==2) two++;
  while(1){ t++; if(y&1){ y=(3*y+1)>>1; a++; } else y>>=1;
    if(a<amin[t]) break; if(y>((u128)1<<120)){fprintf(stderr,"overflow\n");exit(1);} }
  hist[t]++;
  if(t>=THR && ntop<64){ topn[ntop]=r; topt[ntop]=t; ntop++; }
}
static void dfs(u64 r, u128 y, int a, int k){
  if(k==K){ finish(r,y,a); return; }
  for(int b=0;b<2;b++){
    u128 yy = b? y+p3[a] : y; u64 rr = b? r+((u64)1<<k) : r; int aa=a;
    if(yy&1){ yy=(3*yy+1)>>1; aa++; } else yy>>=1;
    if(aa>=amin[k+1]) dfs(rr,yy,aa,k+1);
  }
}
int main(int argc,char**argv){
  K=atoi(argv[1]); THR=atoi(argv[2]);
  // amin via exact compare using long double logs is risky; do integer-free: a*log2(3)>t, verified separately in python
  for(int t=0;t<4000;t++){ int a=0; while((long double)a*1.5849625007211561814537389439478165L <= (long double)t) a++; amin[t]=a; }
  p3[0]=1; for(int i=1;i<120;i++) p3[i]=p3[i-1]*3;
  // start: r=0 at k=0 (0 dies at step 1; residue 1 handled by dfs)
  dfs(0,0,0,0);
  printf("K %d total %lld two_mod3 %lld\n",K,total,two);
  printf("hist");
  for(int t=0;t<4000;t++) if(hist[t]) printf(" %d:%lld",t,hist[t]);
  printf("\ntop");
  for(int i=0;i<ntop;i++) printf(" %llu:%d",topn[i],topt[i]);
  printf("\n");
  // print amin checksum
  long long cs=0; for(int t=0;t<1200;t++) cs+= (long long)amin[t]*(t+1); printf("amincs %lld\n",cs);
}
