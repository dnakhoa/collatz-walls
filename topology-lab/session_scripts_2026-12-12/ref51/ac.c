#include <stdio.h>
#include <stdlib.h>
#include <string.h>
// usage: ac K mode(1: 3x+1, -1: 3x-1) TMAX
// prints: line "A t count" for t=1..TMAX ; line "S s count" stopping time hist (3x+1 only)
int main(int argc,char**argv){
  int K=atoi(argv[1]); int add=atoi(argv[2]); int TMAX=atoi(argv[3]);
  unsigned long long N=1ULL<<K;
  long long *A=calloc(TMAX+2,sizeof(long long));
  long long *S=calloc(100000,sizeof(long long));
  long long unfinished=0;
  for(unsigned long long n=2;n<N;n++){
    unsigned __int128 y=n; int t=0;
    if(add==1){
      // until reach 1
      while(y!=1){
        y = (y&1)? (3*y+1)>>1 : y>>1; t++;
        if(n>=3 && t<=TMAX && y>n) A[t]++;
        if(t>90000){fprintf(stderr,"long %llu\n",n);exit(1);}
      }
      S[t]++;
    } else {
      for(t=1;t<=TMAX;t++){
        y = (y&1)? (3*y-1)>>1 : y>>1;
        if(n>=3 && y>n) A[t]++;
      }
    }
  }
  for(int t=1;t<=TMAX;t++) printf("A %d %lld\n",t,A[t]);
  if(add==1) for(int s=0;s<100000;s++) if(S[s]) printf("S %d %lld\n",s,S[s]);
  return 0;
}
