// Enumerate primitive necklaces of length t (bit p = parity at step p), all a with 3^a<2^t (or only a=A if given).
// Output: t a cmin cmax_min? -> we output t a cmin (smallest odd-start c over rotations), plus canonical word.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int argc,char**argv){
  int t=atoi(argv[1]); int A = argc>2?atoi(argv[2]):-1;
  uint64_t mask=(t==64)?~0ULL:((1ULL<<t)-1);
  unsigned __int128 p3[64]; p3[0]=1; for(int i=1;i<64;i++) p3[i]=p3[i-1]*3;
  for(uint64_t w=1; w<=mask; w++){
    int a=__builtin_popcountll(w);
    if(A>=0 && a!=A) continue;
    if(p3[a] >= ((unsigned __int128)1<<t)) continue;
    // canonical: w is minimal rotation; primitive: no rotation equals w except 0
    int ok=1; uint64_t r=w;
    for(int s=1;s<t;s++){ r=((r>>1)|((r&1)<<(t-1)))&mask; if(r<w){ok=0;break;} if(r==w){ok=0;break;} }
    if(!ok) continue;
    // c for each odd-start rotation; rotation by s: word u where u bit p = w bit (p+s mod t)
    unsigned long long cs[64]; int nc=0;
    r=w;
    for(int s=0;s<t;s++){
      if(r&1){
        unsigned __int128 c=0; int k=0;
        for(int p=t-1;p>=0;p--) if((r>>p)&1){ c+= p3[k]<<p; k++; }
        cs[nc++]=(unsigned long long)c;
      }
      r=((r>>1)|((r&1)<<(t-1)))&mask;
    }
    printf("%d %d %llu",t,a,(unsigned long long)w); for(int i=0;i<nc;i++) printf(" %llu",cs[i]); printf("\n");
  }
  return 0;
}
