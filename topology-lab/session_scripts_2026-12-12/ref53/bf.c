// brute force primitive cycles of U_d on positive integers prime to d
// usage: bf DMIN DMAX MULT FLOOR  -> starts up to max(FLOOR, MULT*d)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned __int128 u128;
typedef unsigned long long u64;
static int gcd(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}
#define LIM (1u<<25)
static unsigned short *vis; // stamp per d
#define HSZ (1<<22)
static u64 hkey[HSZ]; static int hval[HSZ]; static int hstamp[HSZ]; static int curstamp=0;
static u64 path[1<<22];
int main(int argc,char**argv){
  int dmin=atoi(argv[1]),dmax=atoi(argv[2]); long mult=atol(argv[3]), flo=atol(argv[4]);
  vis=calloc(LIM,sizeof(unsigned short));
  unsigned short st=0;
  for(int d=dmin; d<dmax; d+=2){
    if(d%3==0) continue;
    st++; if(st==0){memset(vis,0,LIM*2);st=1;}
    long B = mult*(long)d; if(B<flo)B=flo;
    for(long n0=1;n0<=B;n0++){
      if(gcd((int)(n0%d),d)!=1 && d>1) continue;
      if(n0<LIM && vis[n0]==st) continue;
      curstamp++; int len=0; u64 x=n0; int found=-1; int overflow=0;
      while(1){
        if(x<LIM && vis[x]==st) break;
        u64 h=(x*0x9E3779B97F4A7C15ULL)>>42; 
        while(hstamp[h]==curstamp && hkey[h]!=x) h=(h+1)&(HSZ-1);
        if(hstamp[h]==curstamp){found=hval[h];break;}
        hstamp[h]=curstamp;hkey[h]=x;hval[h]=len; path[len++]=x;
        if(len>=(1<<22)-1){overflow=1;break;}
        if(x&1){u128 y=((u128)3*x+d)/2; if(y>>62){overflow=1;break;} x=(u64)y;} else x>>=1;
      }
      if(overflow){printf("OVERFLOW d=%d n0=%ld\n",d,n0);}
      for(int i=0;i<len;i++) if(path[i]<LIM) vis[path[i]]=st;
      if(found>=0){
        int t=len-found,a=0; u64 mn=path[found],mx=path[found];
        for(int i=found;i<len;i++){if(path[i]&1)a++; if(path[i]<mn)mn=path[i]; if(path[i]>mx)mx=path[i];}
        printf("%d %d %d %llu %llu %ld\n",d,t,a,mn,mx,n0);
      }
    }
  }
  return 0;
}
