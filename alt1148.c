/* Adversarial second implementation for Erdos #1148 census.
 * Per-n enumeration (no bitsets, no dmax sieve): for each n<=X with
 * r=n-floor(sqrt n)^2 = 2 (mod 4), factorise m_j by trial division
 * with sieved primes, compute dmax(m_j) from its divisors, and
 * apply the shift criterion j=1,3,...,15, then witness search
 * j=17,19,...,255.  Prints stage counts and the same FNV-1a64
 * witness hash as census1148.c, for direct comparison at X=10^8.
 * Usage: alt1148 X
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef unsigned long long u64;
static int *primes,nprimes;
static u64 isqrt_u64(u64 n){u64 k=(u64)sqrt((double)n);
  while((k+1)*(k+1)<=n)k++;while(k*k>n)k--;return k;}
static u64 dmax_trial(u64 m){
  u64 pf[64];int ex[64];int c=0,rem=(int)m;
  for(int i=0;i<nprimes && (u64)primes[i]*(u64)primes[i]<=(u64)rem;i++){
    int p=primes[i];
    if(rem%p==0){int e=0;while(rem%p==0){rem/=p;e++;}pf[c]=p;ex[c]=e;c++;}
  }
  if(rem>1){pf[c]=rem;ex[c]=1;c++;}
  u64 best=1,s=isqrt_u64(m);
  /* enumerate divisors iteratively */
  u64 divs[4096];int nd=1;divs[0]=1;
  for(int i=0;i<c;i++){
    int cur=nd;u64 v=1;
    for(int e=1;e<=ex[i];e++){v*=pf[i];
      for(int t=0;t<cur;t++)divs[nd++]=divs[t]*v;}
  }
  for(int i=0;i<nd;i++)if(divs[i]<=s && divs[i]>best)best=divs[i];
  return best;
}
static u64 fnv_mix(u64 h,u64 v){
  for(int i=0;i<8;i++){h^=(v>>(8*i))&0xff;h*=1099511628211ULL;}return h;}
int main(int argc,char**argv){
  if(argc!=2){fprintf(stderr,"usage: alt1148 X\n");return 2;}
  u64 X=strtoull(argv[1],NULL,10);
  int LIM=2000000;
  char*comp=calloc(LIM+1,1);primes=malloc(200000*sizeof(int));
  for(int i=2;i<=LIM;i++)if(!comp[i]){primes[nprimes++]=i;
    if((long long)i*i<=LIM)for(int j=i*i;j<=LIM;j+=i)comp[j]=1;}
  static const int shifts[8]={1,3,5,7,9,11,13,15};
  u64 cnt_r=0,surv[8]={0},cand=0,nexc=0,largest=0,fallback=0;
  u64 witj[256]={0};u64 whash=1469598103934665603ULL;
  for(u64 n=1;n<=X;n++){
    u64 k=isqrt_u64(n),r=n-k*k;
    if(n<4 || r%4!=2){
      if(n<4){ /* direct: 1=1,2,3 exceptions checked in verify.py */ }
      continue;
    }
    if(k<317)continue; /* direct strip handled by census/verify */
    cnt_r++;
    int ok=1;
    for(int s=0;s<8;s++){
      int j=shifts[s];
      u64 mj=r+2*k*(u64)j-(u64)j*j;
      if(dmax_trial(mj)>=(u64)(j+2)){ok=0;break;}
      surv[s]++;
    }
    if(!ok)continue;
    cand++;
    int found=0;u64 wx=0,wy=0,wz=0;int fj=0;
    for(int j=17;j<=255 && k>=2*(u64)j+2;j+=2){
      u64 mj=r+2*k*(u64)j-(u64)j*j;
      u64 d=dmax_trial(mj);
      if(d>=(u64)(j+2)){u64 u=d,v=mj/u;wx=k-(u64)j;wy=(u+v)/2;wz=(v-u)/2;fj=j;found=1;break;}
    }
    if(!found){fallback++;nexc++;largest=n;printf("UNWITNESSED %llu\n",n);}
    else{witj[fj]++;whash=fnv_mix(whash,n);whash=fnv_mix(whash,wx);
         whash=fnv_mix(whash,wy);whash=fnv_mix(whash,wz);}
  }
  printf("alt counts r=%llu j1=%llu j3=%llu j5=%llu j7=%llu j9=%llu j11=%llu "
         "j13=%llu j15=%llu candidates=%llu unwitnessed=%llu\n",
         cnt_r,surv[0],surv[1],surv[2],surv[3],surv[4],surv[5],surv[6],surv[7],
         cand,fallback);
  printf("alt witness_j:");
  for(int j=0;j<256;j++)if(witj[j])printf(" %d:%llu",j,witj[j]);
  printf("\nalt witness_fnv1a64=%016llx\n",whash);
  (void)nexc;(void)largest;
  return 0;
}
