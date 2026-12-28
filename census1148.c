/* Exact census of exceptions to bounded representation (Erdos #1148):
 * n in [1,X] with no integers x,y,z such that n=x^2+y^2-z^2 and
 * max(x^2,y^2,z^2)<=n.  OEIS A393168 conjectures largest exception 6563.
 *
 * Method (proved in README): k=floor(sqrt n), r=n-k^2.
 * If r != 2 (mod 4) and n>=4, n is represented (x=k).
 * For r = 2 (mod 4) and odd shift j with k>=2j+2, put
 * m_j = n-(k-j)^2 = r+2kj-j^2 (odd).  Let dmax(m) be the largest
 * divisor of m that is <= sqrt(m).  Then n is represented with
 * x=k-j iff dmax(m_j) >= j+2 (witness u=dmax(m_j), v=m_j/u,
 * y=(u+v)/2, z=(v-u)/2; u+v<=2k by convexity and k>=2j+2).
 * Hence an exception passes dmax(m_j) < j+2 for every such odd j.
 * We AND bitsets of the passing condition for j=1,3,...,15 over
 * r=2+4i, then check each surviving candidate at j=17,19,...,255
 * and, if still unwitnessed, by the exact factor criterion over
 * all x (fallback; counted in the log).
 * Direct exact check for n<=100488 (closes the k=316 strip).
 *
 * Usage: census1148 X out_prefix
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>

typedef unsigned long long u64;
static uint16_t *dmax; /* dmax[m>>1] for odd m, 1 if prime or m=1 */
static u64 dmax_max;

static u64 isqrt_u64(u64 n){ u64 k=(u64)sqrt((double)n);
  while((k+1)*(k+1)<=n)k++; while(k*k>n)k--; return k; }

/* exact factor criterion: represented iff exists x<=k, u<=v, uv=n-x^2,
 * u=v (mod 2), u+v<=2k.  Trial-division factorisation; used for
 * n<=100488 and as fallback for unwitnessed candidates. */
struct wit_ctx{u64 m,k,u,v;};
static int enum_div(int idx,int c,u64*pf,int*ex,u64 cur,struct wit_ctx*ctx){
  if(idx==c){
    if(cur*cur>ctx->m)return 0;
    u64 v=ctx->m/cur;
    if(((cur^v)&1)==0 && cur+v<=2*ctx->k){ctx->u=cur;ctx->v=v;return 1;}
    return 0;
  }
  u64 val=cur;
  for(int e=0;e<=ex[idx];e++){
    if(enum_div(idx+1,c,pf,ex,val,ctx))return 1;
    val*=pf[idx];
  }
  return 0;
}
static int represented_exact(u64 n,u64 *wx,u64 *wy,u64 *wz){
  u64 k=isqrt_u64(n);
  for(u64 x=k+1;x-- >0;){
    u64 m=n-x*x;
    if(m==0){*wx=x;*wy=0;*wz=0;return 1;}
    u64 pf[64];int ex[64];int c=0;u64 rem=m;
    for(u64 q=2;q*q<=rem;q+=(q==2?1:2)){
      if(rem%q==0){int e=0;while(rem%q==0){rem/=q;e++;}pf[c]=q;ex[c]=e;c++;}
    }
    if(rem>1){pf[c]=rem;ex[c]=1;c++;}
    struct wit_ctx ctx={m,k,0,0};
    if(enum_div(0,c,pf,ex,1,&ctx)){
      *wx=x;*wy=(ctx.u+ctx.v)/2;*wz=(ctx.v-ctx.u)/2;return 1;
    }
  }
  return 0;
}

static void build_dmax(u64 M){
  dmax_max=M;
  dmax=malloc((M/2+2)*sizeof(uint16_t));
  if(!dmax){perror("malloc dmax");exit(2);}
  for(u64 i=0;i<M/2+2;i++)dmax[i]=1;
  u64 s=isqrt_u64(M);
  for(u64 d=3;d<=s;d+=2)
    for(u64 m=d*d;m<=M;m+=2*d) dmax[m>>1]=(uint16_t)d;
}

static u64 fnv_mix(u64 h,u64 v){
  for(int i=0;i<8;i++){h^=(v>>(8*i))&0xff;h*=1099511628211ULL;}
  return h;
}

int main(int argc,char**argv){
  if(argc!=3){fprintf(stderr,"usage: census1148 X out_prefix\n");return 2;}
  u64 X=strtoull(argv[1],NULL,10);
  const char*prefix=argv[2];
  clock_t t0=clock();
  char path[1024];
  snprintf(path,sizeof path,"%s_exceptions.txt",prefix);
  FILE*fexc=fopen(path,"w");
  if(!fexc){perror("fopen");return 2;}

  u64 nexc=0,largest=0;
  u64 direct=X<100488?X:100488;
  for(u64 n=1;n<=direct;n++){
    u64 k=isqrt_u64(n);
    if(n>=4 && (n-k*k)%4!=2)continue; /* represented, Thm 1 */
    u64 x,y,z;
    if(!represented_exact(n,&x,&y,&z)){
      fprintf(fexc,"%llu\n",n);nexc++;largest=n;
    }
  }
  printf("direct_upto=%llu exceptions=%llu largest=%llu\n",direct,nexc,largest);
  fflush(stdout);
  if(X<=100488){
    fclose(fexc);
    printf("total_exceptions=%llu largest=%llu X=%llu\n",nexc,largest,X);
    return 0;
  }

  u64 kmax=isqrt_u64(X-2);
  /* dmax up to max m_255 (or m_15 if kmax small) */
  u64 M=2*kmax+510*kmax; /* >= r+2k*255 */
  build_dmax(M);
  printf("kmax=%llu dmax_max=%llu sieve_cpu=%.1fs\n",kmax,M,
         (double)(clock()-t0)/CLOCKS_PER_SEC);
  fflush(stdout);

  /* bitsets A[jidx][cidx]: bit t set iff dmax(4t+c)<j+2, j=1..15 odd */
  static const int shifts[8]={1,3,5,7,9,11,13,15};
  u64 m15max=2*kmax+30*kmax;
  u64 tmax=m15max/4+2;
  u64 nwords_src=tmax/64+3;
  uint64_t *bits[8][2];
  for(int s=0;s<8;s++)for(int ci=0;ci<2;ci++){
    bits[s][ci]=calloc(nwords_src,sizeof(uint64_t));
    if(!bits[s][ci]){perror("calloc bits");return 2;}
  }
  for(u64 m=1;m<=m15max;m+=2){
    u64 d=dmax[m>>1];
    int ci=(m%4==3)?1:0;
    u64 t=(m-(ci?3:1))/4;
    for(int s=0;s<8;s++)
      if(d<(u64)(shifts[s]+2)) bits[s][ci][t>>6]|=1ULL<<(t&63);
  }

  u64 maxwords=kmax/128+3;
  uint64_t *words=malloc(maxwords*sizeof(uint64_t));
  int *widx=malloc(maxwords*sizeof(int));
  if(!words||!widx){perror("malloc words");return 2;}

  u64 cnt_r=0,surv[8]={0,0,0,0,0,0,0,0},cand=0,fallback=0;
  u64 witj[256]={0};
  u64 whash=1469598103934665603ULL;
  u64 checkpoint_done=0;

  for(u64 k=317;k<=kmax;k++){
    u64 base=k*k;
    u64 rmax=2*k; if(base+rmax>X)rmax=X-base;
    if(rmax<2)continue;
    u64 icount=(rmax-2)/4+1; /* r=2+4i */
    cnt_r+=icount;
    u64 nw=(icount+63)/64;
    int ci=(k&1)?1:0;
    u64 c=ci?3:1;
    int nact=0;
    for(int s=0;s<8;s++){
      int j=shifts[s];
      long long off_ll=(long long)(2+2*k*(u64)j-(u64)j*j-c)/4;
      u64 off=(u64)off_ll;
      u64 ws=off>>6; int bs=(int)(off&63);
      const uint64_t*src=bits[s][ci];
      if(s==0){
        for(u64 w=0;w<nw;w++){
          uint64_t v=src[ws+w]>>bs;
          if(bs)v|=src[ws+w+1]<<(64-bs);
          words[w]=v;
        }
        if(icount%64)words[nw-1]&=(1ULL<<(icount%64))-1;
        nact=0;
        for(u64 w=0;w<nw;w++)if(words[w])widx[nact++]=(int)w;
      }else{
        int m2=0;
        for(int a=0;a<nact;a++){
          u64 w=(u64)widx[a];
          uint64_t v=src[ws+w]>>bs;
          if(bs)v|=src[ws+w+1]<<(64-bs);
          words[w]&=v;
          if(words[w])widx[m2++]=(int)w;
        }
        nact=m2;
      }
      u64 pc=0;
      for(int a=0;a<nact;a++)pc+=__builtin_popcountll(words[widx[a]]);
      surv[s]+=pc;
      if(nact==0)break;
    }
    /* candidates */
    for(int a=0;a<nact;a++){
      u64 w=(u64)widx[a]; uint64_t word=words[w];
      while(word){
        int b=__builtin_ctzll(word); word&=word-1;
        u64 i=w*64+(u64)b;
        u64 r=2+4*i;
        u64 n=base+r;
        cand++;
        int found=0; u64 wx=0,wy=0,wz=0; int fj=0;
        for(int j=17;j<=255 && k>=2*(u64)j+2;j+=2){
          u64 mj=r+2*k*(u64)j-(u64)j*j;
          u64 d=dmax[mj>>1];
          if(d>=(u64)(j+2)){
            u64 u=d,v=mj/u;
            wx=k-(u64)j; wy=(u+v)/2; wz=(v-u)/2; fj=j; found=1; break;
          }
        }
        if(!found){
          fallback++;
          if(represented_exact(n,&wx,&wy,&wz)){found=1;fj=0;}
        }
        if(found){
          witj[fj]++;
          whash=fnv_mix(whash,n);whash=fnv_mix(whash,wx);
          whash=fnv_mix(whash,wy);whash=fnv_mix(whash,wz);
        }else{
          fprintf(fexc,"%llu\n",n);nexc++;largest=n;
          printf("EXCEPTION %llu\n",n);fflush(stdout);
        }
      }
    }
    if(k==99999 || k%50000==0){
      printf("k=%llu cnt_r=%llu surv1=%llu surv3=%llu surv5=%llu surv7=%llu "
             "surv9=%llu surv11=%llu surv13=%llu surv15=%llu cand=%llu exc=%llu cpu=%.1fs\n",
             k,cnt_r,surv[0],surv[1],surv[2],surv[3],surv[4],surv[5],surv[6],
             surv[7],cand,nexc,(double)(clock()-t0)/CLOCKS_PER_SEC);
      fflush(stdout);
      if(k==99999)checkpoint_done=1;
    }
  }
  fclose(fexc);
  printf("counts r=%llu j1=%llu j3=%llu j5=%llu j7=%llu j9=%llu j11=%llu "
         "j13=%llu j15=%llu candidates=%llu fallback=%llu checkpoint_1e10=%llu\n",
         cnt_r,surv[0],surv[1],surv[2],surv[3],surv[4],surv[5],surv[6],surv[7],
         cand,fallback,checkpoint_done);
  printf("witness_j:");
  for(int j=0;j<256;j++)if(witj[j])printf(" %d:%llu",j,witj[j]);
  printf("\nwitness_fnv1a64=%016llx\n",whash);
  printf("total_exceptions=%llu largest=%llu X=%llu cpu=%.1fs\n",
         nexc,largest,X,(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
