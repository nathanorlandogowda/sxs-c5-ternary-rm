/* L1: orbit representatives (AGL(4,3) x F3*) of all words of RM_3(4,4) of weight <= 22, with an exact count check.
 * A. Enumerate RM_3(4,3) = polys of degree <= 4 on F_3^3 by key = (deg-4 coeffs, deg-3 coeffs) (13 trits) and a Gray code
 *    over the 10 coefficients of degree <= 2: counts n[key][w] for all words; keeps words of weight <= 10.
 * B. Orbit reps of RM_3(4,3) words of weight <= 7 (s0 candidates); check sum of orbit sizes = number of words.
 * C. Exact weight distribution of RM_3(4,4) from n[key][w] (slices s0,s1,s2: same deg-4 key, deg-3 keys summing to 0;
 *    ternary FFT over the 7 deg-3 trits in Z[w]), check sum = 3^50.
 * D. Every word r of weight W <= 22 has a hyperplane class with sum C(|s_i|,2) <= floor(13 C(W,2)/40); normalise:
 *    smallest slice s0 = rep, w1 <= w2 (x4 -> -x4), s1 minimal among its translates (shear). s2 looked up by key.
 * E. Stabilisers, orbit sums per weight == A_w (exact), output l1_reps.txt.  Usage: l1 [outfile] */
#include "common.h"
#define M27 0x7FFFFFFULL
static inline u64 tadd(u64 a, u64 b){ u64 a1=a&M27,a2=a>>32,b1=b&M27,b2=b>>32; u64 az=~(a1|a2),bz=~(b1|b2);
  u64 r1=(a1&bz)|(a2&b2)|(b1&az), r2=(a2&bz)|(a1&b1)|(b2&az); return (r1&M27)|((r2&M27)<<32); }
static inline int pwt(u64 a){ return __builtin_popcountll(a); }
static u64 packw(const signed char*f){ u64 x=0; for(int i=0;i<27;i++){ if(f[i]==1) x|=1ULL<<i; if(f[i]==2) x|=1ULL<<(32+i); } return x; }
static void unpackw(u64 x, signed char*f){ for(int i=0;i<27;i++) f[i]=((x>>i)&1)?1:((x>>(32+i))&1)?2:0; }
static int low[10], d3[7], d4[6]; static u64 mono[27];
#define NK 1594323   /* 3^13 */
static void kdec(int K, int*d){ for(int j=0;j<13;j++){ d[j]=K%3; K/=3; } }  /* d[0..6] deg-3 digits, d[7..12] deg-4 */
static int kenc(const int*d){ int K=0; for(int j=12;j>=0;j--) K=K*3+d[j]; return K; }
static u64 base_of(int K){ int d[13]; kdec(K,d); u64 w=0; for(int j=0;j<7;j++) for(int r=0;r<d[j];r++) w=tadd(w,mono[d3[j]]);
  for(int j=0;j<6;j++) for(int r=0;r<d[7+j];r++) w=tadd(w,mono[d4[j]]); return w; }
static unsigned *cnt; static u64 *words; static long long *off;
static void gen(int pass){
  #pragma omp parallel for schedule(dynamic,256)
  for(int K=0;K<NK;K++){ u64 w=base_of(K); unsigned c[28]={0}; long long o=pass?off[K]:0;
    for(int s=0;s<59049;s++){ int x=pwt(w); if(pass){ if(x<=10) words[o++]=w; } else c[x]++;
      int t=s+1,j=0; while(t%3==0){t/=3;j++;} if(j<10) w=tadd(w,mono[low[j]]); }
    if(!pass) memcpy(cnt+28L*K,c,sizeof c); } }
/* Z[w] arithmetic, w^2 = -1 - w */
typedef __int128 i128; typedef struct { i128 a,b; } zw;
static inline zw zmul(zw x, zw y){ zw r; r.a=x.a*y.a-x.b*y.b; r.b=x.a*y.b+x.b*y.a-x.b*y.b; return r; }
static inline zw zw1(zw x){ zw r; r.a=-x.b; r.b=x.a-x.b; return r; }  /* times w */
int main(int argc,char**argv){
  const char*outfn=argc>1?argv[1]:"l1_reps.txt"; double t0=omp_get_wtime();
  int nl=0,n3=0,n4=0; for(int e=0;e<27;e++){ int d=dsum(e); if(d<=2) low[nl++]=e; else if(d==3) d3[n3++]=e; else if(d==4) d4[n4++]=e;
    signed char f[27]; for(int x=0;x<27;x++){ int v=1,xx=x,ee=e; for(int t=0;t<3;t++){ for(int k=0;k<ee%3;k++) v*=xx%3; xx/=3; ee/=3; } f[x]=v%3; } mono[e]=packw(f); }
  if(nl!=10||n3!=7||n4!=6){ printf("monomial count error\n"); return 1; }
  /* A */
  cnt=malloc(4L*28*NK); gen(0); off=malloc(8L*(NK+1)); off[0]=0; for(int K=0;K<NK;K++){ long long s=0; for(int w=0;w<=10;w++) s+=cnt[28L*K+w]; off[K+1]=off[K]+s; }
  words=malloc(8L*off[NK]); gen(1);
  long long tot[28]={0}; for(int K=0;K<NK;K++) for(int w=0;w<28;w++) tot[w]+=cnt[28L*K+w];
  { i128 s=0; for(int w=0;w<28;w++) s+=tot[w]; i128 e=1; for(int i=0;i<23;i++) e*=3; printf("A: RM(4,3) words=%lld (3^23 ok=%d) kept(w<=10)=%lld  weights:",(long long)s,s==e,off[NK]);
    for(int w=0;w<=10;w++) if(tot[w]) printf(" %d:%lld",w,tot[w]); printf("  t=%.0fs\n",omp_get_wtime()-t0); }
  /* B */
  Space S3,S4; space_init(&S3,3); space_init(&S4,4);
  RepDB D0; db_init(&D0); int *repkey=malloc(sizeof(int)*100000);
  for(int K=0;K<NK;K++) for(long long i=off[K];i<off[K+1];i++){ if(pwt(words[i])>7) continue; signed char f[27]; unpackw(words[i],f);
    Prep P; prep_init(&P,&S3,f); int r=db_add(&D0,&P); if(r<0) repkey[-r-1]=K; }
  { u128 osum[8]={0}; for(int i=0;i<D0.nr;i++) osum[D0.r[i].k]+=group_order(3)/stab_order(&D0.r[i]); int ok=1;
    printf("B: s0 reps=%d per weight:",D0.nr); for(int w=0;w<=7;w++){ int c=0; for(int i=0;i<D0.nr;i++) c+=D0.r[i].k==w; if(c) printf(" %d:%d",w,c); if(osum[w]!=(u128)tot[w]) ok=0; }
    printf("  orbit-sum check %s\n",ok?"OK":"FAIL"); if(!ok) return 1; }
  /* C: A_w of RM(4,4) */
  static i128 Aw[82]; memset(Aw,0,sizeof Aw);
  #pragma omp parallel
  { i128 loc[82]={0}; zw *F=malloc(sizeof(zw)*2187*28);
    #pragma omp for schedule(dynamic,1)
    for(int t4=0;t4<729;t4++){
      for(int u=0;u<2187;u++) for(int w=0;w<28;w++){ F[u*28+w].a=cnt[28L*(t4*2187+u)+w]; F[u*28+w].b=0; }
      for(int s=1;s<2187;s*=3) for(int i=0;i<2187;i++){ if((i/s)%3) continue;
        for(int w=0;w<28;w++){ zw x0=F[i*28+w],x1=F[(i+s)*28+w],x2=F[(i+2*s)*28+w]; zw w1=zw1(x1), w2=zw1(zw1(x1)), v1=zw1(x2), v2=zw1(zw1(x2));
          zw y0={x0.a+x1.a+x2.a,x0.b+x1.b+x2.b}, y1={x0.a+w1.a+v2.a,x0.b+w1.b+v2.b}, y2={x0.a+w2.a+v1.a,x0.b+w2.b+v1.b};
          F[i*28+w]=y0; F[(i+s)*28+w]=y1; F[(i+2*s)*28+w]=y2; } }
      for(int u=0;u<2187;u++){ zw sq[55]; memset(sq,0,sizeof sq); zw *p=F+u*28;
        for(int a=0;a<28;a++) for(int b=0;b<28;b++){ zw m=zmul(p[a],p[b]); sq[a+b].a+=m.a; sq[a+b].b+=m.b; }
        for(int a=0;a<55;a++) for(int b=0;b<28;b++){ zw m=zmul(sq[a],p[b]); loc[a+b]+=m.a; /* imaginary parts cancel in the sum */ } } }
    #pragma omp critical
    for(int w=0;w<82;w++) Aw[w]+=loc[w];
    free(F); }
  { i128 s=0; int div=1; for(int w=0;w<82;w++){ if(Aw[w]%2187) div=0; Aw[w]/=2187; s+=Aw[w]; } i128 e=1; for(int i=0;i<50;i++) e*=3;
    printf("C: RM(4,4) weight distribution: divisible=%d sum==3^50:%d  A_w (w<=22):",div,s==e); for(int w=0;w<=22;w++) if(Aw[w]){ printf(" %d:",w); print128(stdout,(u128)Aw[w]); } printf("  t=%.0fs\n",omp_get_wtime()-t0); }
  /* D */
  int perm[27][27]; for(int b=0;b<27;b++) for(int x=0;x<27;x++) perm[b][x]=ADD(&S3,x,b);
  int nth=omp_get_max_threads(); RepDB *L=malloc(sizeof(RepDB)*nth); for(int t=0;t<nth;t++) db_init(&L[t]);
  long long gen_r=0;
  for(int ri=0;ri<D0.nr;ri++){ int w0=D0.r[ri].k; u64 s0=packw(D0.r[ri].f); int K0=repkey[ri]; int dk0[13]; kdec(K0,dk0); int t4=K0/2187;
    #pragma omp parallel for schedule(dynamic,1) reduction(+:gen_r)
    for(int u=0;u<2187;u++){ int K1=t4*2187+u; int dk1[13],dk2[13]; kdec(K1,dk1); for(int j=0;j<13;j++) dk2[j]=md3(-(dk0[j]+dk1[j])); int K2=kenc(dk2);
      RepDB *Dl=&L[omp_get_thread_num()];
      for(long long i=off[K1];i<off[K1+1];i++){ u64 s1=words[i]; int w1=pwt(s1); if(w1<w0) continue;
        int okmin=1; for(int b=1;b<27&&okmin;b++){ u64 t=0; for(int x=0;x<27;x++){ if((s1>>x)&1) t|=1ULL<<perm[b][x]; if((s1>>(32+x))&1) t|=1ULL<<(32+perm[b][x]); } if(t<s1) okmin=0; }
        if(!okmin) continue;
        for(long long j=off[K2];j<off[K2+1];j++){ u64 s2=words[j]; int w2=pwt(s2); if(w2<w1) continue; int W=w0+w1+w2; if(W>22) continue;
          int sc=w0*(w0-1)/2+w1*(w1-1)/2+w2*(w2-1)/2; if(40*sc>13*W*(W-1)/2) continue;
          signed char r[81]; unpackw(s0,r); unpackw(s1,r+27); unpackw(s2,r+54); gen_r++;
          Prep P; prep_init(&P,&S4,r); db_add(Dl,&P); } } }
  }
  RepDB G; db_init(&G); for(int t=0;t<nth;t++) for(int i=0;i<L[t].nr;i++) db_add(&G,&L[t].r[i]);
  printf("D: generated %lld words, %d reps  t=%.0fs\n",gen_r,G.nr,omp_get_wtime()-t0);
  /* E */
  u128 osum[23]={0}; int nrw[23]={0}; int baddeg=0; FILE*o=fopen(outfn,"w");
  for(int i=0;i<G.nr;i++){ Prep*P=&G.r[i]; if(degree(P->f,4)>4) baddeg++; u128 st=stab_order(P); osum[P->k]+=group_order(4)/st; nrw[P->k]++;
    fprintf(o,"%d ",P->k); print128(o,st); fputc(' ',o); putword(o,P->f,81); fputc('\n',o); }
  fclose(o); int ok=1; printf("E: reps per weight:"); for(int w=0;w<=22;w++){ if(nrw[w]) printf(" %d:%d",w,nrw[w]); if(osum[w]!=(u128)Aw[w]) ok=0; }
  printf("  baddeg=%d  orbit sums == A_w for all w<=22: %s  t=%.0fs\n",baddeg,ok?"OK":"FAIL",omp_get_wtime()-t0);
  if(!ok) for(int w=0;w<=22;w++) if(osum[w]!=(u128)Aw[w]){ printf("  w=%d orbitsum=",w); print128(stdout,osum[w]); printf(" A_w="); print128(stdout,(u128)Aw[w]); printf("\n"); }
  return 0; }
