/* L2: orbit representatives of all words G of RM_3(4,5) of weight 48, 51, 54.
 * (R3) some hyperplane class cuts G into r0,r1,r2 in RM_3(4,4), r1-r0, r2-r0 in RM(3,4), r0+r1+r2 in RM(2,4),
 *      sum C(|r_i|,2) <= floor(40 C(n,2)/121).  Normalise: |r0| <= |r1| <= |r2|, r0 = an L1 rep (AGL(4,3)xF3* on the
 *      slices, scalar on G), r1 minimal among its 81 translates (shear x -> x + x5 b).
 * Lambda(r0) = all RM(4,4) words of weight in [wmin,wmax] with top4 = top4(r0): from every L1 rep rho and every
 *      N in GL(4,3), h = rho o N^-1 (h(Nq) = rho(q)), c in F3*, top4(c h) = top4(r0); plus all translates.
 * r2: key2 (deg-3 and deg-4 coefficients) = -(key2(r0)+key2(r1)).  G dedupe by exact equivalence search.
 * Usage: l2 l1_reps.txt out.txt ncontrol seed */
#include "common.h"
#include "wset.h"
static Space S4,S5; static int nrep; static int rw[4000]; static signed char rf[4000][81];
static int dg4[19]; static u64 Kp[81];   /* packed 19-trit vectors K_e(x) */
#define M19 0x7FFFFULL
static inline u64 tadd(u64 a,u64 b){ u64 a1=a&M19,a2=a>>32,b1=b&M19,b2=b>>32; u64 az=~(a1|a2),bz=~(b1|b2);
  u64 r1=(a1&bz)|(a2&b2)|(b1&az), r2=(a2&bz)|(a1&b1)|(b2&az); return (r1&M19)|((r2&M19)<<32); }
static inline u64 tneg(u64 a){ return (a>>32)|((a&M19)<<32); }
static u64 top4(const signed char*h){ signed char c[81]; memcpy(c,h,81); coeffs(c,4); u64 t=0; for(int j=0;j<19;j++){ if(c[dg4[j]]==1) t|=1ULL<<j; if(c[dg4[j]]==2) t|=1ULL<<(32+j); } return t; }
static void key2(const signed char*h, signed char*k){ signed char c[81]; memcpy(c,h,81); coeffs(c,4); int m=0; for(int i=0;i<81;i++) if(dsum(i)==3||dsum(i)==4) k[m++]=c[i]; if(m!=35) exit(9); }
static void translate(const signed char*h,int b,signed char*o){ for(int x=0;x<81;x++) o[ADD(&S4,x,b)]=h[x]; }
static void tmin(const signed char*h,signed char*best){ memcpy(best,h,81); signed char t[81]; for(int b=1;b<81;b++){ translate(h,b,t); if(memcmp(t,best,81)<0) memcpy(best,t,81); } }
static unsigned long long rs=88172645463325252ULL; static unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)rs; }
int main(int argc,char**argv){
  double t0=omp_get_wtime(); space_init(&S4,4); space_init(&S5,5); if(argc>4) rs^=atoll(argv[4])*2654435761ULL;
  { int m=0; for(int i=0;i<81;i++) if(dsum(i)==4) dg4[m++]=i; }
  for(int x=0;x<81;x++){ u64 t=0; for(int j=0;j<19;j++){ int e=dg4[j],xx=x,v=1; for(int i=0;i<4;i++){ int ei=e%3,xi=xx%3; e/=3; xx/=3; v*= ei==0?(1-xi*xi):ei==1?-xi:-1; } v=md3(v); if(v==1) t|=1ULL<<j; if(v==2) t|=1ULL<<(32+j); } Kp[x]=t; }
  FILE*in=fopen(argv[1],"r"); char buf[512]; nrep=0; while(fscanf(in,"%d %*s %s",&rw[nrep],buf)==2){ for(int i=0;i<81;i++) rf[nrep][i]=buf[i]-'0'; nrep++; } fclose(in);
  int isw[100]={0}; for(int i=0;i<nrep;i++) isw[rw[i]]=1; isw[0]=1;
  /* admissible triples */
  int tri[200][3], ntri=0, wmin=99, wmax=0, w0max=0;
  int NS[3]={48,51,54}; for(int a=0;a<3;a++){ int n=NS[a]; long bound=40L*n*(n-1)/2/121;
    for(int w0=0;w0<=n;w0++) for(int w1=w0;w0+w1<=n;w1++){ int w2=n-w0-w1; if(w2<w1) continue; if(!isw[w0]||!isw[w1]||!isw[w2]) continue;
      if(w0*(w0-1)/2+w1*(w1-1)/2+w2*(w2-1)/2>bound) continue; tri[ntri][0]=w0; tri[ntri][1]=w1; tri[ntri][2]=w2; ntri++;
      if(w0<wmin) wmin=w0; if(w2>wmax) wmax=w2; if(w0>w0max) w0max=w0; } }
  printf("triples:"); for(int i=0;i<ntri;i++) printf(" (%d,%d,%d)",tri[i][0],tri[i][1],tri[i][2]); printf("\n");
  if(wmax>22){ printf("need L1 words above 22\n"); return 1; }
  /* r0 list and TOPS */
  int r0i[4000], nr0=0; u64 r0top[4000]; for(int i=0;i<nrep;i++){ int ok=0; for(int t=0;t<ntri;t++) if(tri[t][0]==rw[i]) ok=1; if(ok){ r0i[nr0]=i; r0top[nr0]=top4(rf[i]); nr0++; } }
  printf("r0 reps: %d\n",nr0); fflush(stdout);
  int nth=omp_get_max_threads(); WSet *raw=malloc(sizeof(WSet)*nr0); for(int j=0;j<nr0;j++) ws_init(&raw[j],81);
  long long hits=0;
  for(int ri=0;ri<nrep;ri++){ if(rw[ri]<wmin||rw[ri]>wmax) continue;
    int k=0, q[81], qd[81][4], qv[81]; for(int x=0;x<81;x++) if(rf[ri][x]){ q[k]=x; int xx=x; for(int i=0;i<4;i++){ qd[k][i]=xx%3; xx/=3; } qv[k]=rf[ri][x]; k++; }
    WSet *loc=malloc(sizeof(WSet)*nth*nr0); for(int t=0;t<nth*nr0;t++) ws_init(&loc[t],81);
    #pragma omp parallel for schedule(dynamic,1) reduction(+:hits)
    for(int c1=1;c1<81;c1++){ int tid=omp_get_thread_num(); int sp1[81]={0},sp2[81],sp3[81]; int c1b=ADD(&S4,c1,c1); sp1[0]=sp1[c1]=sp1[c1b]=1;
      int p1[81]; for(int j=0;j<k;j++) p1[j]= qd[j][0]==0?0:qd[j][0]==1?c1:c1b;
      for(int c2=1;c2<81;c2++){ if(sp1[c2]) continue; int c2b=ADD(&S4,c2,c2); memset(sp2,0,sizeof sp2); for(int x=0;x<81;x++) if(sp1[x]){ sp2[x]=1; sp2[ADD(&S4,x,c2)]=1; sp2[ADD(&S4,x,c2b)]=1; }
        int p2[81]; for(int j=0;j<k;j++) p2[j]=ADD(&S4,p1[j], qd[j][1]==0?0:qd[j][1]==1?c2:c2b);
        for(int c3=1;c3<81;c3++){ if(sp2[c3]) continue; int c3b=ADD(&S4,c3,c3); memset(sp3,0,sizeof sp3); for(int x=0;x<81;x++) if(sp2[x]){ sp3[x]=1; sp3[ADD(&S4,x,c3)]=1; sp3[ADD(&S4,x,c3b)]=1; }
          int p3[81]; for(int j=0;j<k;j++) p3[j]=ADD(&S4,p2[j], qd[j][2]==0?0:qd[j][2]==1?c3:c3b);
          for(int c4=1;c4<81;c4++){ if(sp3[c4]) continue; int c4b=ADD(&S4,c4,c4); u64 t=0; int img[81];
            for(int j=0;j<k;j++){ int x=ADD(&S4,p3[j], qd[j][3]==0?0:qd[j][3]==1?c4:c4b); img[j]=x; t=tadd(t, qv[j]==1?Kp[x]:tneg(Kp[x])); }
            for(int j=0;j<nr0;j++){ int c=0; if(r0top[j]==t) c=1; else if(r0top[j]==tneg(t)) c=2; if(!c) continue;
              if(rw[ri]<rw[r0i[j]]) continue;
              signed char h[81]={0}; for(int jj=0;jj<k;jj++) h[img[jj]]=(c*qv[jj])%3; ws_add(&loc[tid*nr0+j],(unsigned char*)h,NULL); hits++; } } } } }
    for(int t=0;t<nth*nr0;t++){ for(long i=0;i<loc[t].n;i++) ws_add(&raw[t%nr0],ws_get(&loc[t],i),NULL); ws_free(&loc[t]); } free(loc);
  }
  printf("GL sweep done: hits=%lld t=%.0fs\n",hits,omp_get_wtime()-t0); fflush(stdout);
  /* per r0: translation classes, full Lambda with key2 index, then G enumeration */
  RepDB *L=malloc(sizeof(RepDB)*nth); for(int t=0;t<nth;t++) db_init(&L[t]); long long ngen=0, lamtot=0;
  FILE*lf=fopen("l2_lambda.txt","w");
  for(int j=0;j<nr0;j++){ const signed char*r0=rf[r0i[j]]; int w0=rw[r0i[j]];
    WSet T; ws_init(&T,81); for(long i=0;i<raw[j].n;i++){ signed char b[81]; tmin((signed char*)ws_get(&raw[j],i),b); ws_add(&T,(unsigned char*)b,NULL); }
    /* r0 itself must be in Lambda (sanity) */
    WSet Lam; ws_init(&Lam,81); for(long i=0;i<T.n;i++) for(int b=0;b<81;b++){ signed char o[81]; translate((signed char*)ws_get(&T,i),b,o); ws_add(&Lam,(unsigned char*)o,NULL); }
    int has0 = ws_find(&Lam,(const unsigned char*)r0,hbytes((const unsigned char*)r0,81))>=0;
    WSet K2; ws_init(&K2,35); long *head=NULL,*nxt=malloc(8*(Lam.n+1)); signed char k0[35]; key2(r0,k0);
    for(long i=0;i<Lam.n;i++){ signed char kk[35]; key2((signed char*)ws_get(&Lam,i),kk); int isn; long id=ws_add(&K2,(unsigned char*)kk,&isn); if(isn){ head=realloc(head,8*K2.cap); head[id]=-1; } nxt[i]=head[id]; head[id]=i; }
    fprintf(lf,"r0 %d w0=%d translation-classes=%ld lambda=%ld keys=%ld has_r0=%d\n",j,w0,T.n,Lam.n,K2.n,has0); lamtot+=Lam.n;
    if(!has0){ printf("ERROR r0 not in Lambda\n"); return 1; }
    #pragma omp parallel for schedule(dynamic,16) reduction(+:ngen)
    for(long i=0;i<T.n;i++){ const signed char*r1=(signed char*)ws_get(&T,i); int w1=weight(r1,81); if(w1<w0) continue;
      signed char k1[35],kt[35]; key2(r1,k1); for(int a=0;a<35;a++) kt[a]=md3(-(k0[a]+k1[a]));
      long id=ws_find(&K2,(unsigned char*)kt,hbytes((unsigned char*)kt,35)); if(id<0) continue;
      for(long l=head[id];l>=0;l=nxt[l]){ const signed char*r2=(signed char*)ws_get(&Lam,l); int w2=weight(r2,81); if(w2<w1) continue;
        int ok=0; for(int t=0;t<ntri;t++) if(tri[t][0]==w0&&tri[t][1]==w1&&tri[t][2]==w2) ok=1; if(!ok) continue;
        signed char G[243]; memcpy(G,r0,81); memcpy(G+81,r1,81); memcpy(G+162,r2,81); ngen++;
        Prep P; prep_init(&P,&S5,G); db_add(&L[omp_get_thread_num()],&P); } }
    ws_free(&T); ws_free(&Lam); ws_free(&K2); free(head); free(nxt);
    printf("r0 %d/%d (w0=%d) done, generated so far %lld, t=%.0fs\n",j+1,nr0,w0,ngen,omp_get_wtime()-t0); fflush(stdout); }
  fclose(lf);
  RepDB D; db_init(&D); for(int t=0;t<nth;t++) for(int i=0;i<L[t].nr;i++) db_add(&D,&L[t].r[i]);
  FILE*o=fopen(argv[2],"w"); int cntw[3]={0}, bad=0;
  for(int i=0;i<D.nr;i++){ Prep*P=&D.r[i]; if(degree(P->f,5)>4) bad++; cntw[(P->k-48)/3]++; u128 st=stab_order(P);
    fprintf(o,"%d ",P->k); print128(o,st); fputc(' ',o); putword(o,P->f,243); fputc('\n',o); }
  fclose(o);
  printf("L2: lambda total=%lld generated G=%lld reps=%d (48:%d 51:%d 54:%d) baddeg=%d t=%.0fs\n",lamtot,ngen,D.nr,cntw[0],cntw[1],cntw[2],bad,omp_get_wtime()-t0);
  /* positive control: random words of RM(4,5) of weight 48/51/54 */
  int NC=argc>3?atoi(argv[3]):0; long tested=0, found=0;
  static signed char pool[300][243]; for(int p=0;p<300;p++){ int tgt=2+rnd()%3, d=0; signed char *f=pool[p]; int c0=1+rnd()%2; for(int x=0;x<243;x++) f[x]=c0;
      while(d<tgt){ int a[5],b=rnd()%3,nz=0; for(int i=0;i<5;i++){a[i]=rnd()%3;nz|=a[i];} if(!nz)a[rnd()%5]=1; int quad=(d+2<=tgt)&&(rnd()%2);
        for(int x=0;x<243;x++){ int xx=x,l=b; for(int i=0;i<5;i++){ l+=a[i]*(xx%3); xx/=3; } l%=3; f[x]=(f[x]*(quad?(1+2*l*l):l))%3; } d+=quad?2:1; } }
  for(long it=0; tested<NC && it<200000000L; it++){ signed char g[243]={0}; int kk=1+rnd()%3; for(int a=0;a<kk;a++){ int p=rnd()%300,s=1+rnd()%2; for(int x=0;x<243;x++) g[x]=(g[x]+s*pool[p][x])%3; }
    int w=weight(g,243); if(w!=48&&w!=51&&w!=54) continue;
    /* random affine change */ int A[5][5],bb[5]; for(;;){ int B[5][5]; for(int i=0;i<5;i++)for(int j=0;j<5;j++) A[i][j]=B[i][j]=rnd()%3; int r=0;
      for(int c=0;c<5&&r<5;c++){ int p=-1; for(int i=r;i<5;i++) if(B[i][c]){p=i;break;} if(p<0) continue; for(int j=0;j<5;j++){int t=B[p][j];B[p][j]=B[r][j];B[r][j]=t;} for(int i=0;i<5;i++) if(i!=r&&B[i][c]){ int f=(B[i][c]*B[r][c])%3; for(int j=0;j<5;j++) B[i][j]=md3(B[i][j]-f*B[r][j]); } r++; } if(r==5) break; }
    for(int i=0;i<5;i++) bb[i]=rnd()%3; signed char h[243]; for(int x=0;x<243;x++){ int v[5],xx=x; for(int i=0;i<5;i++){v[i]=xx%3;xx/=3;} int y=0; for(int i=4;i>=0;i--){ int s=bb[i]; for(int j=0;j<5;j++) s+=A[i][j]*v[j]; y=y*3+s%3; } h[x]=g[y]; }
    Prep P; prep_init(&P,&S5,h); tested++; if(db_find(&D,&P)>=0) found++; else { printf("CONTROL MISS w=%d ",w); putword(stdout,h,243); printf("\n"); } prep_free(&P); }
  printf("control: tested=%ld found=%ld t=%.0fs\n",tested,found,omp_get_wtime()-t0); return 0; }
