/* l3w: generic L3. For every L2 rep G (RM_3(4,5)), count ALL g in RM_3(6,6) with g = A + t B + t^2 G
 * (A in RM(6,5), B in RM(5,5)), weight exactly W, and at most P pairs of supp g on e6-lines.
 * B is taken modulo the shears l*G (l affine), and when B has support outside supp G its first value there is 1
 * (t -> -t). Fibre types at y: G(y)!=0: default A = G(B^2-1) gives 1 point; A + G(y) gives an equal pair
 * (1 pair, +1 weight); A - G(y) gives a mixed triple (3 pairs, +2 weight). G(y)=0: B!=0 gives an opposite pair
 * (1 pair, +2 weight, A free); B=0 and A!=0 gives an equal triple (3 pairs, +3 weight).
 * Configurations Y (outside points with B != 0) are found by direct loops (no hashing), |Y| <= 3, 2|Y| <= W-k.
 * Deviations are enumerated by plain recursion. Every emitted g is rebuilt and checked independently
 * (weight == W, degree <= 6, projection == G, pairs <= P).
 * Usage: l3w l2_reps.txt W P        (validation: W=53/54, P=3 must reproduce the per-G counts of l3.c) */
#include "common.h"
#include "comp.h"
#define M51 0x7FFFFFFFFFFFFULL
typedef struct { u64 a,b; } pk;
static inline pk padd(pk x,pk y){ u64 az=~(x.a|x.b),bz=~(y.a|y.b); pk r; r.a=((x.a&bz)|(x.b&y.b)|(y.a&az))&M51; r.b=((x.b&bz)|(x.a&y.a)|(y.b&az))&M51; return r; }
static inline pk pneg(pk x){ pk r={x.b,x.a}; return r; }
static inline pk psc(pk x,int c){ return c==0?(pk){0,0}:c==1?x:pneg(x); }
static signed char H4[96][243], H3[51][243]; static pk h3[243];
static int W,P;
typedef struct { long cnt, bad, nodes; } lst;
static void emit(const signed char*G,const signed char*B,const signed char*A,lst*st){
  signed char g[729]; for(int i=0;i<729;i++){ int y=i%243,t=i/243; g[i]=md3(A[y]+t*B[y]+t*t*G[y]); }
  int w=weight(g,729), pairs=0, okp=1; for(int y=0;y<243;y++){ int c=(g[y]!=0)+(g[y+243]!=0)+(g[y+486]!=0); pairs+=c*(c-1)/2; if(md3(-(g[y]+g[y+243]+g[y+486]))!=G[y]) okp=0; }
  if(w!=W||pairs>P||!okp||degree(g,6)>6){ st->bad++; return; }
  st->cnt++; }
typedef struct { const signed char*G,*B; signed char A[243]; int pos[243],npos,isT[243],Y[3],ny,wneed; lst*st; } RC;
static void rec(RC*r,int start,int used,int wu,pk s){
  r->st->nodes++;
  if(wu==r->wneed){ /* leaf: try all A values on Y */
    int tot=1; for(int i=0;i<r->ny;i++) tot*=3;
    for(int c=0;c<tot;c++){ int cc=c; pk u=s; for(int i=0;i<r->ny;i++){ int a=cc%3; cc/=3; r->A[r->Y[i]]=a; u=padd(u,psc(h3[r->Y[i]],a)); }
      if(!u.a&&!u.b) emit(r->G,r->B,r->A,r->st); }
    for(int i=0;i<r->ny;i++) r->A[r->Y[i]]=0; return; }
  for(int p=start;p<r->npos;p++){ int y=r->pos[p];
    for(int o=0;o<2;o++){ int dv,pc,wi;
      if(r->isT[y]){ dv=o==0?r->G[y]:md3(-r->G[y]); pc=o==0?1:3; wi=o==0?1:2; } else { dv=o+1; pc=3; wi=3; }
      if(used+pc>P-r->ny||wu+wi>r->wneed) continue;
      signed char old=r->A[y]; r->A[y]=md3(old+dv); rec(r,p+1,used+pc,wu+wi,padd(s,psc(h3[y],dv))); r->A[y]=old; } } }
int main(int argc,char**argv){
  double t0=omp_get_wtime(); if(argc<4){ printf("usage\n"); return 1; } W=atoi(argv[2]); P=atoi(argv[3]);
  { int r4=0,r3=0; for(int e=0;e<243;e++){ int s=dsum(e); if(s>4) continue; for(int i=0;i<243;i++){ int v=1,ee=e,x=i; for(int t=0;t<5;t++){ for(int k=0;k<ee%3;k++) v*=x%3; ee/=3; x/=3; } v%=3; H4[r4][i]=v; if(s<=3) H3[r3][i]=v; } r4++; if(s<=3) r3++; }
    if(r4!=96||r3!=51){ printf("rows\n"); return 1; } }
  for(int y=0;y<243;y++){ pk p={0,0}; for(int r=0;r<51;r++){ if(H3[r][y]==1) p.a|=1ULL<<r; if(H3[r][y]==2) p.b|=1ULL<<r; } h3[y]=p; }
  FILE*in=fopen(argv[1],"r"); char buf[600]; int nG=0; static signed char Gs[2000][243]; while(fscanf(in,"%*d %*s %s",buf)==1){ for(int i=0;i<243;i++) Gs[nG][i]=buf[i]-'0'; nG++; } fclose(in);
  long tcnt=0,tbad=0;
  for(int gi=0;gi<nG;gi++){ const signed char*G=Gs[gi]; int T[243],k=0,inT[243]={0}; for(int y=0;y<243;y++) if(G[y]){ T[k++]=y; inT[y]=1; }
    lst st={0,0,0}; int ncfg=0, rank=0, dc=0; long nz=1;
    if(W-k>=0){
    signed char *A=malloc(96*k), E[96*96]; int piv[243]; for(int r=0;r<96;r++) for(int j=0;j<k;j++) A[r*k+j]=H4[r][T[j]];
    rank=rrefE(A,96,k,E,piv); int d=k-rank, fr[243],nf=0; for(int c=0;c<k;c++) if(piv[c]<0) fr[nf++]=c;
    signed char *NB=calloc((size_t)(d+1)*k,1); for(int a=0;a<nf;a++){ NB[a*k+fr[a]]=1; for(int c=0;c<k;c++) if(piv[c]>=0) NB[a*k+c]=md3(-A[piv[c]*k+fr[a]]); }
    signed char SH[6*243]; for(int l=0;l<6;l++) for(int j=0;j<k;j++){ int x=T[j], lv= l==0?1:(x/(int)pow3(l-1))%3; SH[l*k+j]=(lv*G[x])%3; }
    signed char *CB=malloc((size_t)(d+1)*k); dc=complement(k,SH,6,NB,nf,CB); for(int a=0;a<dc;a++) nz*=3;
    static signed char ec[243][96]; for(int y=0;y<243;y++){ if(inT[y]) continue; for(int r=0;r<96;r++){ int acc=0; for(int q=0;q<96;q++) acc+=E[r*96+q]*H4[q][y]; ec[y][r]=acc%3; } }
    int Lr=96-rank, out[243], no=0; for(int y=0;y<243;y++) if(!inT[y]) out[no++]=y;
    int mmax=(W-k)/2; if(mmax>P) mmax=P; if(mmax>3){ printf("mmax>3 unsupported\n"); return 1; }
    int cap=200000; int (*cfg)[4]=malloc(sizeof(int)*4*cap), (*cb)[3]=malloc(sizeof(int)*3*cap);
    #define ADDC(m_,a_,b_,c_,b1_,b2_,b3_) { if(ncfg>=cap){ printf("cfg overflow\n"); return 1; } cfg[ncfg][0]=m_; cfg[ncfg][1]=a_; cfg[ncfg][2]=b_; cfg[ncfg][3]=c_; cb[ncfg][0]=b1_; cb[ncfg][1]=b2_; cb[ncfg][2]=b3_; ncfg++; }
    ADDC(0,-1,-1,-1,0,0,0);
    if(mmax>=1) for(int i=0;i<no;i++){ int z=1; for(int r=0;r<Lr;r++) if(ec[out[i]][rank+r]) z=0; if(z) ADDC(1,out[i],-1,-1,1,0,0); }
    if(mmax>=2) for(int i=0;i<no;i++) for(int j=i+1;j<no;j++) for(int b2=1;b2<=2;b2++){ int z=1; for(int r=0;r<Lr&&z;r++) if((ec[out[i]][rank+r]+b2*ec[out[j]][rank+r])%3) z=0; if(z) ADDC(2,out[i],out[j],-1,1,b2,0); }
    if(mmax>=3) for(int i=0;i<no;i++) for(int j=i+1;j<no;j++) for(int b2=1;b2<=2;b2++){ signed char v[96]; for(int r=0;r<Lr;r++) v[r]=(ec[out[i]][rank+r]+b2*ec[out[j]][rank+r])%3;
      for(int l=j+1;l<no;l++) for(int b3=1;b3<=2;b3++){ int z=1; for(int r=0;r<Lr&&z;r++) if((v[r]+b3*ec[out[l]][rank+r])%3) z=0; if(z) ADDC(3,out[i],out[j],out[l],1,b2,b3); } }
    signed char (*Bp)[243]=calloc(ncfg,243); int bad=0;
    for(int c=0;c<ncfg;c++){ int rhs[96]={0}; for(int i=0;i<cfg[c][0];i++){ int y=cfg[c][1+i]; for(int r=0;r<96;r++) rhs[r]=md3(rhs[r]-cb[c][i]*H4[r][y]); Bp[c][y]=cb[c][i]; }
      int er[96]; for(int r=0;r<96;r++){ int acc=0; for(int q=0;q<96;q++) acc+=E[r*96+q]*rhs[q]; er[r]=acc%3; } for(int r=rank;r<96;r++) if(er[r]) bad=1;
      for(int j=0;j<k;j++) if(piv[j]>=0) Bp[c][T[j]]=er[piv[j]]; }
    if(bad){ printf("inconsistent config\n"); return 1; }
    #pragma omp parallel
    { lst ls={0,0,0};
      #pragma omp for schedule(dynamic,4)
      for(long idx=0; idx<(long)ncfg*nz; idx++){ int c=idx/nz; long z=idx%nz; signed char B[243]; memcpy(B,Bp[c],243);
        for(int a=0;a<dc;a++){ int zz=z%3; z/=3; if(zz) for(int j=0;j<k;j++) B[T[j]]=(B[T[j]]+zz*CB[a*k+j])%3; }
        int m=cfg[c][0]; if(k+2*m>W) continue;
        RC r; memset(r.A,0,243); pk s={0,0}; r.G=G; r.B=B; r.st=&ls; r.ny=m; for(int i=0;i<m;i++) r.Y[i]=cfg[c][1+i]; r.wneed=W-k-2*m; r.npos=0;
        for(int y=0;y<243;y++){ r.isT[y]=inT[y]; if(inT[y]){ r.A[y]=md3(G[y]*(B[y]*B[y]-1)); s=padd(s,psc(h3[y],r.A[y])); } }
        for(int y=0;y<243;y++){ int isY=0; for(int i=0;i<m;i++) if(r.Y[i]==y) isY=1; if(!isY) r.pos[r.npos++]=y; }
        rec(&r,0,0,0,s); }
      #pragma omp critical
      { st.cnt+=ls.cnt; st.bad+=ls.bad; st.nodes+=ls.nodes; } }
    free(A); free(NB); free(CB); free(Bp); free(cfg); free(cb); }
    printf("G %d w=%d rank=%d dc=%d configs=%d B=%ld | g W=%d P=%d: %ld badchk=%ld nodes=%ld | t=%.0fs\n",gi,k,rank,dc,ncfg,(long)ncfg*nz,W,P,st.cnt,st.bad,st.nodes,omp_get_wtime()-t0); fflush(stdout);
    tcnt+=st.cnt; tbad+=st.bad; }
  printf("TOTAL W=%d P=%d: words=%ld badchk=%ld t=%.0fs\n",W,P,tcnt,tbad,omp_get_wtime()-t0); return 0; }
