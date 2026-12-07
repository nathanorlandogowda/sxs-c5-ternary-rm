/* L3 + L4: for every L2 rep G (RM_3(4,5), weight 48/51/54) enumerate all g2 = A + t B + t^2 G in RM_3(6,6)
 * (A in RM(6,5), B in RM(5,5)) of weight 53/54 with at most 3 pairs on e6-lines, B taken modulo the shears l G
 * (l affine) and, when B has support outside supp G, with its first value there = 1 (t -> -t).  Fibre types at y:
 *   G(y)!=0: A = G(B^2-1) (1 pt), + G(y) (equal pair), - G(y) (mixed triple);  G(y)=0: B!=0 opposite pair (A free),
 *   B=0, A!=0 equal triple, else empty.   B in RM(5,5): H4 B = 0 (H4 = RM(4,5), 96 rows); A in RM(6,5): H3 A = 0 (51 rows).
 * Every g2 is rebuilt and checked (weight, degree <= 6, projection, pairs <= 3), then run through the completion
 * test (target weight 55: eq mode for 54, opp mode for 53), and deduplicated (n=6) for the positive control.
 * Usage: l3 l2_reps.txt hitsfile [controlfile ncontrol] */
#include "common.h"
#include "comp.h"
#include "wset.h"
#define M51 0x7FFFFFFFFFFFFULL
typedef struct { u64 a,b; } pk;
static inline pk padd(pk x,pk y){ u64 az=~(x.a|x.b),bz=~(y.a|y.b); pk r; r.a=((x.a&bz)|(x.b&y.b)|(y.a&az))&M51; r.b=((x.b&bz)|(x.a&y.a)|(y.b&az))&M51; return r; }
static inline pk pneg(pk x){ pk r={x.b,x.a}; return r; }
static inline pk psc(pk x,int c){ return c==0?(pk){0,0}:c==1?x:pneg(x); }
static inline int peq(pk x,pk y){ return x.a==y.a&&x.b==y.b; }
static signed char H4[96][243], H3[51][243]; static pk h3[243];
typedef struct { int n; pk key[512]; int val[512]; } PT;   /* tiny exact hash, at most 243 entries */
static void pt_init(PT*t){ t->n=0; for(int i=0;i<512;i++) t->val[i]=-1; }
static void pt_put(PT*t,pk k,int v){ unsigned h=(unsigned)(mix64(k.a*3+k.b)&511); while(t->val[h]>=0) h=(h+1)&511; t->key[h]=k; t->val[h]=v; }
static int pt_get(const PT*t,pk k){ unsigned h=(unsigned)(mix64(k.a*3+k.b)&511); while(t->val[h]>=0){ if(peq(t->key[h],k)) return t->val[h]; h=(h+1)&511; } return -1; }
static Space S6; static FILE*hitf;
typedef struct { long g2[2], badchk, comp_hits, comp_ver, combos; int maxdc; } lst;
static void emit(const signed char*G,const signed char*B,const signed char*A,lst*st,RepDB*D){
  signed char g[729]; for(int i=0;i<729;i++){ int y=i%243,t=i/243; g[i]=md3(A[y]+t*B[y]+t*t*G[y]); }
  int w=weight(g,729), pairs=0, okp=1; for(int y=0;y<243;y++){ int c=(g[y]!=0)+(g[y+243]!=0)+(g[y+486]!=0); pairs+=c*(c-1)/2; if(md3(-(g[y]+g[y+243]+g[y+486]))!=G[y]) okp=0; }
  if((w!=53&&w!=54)||pairs>3||!okp||degree(g,6)>6){ st->badchk++; return; }
  st->g2[w-53]++; cstat cs={0,0,0,0}; complete_fast(g,w==54?1:2,&cs,hitf); st->comp_hits+=cs.hits; st->comp_ver+=cs.verified; st->combos+=cs.combos; if(cs.maxdc>st->maxdc) st->maxdc=cs.maxdc;
  Prep P; prep_init(&P,&S6,g); db_add(D,&P); }
int main(int argc,char**argv){
  double t0=omp_get_wtime(); space_init(&S6,6); comp_init(); hitf=fopen(argv[2],"w");
  { int r4=0,r3=0; for(int e=0;e<243;e++){ int s=dsum(e); if(s>4) continue; for(int i=0;i<243;i++){ int v=1,ee=e,x=i; for(int t=0;t<5;t++){ for(int k=0;k<ee%3;k++) v*=x%3; ee/=3; x/=3; } v%=3; H4[r4][i]=v; if(s<=3) H3[r3][i]=v; } r4++; if(s<=3) r3++; }
    if(r4!=96||r3!=51){ printf("rows\n"); return 1; } }
  for(int y=0;y<243;y++){ pk p={0,0}; for(int r=0;r<51;r++){ if(H3[r][y]==1) p.a|=1ULL<<r; if(H3[r][y]==2) p.b|=1ULL<<r; } h3[y]=p; }
  FILE*in=fopen(argv[1],"r"); char buf[600]; int nG=0; static signed char Gs[2000][243]; while(fscanf(in,"%*d %*s %s",buf)==1){ for(int i=0;i<243;i++) Gs[nG][i]=buf[i]-'0'; nG++; } fclose(in);
  int nth=omp_get_max_threads(); RepDB *L=malloc(sizeof(RepDB)*nth); for(int t=0;t<nth;t++) db_init(&L[t]);
  lst tot={{0,0},0,0,0,0,0};
  for(int gi=0;gi<nG;gi++){ const signed char*G=Gs[gi]; int T[243],k=0,inT[243]={0}; for(int y=0;y<243;y++) if(G[y]){ T[k++]=y; inT[y]=1; }
    signed char *A=malloc(96*k), E[96*96]; int piv[243]; for(int r=0;r<96;r++) for(int j=0;j<k;j++) A[r*k+j]=H4[r][T[j]];
    int rank=rrefE(A,96,k,E,piv), d=k-rank, fr[243],nf=0; for(int c=0;c<k;c++) if(piv[c]<0) fr[nf++]=c;
    signed char *NB=calloc((size_t)(d+1)*k,1); for(int a=0;a<nf;a++){ NB[a*k+fr[a]]=1; for(int c=0;c<k;c++) if(piv[c]>=0) NB[a*k+c]=md3(-A[piv[c]*k+fr[a]]); }
    signed char SH[6*243]; for(int l=0;l<6;l++) for(int j=0;j<k;j++){ int x=T[j], lv= l==0?1:(x/(int)pow3(l-1))%3; SH[l*k+j]=(lv*G[x])%3; }
    signed char *CB=malloc((size_t)(d+1)*k); int dc=complement(k,SH,6,NB,nf,CB); long nz=1; for(int a=0;a<dc;a++) nz*=3;
    /* residuals of outside columns */
    int Lr=96-rank; static signed char ec[243][96]; for(int y=0;y<243;y++){ if(inT[y]) continue; for(int r=0;r<96;r++){ int acc=0; for(int q=0;q<96;q++) acc+=E[r*96+q]*H4[q][y]; ec[y][r]=acc%3; } }
    static int cfg[20000][3], cb[20000][3]; int ncfg=0; int ny=(k==51)?1:(k==48)?3:0;
    if(k!=48) { cfg[0][0]=-1; ncfg=1; }
    if(k==51) for(int y=0;y<243;y++){ if(inT[y]) continue; int z=1; for(int r=rank;r<96;r++) if(ec[y][r]) z=0; if(z){ cfg[ncfg][0]=y; cfg[ncfg][1]=-1; cb[ncfg][0]=1; ncfg++; } }
    if(k==48){ WSet R; ws_init(&R,Lr>0?Lr:1); int *ofy=malloc(sizeof(int)*243*2); long *hd=malloc(sizeof(long)*243*4); for(int i=0;i<243*4;i++) hd[i]=-1; int nres=0; long nx[243];
      /* index residuals: map residual vector -> list of y */
      int ridx[243]; for(int y=0;y<243;y++){ if(inT[y]) continue; int isn; long id=ws_add(&R,(unsigned char*)&ec[y][rank],&isn); ridx[y]=id; nx[y]=hd[id]; hd[id]=y; nres++; }
      for(int y1=0;y1<243;y1++){ if(inT[y1]) continue; for(int y2=y1+1;y2<243;y2++){ if(inT[y2]) continue; for(int b2=1;b2<=2;b2++){
        signed char v[96]; int zero=1; for(int r=0;r<Lr;r++){ v[r]=(ec[y1][rank+r]+b2*ec[y2][rank+r])%3; if(v[r]) zero=0; }
        if(zero){ if(ncfg>=20000){printf("cfg overflow\n");return 1;} cfg[ncfg][0]=y1; cfg[ncfg][1]=y2; cfg[ncfg][2]=-1; cb[ncfg][0]=1; cb[ncfg][1]=b2; ncfg++; }
        for(int b3=1;b3<=2;b3++){ signed char w[96]; for(int r=0;r<Lr;r++) w[r]=md3(-b3*v[r]);
          long id=ws_find(&R,(unsigned char*)w,hbytes((unsigned char*)w,R.len)); if(id<0) continue;
          for(long y3=hd[id];y3>=0;y3=nx[y3]) if(y3>y2){ if(ncfg>=20000){printf("cfg overflow\n");return 1;} cfg[ncfg][0]=y1; cfg[ncfg][1]=y2; cfg[ncfg][2]=(int)y3; cb[ncfg][0]=1; cb[ncfg][1]=b2; cb[ncfg][2]=b3; ncfg++; } } } } }
      ws_free(&R); free(ofy); free(hd); }
    /* particular solutions */
    signed char (*Bp)[243]=calloc(ncfg,243); int bad=0;
    for(int c=0;c<ncfg;c++){ int rhs[96]={0}; for(int i=0;i<3&&cfg[c][i]>=0;i++){ int y=cfg[c][i]; for(int r=0;r<96;r++) rhs[r]=md3(rhs[r]-cb[c][i]*H4[r][y]); Bp[c][y]=cb[c][i]; }
      int er[96]; for(int r=0;r<96;r++){ int acc=0; for(int q=0;q<96;q++) acc+=E[r*96+q]*rhs[q]; er[r]=acc%3; } for(int r=rank;r<96;r++) if(er[r]) bad=1;
      for(int j=0;j<k;j++) if(piv[j]>=0) Bp[c][T[j]]=er[piv[j]]; }
    if(bad){ printf("inconsistent config\n"); return 1; }
    PT TE,TO; pt_init(&TE); pt_init(&TO); for(int y=0;y<243;y++){ if(inT[y]) pt_put(&TE,psc(h3[y],G[y]),y); else pt_put(&TO,h3[y],y); }
    lst st={{0,0},0,0,0,0,0};
    #pragma omp parallel
    { lst ls={{0,0},0,0,0,0,0}; RepDB *Dl=&L[omp_get_thread_num()];
      #pragma omp for schedule(dynamic,8)
      for(long idx=0; idx<(long)ncfg*nz; idx++){ int c=idx/nz; long z=idx%nz; signed char B[243]; memcpy(B,Bp[c],243);
        for(int a=0;a<dc;a++){ int zz=z%3; z/=3; if(zz) for(int j=0;j<k;j++) B[T[j]]=(B[T[j]]+zz*CB[a*k+j])%3; }
        signed char A0[243]={0}; pk s={0,0}; for(int j=0;j<k;j++){ int y=T[j]; A0[y]=md3(G[y]*(B[y]*B[y]-1)); s=padd(s,psc(h3[y],A0[y])); }
        int Y[3],nyc=0; for(int i=0;i<3&&cfg[c][i]>=0;i++) Y[nyc++]=cfg[c][i];
        signed char Aw[243];
        if(k==54){ if(!s.a&&!s.b) emit(G,B,A0,&ls,Dl); }
        else if(k==51&&nyc==0){
          for(int j=0;j<k;j++){ int y1=T[j]; pk t=pneg(padd(s,psc(h3[y1],G[y1]))); int y2=pt_get(&TE,t); if(y2>y1){ memcpy(Aw,A0,243); Aw[y1]=md3(Aw[y1]+G[y1]); Aw[y2]=md3(Aw[y2]+G[y2]); emit(G,B,Aw,&ls,Dl); } }
          { int y=pt_get(&TE,s); if(y>=0){ memcpy(Aw,A0,243); Aw[y]=md3(Aw[y]-G[y]); emit(G,B,Aw,&ls,Dl); } }
          for(int j=0;j<k;j++) for(int jj=j+1;jj<k;jj++){ int y1=T[j],y2=T[jj]; pk t=pneg(padd(s,padd(psc(h3[y1],G[y1]),psc(h3[y2],G[y2])))); int y3=pt_get(&TE,t);
            if(y3>y2){ memcpy(Aw,A0,243); Aw[y1]=md3(Aw[y1]+G[y1]); Aw[y2]=md3(Aw[y2]+G[y2]); Aw[y3]=md3(Aw[y3]+G[y3]); emit(G,B,Aw,&ls,Dl); } }
          for(int v=1;v<=2;v++){ int y=pt_get(&TO,psc(s,v==1?2:1)); if(y>=0){ memcpy(Aw,A0,243); Aw[y]=v; emit(G,B,Aw,&ls,Dl); } } }
        else if(k==51&&nyc==1){ int y0=Y[0];
          for(int a=0;a<3;a++){ pk u=padd(s,psc(h3[y0],a)); memcpy(Aw,A0,243); Aw[y0]=a;
            if(!u.a&&!u.b) emit(G,B,Aw,&ls,Dl);
            int y=pt_get(&TE,pneg(u)); if(y>=0){ signed char Ax[243]; memcpy(Ax,Aw,243); Ax[y]=md3(Ax[y]+G[y]); emit(G,B,Ax,&ls,Dl); } } }
        else if(k==48&&nyc==2){
          for(int a1=0;a1<3;a1++) for(int a2=0;a2<3;a2++){ pk u=padd(s,padd(psc(h3[Y[0]],a1),psc(h3[Y[1]],a2))); int y=pt_get(&TE,pneg(u));
            if(y>=0){ memcpy(Aw,A0,243); Aw[Y[0]]=a1; Aw[Y[1]]=a2; Aw[y]=md3(Aw[y]+G[y]); emit(G,B,Aw,&ls,Dl); } } }
        else if(k==48&&nyc==3){
          for(int a1=0;a1<3;a1++) for(int a2=0;a2<3;a2++) for(int a3=0;a3<3;a3++){ pk u=padd(s,padd(psc(h3[Y[0]],a1),padd(psc(h3[Y[1]],a2),psc(h3[Y[2]],a3))));
            if(!u.a&&!u.b){ memcpy(Aw,A0,243); Aw[Y[0]]=a1; Aw[Y[1]]=a2; Aw[Y[2]]=a3; emit(G,B,Aw,&ls,Dl); } } } }
      #pragma omp critical
      { st.g2[0]+=ls.g2[0]; st.g2[1]+=ls.g2[1]; st.badchk+=ls.badchk; st.comp_hits+=ls.comp_hits; st.comp_ver+=ls.comp_ver; st.combos+=ls.combos; if(ls.maxdc>st.maxdc) st.maxdc=ls.maxdc; } }
    printf("G %d w=%d rank=%d dimK=%d dc=%d configs=%d B=%ld | g2: 53:%ld 54:%ld badchk=%ld | completion combos=%ld maxdc=%d hits=%ld verified=%ld | t=%.0fs\n",
      gi,k,rank,d,dc,ncfg,(long)ncfg*nz,st.g2[0],st.g2[1],st.badchk,st.combos,st.maxdc,st.comp_hits,st.comp_ver,omp_get_wtime()-t0); fflush(stdout);
    tot.g2[0]+=st.g2[0]; tot.g2[1]+=st.g2[1]; tot.badchk+=st.badchk; tot.comp_hits+=st.comp_hits; tot.comp_ver+=st.comp_ver; tot.combos+=st.combos;
    free(A); free(NB); free(CB); free(Bp); }
  RepDB D; db_init(&D); for(int t=0;t<nth;t++) for(int i=0;i<L[t].nr;i++) db_add(&D,&L[t].r[i]);
  int n53=0,n54=0; FILE*o=fopen("l3_g2reps.txt","w"); for(int i=0;i<D.nr;i++){ if(D.r[i].k==53) n53++; else n54++; fprintf(o,"%d ",D.r[i].k); putword(o,D.r[i].f,729); fputc('\n',o); } fclose(o);
  printf("L3/L4 TOTAL: G=%d g2 words 53:%ld 54:%ld (badchk=%ld) g2 orbit reps 53:%d 54:%d | completion combos=%ld hits=%ld verified=%ld | t=%.0fs\n",
    nG,tot.g2[0],tot.g2[1],tot.badchk,n53,n54,tot.combos,tot.comp_hits,tot.comp_ver,omp_get_wtime()-t0);
  if(argc>4){ FILE*c=fopen(argv[3],"r"); int NC=atoi(argv[4]); long tested=0,found=0; char *b=malloc(2000); int w;
    while(tested<NC&&fscanf(c,"%d %s",&w,b)==2){ if(w!=53&&w!=54) continue; signed char g[729]; for(int i=0;i<729;i++) g[i]=b[i]-'0'; Prep P; prep_init(&P,&S6,g); tested++; if(db_find(&D,&P)>=0) found++; prep_free(&P); }
    printf("control (%s): tested=%ld found=%ld\n",argv[3],tested,found); }
  fclose(hitf); return 0; }
