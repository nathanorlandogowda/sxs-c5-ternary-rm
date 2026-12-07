/* comp.h: the linear completion test of lift7.c (same equations), with the shear reduction:
 * f(y,s) = g0 + s g1 + s^2 g2 and f(y, s + l(y)) (l affine) give g1 -> g1 + 2 l g2, the same weight and fibre structure,
 * so g1 only needs to range over a complement of span{l g2} in the solution space; in opposite mode g1(y*) = 1
 * suffices (s -> -s).  eq mode: |f| = |g2|+1 (one fibre y* in T with 2 equal points); opp: |f| = |g2|+2 (y* outside T).
 * Needs common.h. */
#define CN 729
#define CN7 2187
static signed char C4m[168][CN], C3m[78][CN];
static void comp_init(void){ int r4=0,r3=0;
  for(int e=0;e<CN;e++){ int s=dsum(e); if(s>4) continue;
    for(int i=0;i<CN;i++){ int v=1,ee=e,x=i; for(int t=0;t<6;t++){ for(int k=0;k<ee%3;k++) v*=x%3; ee/=3; x/=3; } C4m[r4][i]=v%3; if(s<=3) C3m[r3][i]=v%3; }
    r4++; if(s<=3) r3++; }
  if(r4!=168||r3!=78){ fprintf(stderr,"comp_init rows\n"); exit(1); } }
static int rrefE(signed char *A, int rows, int cols, signed char *E, int *piv){
  if(E){ memset(E,0,rows*rows); for(int i=0;i<rows;i++) E[i*rows+i]=1; }
  int r=0; for(int c=0;c<cols;c++){ piv[c]=-1; int p=-1; for(int i=r;i<rows;i++) if(A[i*cols+c]){p=i;break;} if(p<0) continue;
    if(p!=r){ for(int j=0;j<cols;j++){signed char t=A[p*cols+j];A[p*cols+j]=A[r*cols+j];A[r*cols+j]=t;}
      if(E) for(int j=0;j<rows;j++){signed char t=E[p*rows+j];E[p*rows+j]=E[r*rows+j];E[r*rows+j]=t;} }
    int inv=A[r*cols+c]; for(int j=0;j<cols;j++) A[r*cols+j]=(A[r*cols+j]*inv)%3; if(E) for(int j=0;j<rows;j++) E[r*rows+j]=(E[r*rows+j]*inv)%3;
    for(int i=0;i<rows;i++) if(i!=r&&A[i*cols+c]){ int f=3-A[i*cols+c];
      for(int j=0;j<cols;j++) A[i*cols+j]=(A[i*cols+j]+f*A[r*cols+j])%3; if(E) for(int j=0;j<rows;j++) E[i*rows+j]=(E[i*rows+j]+f*E[r*rows+j])%3; }
    piv[c]=r; r++; }
  return r; }
/* basis of span(K) modulo span(S) (vectors of length len); returns count, writes chosen K vectors to out */
static int complement(int len, signed char *S, int ns, signed char *K, int nk, signed char *out){
  signed char *B=malloc((size_t)(ns+nk)*len); int *pc=malloc(sizeof(int)*(ns+nk)); int nb=0, no=0; signed char *v=malloc(len);
  for(int i=0;i<ns+nk;i++){ memcpy(v, i<ns? S+(size_t)i*len : K+(size_t)(i-ns)*len, len);
    for(int b=0;b<nb;b++){ int c=pc[b]; if(v[c]){ int f=3-v[c]; for(int j=0;j<len;j++) v[j]=(v[j]+f*B[(size_t)b*len+j])%3; } }
    int c=-1; for(int j=0;j<len;j++) if(v[j]){c=j;break;} if(c<0) continue;
    int inv=v[c]; for(int j=0;j<len;j++) v[j]=(v[j]*inv)%3; memcpy(B+(size_t)nb*len,v,len); pc[nb]=c; nb++;
    if(i>=ns){ memcpy(out+(size_t)no*len, K+(size_t)(i-ns)*len, len); no++; } }
  free(B); free(pc); free(v); return no; }
static int verify7(const signed char *g2, const signed char *g1, const signed char *g0, int w, int *dout){
  signed char *f=malloc(CN7); for(int i=0;i<CN7;i++){ int y=i%CN,t=i/CN; f[i]=md3(g0[y]+t*g1[y]+t*t*g2[y]); }
  int ww=weight(f,CN7), d=degree(f,7); free(f); if(dout)*dout=d; return ww==w && d<=8; }
typedef struct { long hits, verified, combos; int maxdc; } cstat;
/* mode 1: eq (target |g|+1), mode 2: opp (target |g|+2); hits are rebuilt and checked; first few written to hf */
static void complete_fast(const signed char *g, int mode, cstat *st, FILE *hf){
  int T[CN],k=0; for(int i=0;i<CN;i++) if(g[i]) T[k++]=i;
  signed char *A=malloc(168*k), *E=malloc(168*168); int piv[CN];
  for(int r=0;r<168;r++) for(int j=0;j<k;j++) A[r*k+j]=C4m[r][T[j]];
  int rank=rrefE(A,168,k,E,piv), d=k-rank; int fr[CN],nf=0; for(int c=0;c<k;c++) if(piv[c]<0) fr[nf++]=c;
  signed char *NB=calloc((size_t)(d+1)*k,1);
  for(int a=0;a<nf;a++){ NB[a*k+fr[a]]=1; for(int c=0;c<k;c++) if(piv[c]>=0) NB[a*k+c]=md3(-A[piv[c]*k+fr[a]]); }
  signed char SH[7*CN]; for(int l=0;l<7;l++) for(int j=0;j<k;j++){ int x=T[j], lv = l==0?1:(x/(int)pow3(l-1))%3; SH[l*k+j]=(lv*g[x])%3; }
  signed char *CB=malloc((size_t)(d+1)*k); int dc=complement(k,SH,7,NB,nf,CB); if(dc>st->maxdc) st->maxdc=dc;
  long nz=1; for(int a=0;a<dc;a++) nz*=3;
  signed char g1T[CN],g0T[CN]; int s[78];
  if(mode==1){
    for(long z=0;z<nz;z++){ long zz=z; memset(g1T,0,k); for(int a=0;a<dc;a++){ int c=zz%3; zz/=3; if(c) for(int j=0;j<k;j++) g1T[j]=(g1T[j]+c*CB[a*k+j])%3; }
      for(int j=0;j<k;j++) g0T[j]=md3(g[T[j]]*(g1T[j]*g1T[j]-1));
      for(int r=0;r<78;r++){ int acc=0; for(int j=0;j<k;j++) acc+=C3m[r][T[j]]*g0T[j]; s[r]=acc%3; }
      for(int j=0;j<k;j++){ int gy=g[T[j]],ok=1; for(int r=0;r<78&&ok;r++) if((s[r]+gy*C3m[r][T[j]])%3) ok=0;
        if(ok){ st->hits++; signed char G1[CN]={0},G0[CN]={0}; for(int q=0;q<k;q++){G1[T[q]]=g1T[q];G0[T[q]]=g0T[q];} G0[T[j]]=md3(G0[T[j]]+gy);
          int dd; if(verify7(g,G1,G0,k+1,&dd)) st->verified++;
          if(hf){
            #pragma omp critical
            { fprintf(hf,"EQ base=%d deg=%d g2=",k,dd); putword(hf,g,CN); fprintf(hf," g1="); putword(hf,G1,CN); fprintf(hf," g0="); putword(hf,G0,CN); fputc('\n',hf); fflush(hf); } } } }
      st->combos++; } }
  else {
    int col[168],ec[168];
    for(int ys=0;ys<CN;ys++){ if(g[ys]) continue; for(int r=0;r<168;r++) col[r]=C4m[r][ys];
      for(int r=0;r<168;r++){ int acc=0; for(int q=0;q<168;q++) acc+=E[r*168+q]*col[q]; ec[r]=acc%3; }
      int ok=1; for(int r=rank;r<168;r++) if(ec[r]){ok=0;break;} if(!ok) continue;
      signed char p[CN]; memset(p,0,k); for(int c=0;c<k;c++) if(piv[c]>=0) p[c]=md3(-ec[piv[c]]);   /* a = 1 */
      for(long z=0;z<nz;z++){ long zz=z; memcpy(g1T,p,k); for(int a=0;a<dc;a++){ int c=zz%3; zz/=3; if(c) for(int j=0;j<k;j++) g1T[j]=(g1T[j]+c*CB[a*k+j])%3; }
        for(int j=0;j<k;j++) g0T[j]=md3(g[T[j]]*(g1T[j]*g1T[j]-1));
        for(int r=0;r<78;r++){ int acc=0; for(int j=0;j<k;j++) acc+=C3m[r][T[j]]*g0T[j]; s[r]=acc%3; }
        for(int c=0;c<3;c++){ int good=1; for(int r=0;r<78&&good;r++) if((s[r]+c*C3m[r][ys])%3) good=0;
          if(good){ st->hits++; signed char G1[CN]={0},G0[CN]={0}; for(int q=0;q<k;q++){G1[T[q]]=g1T[q];G0[T[q]]=g0T[q];} G1[ys]=1; G0[ys]=c;
            int dd; if(verify7(g,G1,G0,k+2,&dd)) st->verified++;
            if(hf){
              #pragma omp critical
              { fprintf(hf,"OPP base=%d deg=%d g2=",k,dd); putword(hf,g,CN); fprintf(hf," g1="); putword(hf,G1,CN); fprintf(hf," g0="); putword(hf,G0,CN); fputc('\n',hf); fflush(hf); } } } }
        st->combos++; } } }
  free(A); free(E); free(NB); free(CB); }
