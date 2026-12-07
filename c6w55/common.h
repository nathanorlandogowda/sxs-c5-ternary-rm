/* common.h: functions on F_3^n (n <= 6), affine-invariant colouring, exact equivalence / stabiliser search
 * under AGL(n,3) x F_3^*, Reed-Muller coefficient transform.  Points are indices i = sum x_t 3^t. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <omp.h>
typedef unsigned long long u64;
typedef unsigned __int128 u128;
static inline int md3(int a){ a%=3; return a<0?a+3:a; }

typedef struct { int n, N, ndir; int *dirs; unsigned short *add; unsigned short *neg; } Space;
static void space_init(Space *S, int n){
  S->n=n; S->N=1; for(int t=0;t<n;t++) S->N*=3; int N=S->N;
  S->add=malloc(sizeof(unsigned short)*N*N); S->neg=malloc(sizeof(unsigned short)*N);
  for(int a=0;a<N;a++){ int na=0,pw=1,x=a; for(int t=0;t<n;t++){ na+=md3(-(x%3))*pw; pw*=3; x/=3; } S->neg[a]=na;
    for(int b=0;b<N;b++){ int s=0,p=1,xa=a,xb=b; for(int t=0;t<n;t++){ s+=((xa%3+xb%3)%3)*p; p*=3; xa/=3; xb/=3; } S->add[a*N+b]=s; } }
  S->dirs=malloc(sizeof(int)*N); S->ndir=0;
  for(int v=1;v<N;v++){ int x=v; while(x%3==0) x/=3; if(x%3==1) S->dirs[S->ndir++]=v; }  /* first nonzero digit = 1 */
}
#define ADD(S,a,b) ((S)->add[(a)*(S)->N+(b)])

static inline u64 mix64(u64 x){ x^=x>>33; x*=0xff51afd7ed558ccdULL; x^=x>>33; x*=0xc4ceb9fe1a85ec53ULL; x^=x>>33; return x; }
static int cmpu64(const void*a,const void*b){ u64 x=*(const u64*)a,y=*(const u64*)b; return x<y?-1:x>y; }

/* Prepared word: values, support, colours, invariant, frame (for use as the target of a search). */
typedef struct {
  Space *S; signed char *f; int k; int *supp; u64 *col; u64 inv;
  int d; int frame[7]; int *flatpt[7]; signed char *flatval[7]; int nflat[7];
} Prep;

static void prep_free(Prep *P){ free(P->f); free(P->supp); free(P->col); for(int i=1;i<=P->d;i++){ free(P->flatpt[i]); free(P->flatval[i]); } }

/* colour refinement: c1 = histogram of line types through p (values normalised by f(p));
 * c2 = c1 plus the sorted multiset over directions of the (value, c1) pairs of the two other points. */
static void prep_colours(Prep *P){
  Space *S=P->S; int N=S->N; signed char *f=P->f; u64 *c1=calloc(N,8); u64 *keys=malloc(8*S->ndir);
  for(int i=0;i<P->k;i++){ int p=P->supp[i]; int h[6]={0};
    for(int j=0;j<S->ndir;j++){ int v=S->dirs[j]; int q1=ADD(S,p,v), q2=ADD(S,q1,v); int a=(f[q1]*f[p])%3, b=(f[q2]*f[p])%3; if(a>b){int t=a;a=b;b=t;}
      static const int ty[3][3]={{0,1,2},{1,3,4},{2,4,5}}; h[ty[a][b]]++; }
    u64 x=0x1234567ULL; for(int t=0;t<6;t++) x=mix64(x^(u64)h[t]*0x9E3779B97F4A7C15ULL^((u64)t<<56)); c1[p]=x|1; }
  for(int i=0;i<P->k;i++){ int p=P->supp[i];
    for(int j=0;j<S->ndir;j++){ int v=S->dirs[j]; int q1=ADD(S,p,v), q2=ADD(S,q1,v); int a=(f[q1]*f[p])%3, b=(f[q2]*f[p])%3;
      u64 e1=mix64(c1[q1]+(u64)a*0x51ULL), e2=mix64(c1[q2]+(u64)b*0x51ULL); if(e1>e2){u64 t=e1;e1=e2;e2=t;} keys[j]=mix64(e1*31+e2); }
    qsort(keys,S->ndir,8,cmpu64); u64 x=c1[p]; for(int j=0;j<S->ndir;j++) x=mix64(x+keys[j]); P->col[p]=x|1; }
  u64 *cs=malloc(8*(P->k+1)); for(int i=0;i<P->k;i++) cs[i]=P->col[P->supp[i]]; qsort(cs,P->k,8,cmpu64);
  u64 x=mix64((u64)P->k+77); for(int i=0;i<P->k;i++) x=mix64(x+cs[i]); P->inv=x; free(cs); free(c1); free(keys); }

/* choose the frame (target side): points of small colour classes, affinely independent; precompute flats. */
static void prep_frame(Prep *P){
  Space *S=P->S; int N=S->N, n=S->n; int *inflat=calloc(N,sizeof(int)); P->d=0;
  if(P->k==0){ free(inflat); return; }
  int *cls=malloc(sizeof(int)*P->k);  /* class size of each support point */
  for(int i=0;i<P->k;i++){ int c=0; for(int j=0;j<P->k;j++) c+=P->col[P->supp[j]]==P->col[P->supp[i]]; cls[i]=c; }
  int best=-1; for(int i=0;i<P->k;i++) if(best<0||cls[i]<cls[best]||(cls[i]==cls[best]&&P->col[P->supp[i]]<P->col[P->supp[best]])) best=i;
  int q0=P->supp[best]; P->frame[0]=q0; int cur[729]; int ncur=1; cur[0]=q0; inflat[q0]=1;
  for(int lev=1;lev<=n;lev++){
    int bi=-1; for(int i=0;i<P->k;i++){ int p=P->supp[i]; if(inflat[p]) continue;
      if(bi<0||cls[i]<cls[bi]||(cls[i]==cls[bi]&&P->col[p]<P->col[P->supp[bi]])) bi=i; }
    if(bi<0) break;
    int q=P->supp[bi]; P->frame[lev]=q; int delta=ADD(S,q,S->neg[q0]); int d2=ADD(S,delta,delta);
    P->flatpt[lev]=malloc(sizeof(int)*2*ncur); P->flatval[lev]=malloc(2*ncur); int m=0;
    for(int a=1;a<=2;a++) for(int j=0;j<ncur;j++){ int x=ADD(S,cur[j],a==1?delta:d2); P->flatpt[lev][m]=x; P->flatval[lev][m]=P->f[x]; m++; }
    P->nflat[lev]=m; for(int j=0;j<m;j++){ cur[ncur+j]=P->flatpt[lev][j]; inflat[P->flatpt[lev][j]]=1; } ncur+=m; P->d=lev; }
  free(cls); free(inflat); }

static void prep_init(Prep *P, Space *S, const signed char *f){
  P->S=S; int N=S->N; P->f=malloc(N); memcpy(P->f,f,N); P->supp=malloc(sizeof(int)*N); P->k=0;
  for(int i=0;i<N;i++) if(f[i]) P->supp[P->k++]=i; P->col=calloc(N,8); prep_colours(P); prep_frame(P); }

/* Search affine maps A (target -> source) with F(A x) = c G(x) for all x.  Returns the number found (stops at 1 if !all). */
typedef struct { const Prep *F,*G; int c; int img[7][729]; int nimg[7]; int pts[7]; long cnt; int all; } Srch;
static void srch_rec(Srch *s, int lev){
  const Prep *F=s->F,*G=s->G; Space *S=F->S;
  if(lev>G->d){ s->cnt++; return; }
  int p0=s->pts[0]; u64 want=G->col[G->frame[lev]]; int wv=(s->c*G->f[G->frame[lev]])%3;
  for(int i=0;i<F->k;i++){ int p=F->supp[i]; if(F->col[p]!=want||F->f[p]!=wv) continue;
    /* p must not lie in the current flat */
    int bad=0; for(int j=0;j<s->nimg[lev-1];j++) if(s->img[lev-1][j]==p){bad=1;break;} if(bad) continue;
    int delta=ADD(S,p,S->neg[p0]), d2=ADD(S,delta,delta); int m=0, n0=s->nimg[lev-1];
    for(int a=1;a<=2&&!bad;a++) for(int j=0;j<n0;j++){ int x=ADD(S,s->img[lev-1][j],a==1?delta:d2);
      if(F->f[x]!=(s->c*G->flatval[lev][m])%3){bad=1;break;} s->img[lev][n0+m]=x; m++; }
    if(bad) continue;
    memcpy(s->img[lev],s->img[lev-1],sizeof(int)*n0); s->nimg[lev]=n0+m; s->pts[lev]=p;
    srch_rec(s,lev+1); if(!s->all&&s->cnt) return; } }
static long equiv_search(const Prep *F, const Prep *G, int all){
  if(F->k!=G->k||F->inv!=G->inv) return 0; if(G->k==0) return 1;
  Srch *s=malloc(sizeof(Srch)); s->F=F; s->G=G; s->cnt=0; s->all=all; int q0=G->frame[0];
  for(int i=0;i<F->k&&(all||!s->cnt);i++){ int p=F->supp[i]; if(F->col[p]!=G->col[q0]) continue;
    s->c=(F->f[p]*G->f[q0])%3; s->pts[0]=p; s->img[0][0]=p; s->nimg[0]=1; srch_rec(s,1); }
  long c=s->cnt; free(s); return c; }

static u128 gl_order(int n){ u128 r=1; u128 q=1; for(int t=0;t<n;t++) q*=3; u128 p=1; for(int i=0;i<n;i++){ r*=(q-p); p*=3; } return r; }
static u128 pow3(int e){ u128 r=1; while(e--) r*=3; return r; }
/* |Stab| in AGL(n,3) x F3^* */
static u128 group_order(int n);
static u128 stab_order(const Prep *G){ if(G->k==0) return group_order(G->S->n); long c=equiv_search(G,G,1); int n=G->S->n, d=G->d; return (u128)c*pow3(d*(n-d))*gl_order(n-d); }
static u128 group_order(int n){ return 2*pow3(n)*gl_order(n); }
static void print128(FILE*o,u128 x){ char b[64]; int i=63; b[i]=0; if(!x){fputc('0',o);return;} while(x){ b[--i]='0'+(int)(x%10); x/=10; } fputs(b+i,o); }

/* Rep database: invariant hash -> list. Not thread-safe; use one per thread and merge. */
typedef struct { Prep *r; int nr, cap; int *hhead; int *next; int hsz; } RepDB;
static void db_init(RepDB *D){ D->nr=0; D->cap=1024; D->r=malloc(sizeof(Prep)*D->cap); D->next=malloc(sizeof(int)*D->cap); D->hsz=1<<16; D->hhead=malloc(sizeof(int)*D->hsz); for(int i=0;i<D->hsz;i++) D->hhead[i]=-1; }
/* returns index of an equivalent rep, or adds P (taking ownership) and returns -1-index */
static int db_find(RepDB *D, const Prep *P){ for(int i=D->hhead[P->inv&(D->hsz-1)];i>=0;i=D->next[i]) if(D->r[i].inv==P->inv&&equiv_search(P,&D->r[i],0)) return i; return -1; }
static int db_add(RepDB *D, Prep *P){ int i=db_find(D,P); if(i>=0){ prep_free(P); return i; }
  if(D->nr==D->cap){ D->cap*=2; D->r=realloc(D->r,sizeof(Prep)*D->cap); D->next=realloc(D->next,sizeof(int)*D->cap); }
  int h=P->inv&(D->hsz-1); D->r[D->nr]=*P; D->next[D->nr]=D->hhead[h]; D->hhead[h]=D->nr; D->nr++; return -D->nr; }

/* RM coefficient transform in place (values -> coefficients of reduced polynomial, digit = exponent) */
static void coeffs(signed char *c, int n){ int N=1; for(int t=0;t<n;t++) N*=3; int s=1;
  for(int t=0;t<n;t++,s*=3) for(int i=0;i<N;i++){ if((i/s)%3) continue; int f0=c[i],f1=c[i+s],f2=c[i+2*s]; int a=md3(f2-f1), b=md3(f1-f0-a); c[i+s]=a; c[i+2*s]=b; } }
static int dsum(int i){ int d=0; while(i){ d+=i%3; i/=3; } return d; }
static int degree(const signed char *f, int n){ int N=1; for(int t=0;t<n;t++) N*=3; signed char *c=malloc(N); memcpy(c,f,N); coeffs(c,n);
  int d=-1; for(int i=0;i<N;i++) if(c[i]&&dsum(i)>d) d=dsum(i); free(c); return d; }
static int weight(const signed char *f, int N){ int w=0; for(int i=0;i<N;i++) w+=f[i]!=0; return w; }
static void putword(FILE*o,const signed char*f,int N){ for(int i=0;i<N;i++) fputc('0'+f[i],o); }
