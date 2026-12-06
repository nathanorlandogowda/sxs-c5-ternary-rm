/* Classification of the weight-W words of RM_3(3,4) up to AGL(4,3) x F_3^*, by exact counting.
 * 1. Every weight-W word is counted exactly once: f has slices s_0,s_1,s_2 along the last coordinate t; the
 *    group t -> alpha t + c (all of S_3 on the slices) moves its two smallest slices to positions 0,1 with
 *    |s_0| <= |s_1|, |s_0|+|s_1| <= floor(2W/3). Such "enumerable" images are generated exhaustively
 *    (s_0 = a, s_1 = b in RM(3,3) with b-a in RM(2,3); s_2 = -a-b+h, h in RM(1,3)); a word is accepted only if it is
 *    the smallest enumerable image of its S_3-class, and the class size is added.
 * 2. Accepted words are grouped by an AGL-invariant (sorted hyperplane-section triples, sorted projection weights).
 * 3. For one representative per group the stabiliser in AGL(4,3) x F_3^* is computed by mapping an affine frame;
 *    orbit size = 2|AGL(4,3)|/|Stab|. If every group count equals its orbit size, the groups are exactly the orbits.
 * Usage: classify_w W   (W <= 27)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef unsigned char u8;
static int md(int a){a%=3;return a<0?a+3:a;}
static int W, Lsum;

static int mon3[17][3], nm3=0; static u8 G3[17][27];
typedef struct { u8 v[27]; int w; int sig; } word3;
static word3 *L; static size_t nL=0, capL=0;
static void dfs(int k,u8*acc,int sig){
    if(k==nm3){ int w=0; for(int i=0;i<27;i++) w+=acc[i]!=0; if(w<=12){ if(nL==capL){capL=capL?2*capL:1<<16; L=realloc(L,capL*sizeof(word3));}
            memcpy(L[nL].v,acc,27); L[nL].w=w; L[nL].sig=sig; nL++; } return; }
    u8 nx[27]; int isdeg3=(mon3[k][0]+mon3[k][1]+mon3[k][2]==3);
    for(int c=0;c<3;c++){ for(int i=0;i<27;i++) nx[i]=(acc[i]+c*G3[k][i])%3; dfs(k+1,nx,isdeg3?sig*3+c:sig); }
}
static u8 A1[81][27];
static int wt27(const u8*v){int w=0;for(int i=0;i<27;i++) w+=v[i]!=0;return w;}

/* the 6 maps t -> alpha t + c, as permutations of slice positions: image slice at position t is old slice at alpha t + c */
static int perm6[6][3];
static int cmpf(const u8*x,const u8*y){return memcmp(x,y,81);}

/* invariant classes */
typedef struct { uint64_t h; long long cnt; u8 rep[81]; } cls;
static cls C[4096]; static int nC=0;
static int dirs[40][4], ndir=0;
static uint64_t invariant(const u8*f){
    /* hyperplane sections for the 40 normal directions, and projection weights for the 40 directions */
    int tri[40][3], pw[40];
    for(int d=0;d<40;d++){ int c[3]={0,0,0}; for(int p=0;p<81;p++) if(f[p]){int y[4]={p%3,(p/3)%3,(p/9)%3,p/27}; int l=md(dirs[d][0]*y[0]+dirs[d][1]*y[1]+dirs[d][2]*y[2]+dirs[d][3]*y[3]); c[l]++;}
        /* sort */ for(int i=0;i<3;i++) for(int j=i+1;j<3;j++) if(c[j]<c[i]){int t=c[i];c[i]=c[j];c[j]=t;}
        tri[d][0]=c[0];tri[d][1]=c[1];tri[d][2]=c[2];
        /* projection along direction dirs[d]: sum over lines {x + t v} */
        int seen[81]={0}; int w=0;
        for(int p=0;p<81;p++){ if(seen[p]) continue; int y[4]={p%3,(p/3)%3,(p/9)%3,p/27}; int s=0;
            for(int t=0;t<3;t++){ int z[4]; for(int k=0;k<4;k++) z[k]=md(y[k]+t*dirs[d][k]); int q=z[0]+3*z[1]+9*z[2]+27*z[3]; seen[q]=1; s+=f[q]; }
            w+= md(s)!=0; }
        pw[d]=w; }
    int key[40]; for(int d=0;d<40;d++) key[d]=tri[d][0]*10000+tri[d][1]*100+tri[d][2];
    for(int i=0;i<40;i++) for(int j=i+1;j<40;j++){ if(key[j]<key[i]){int t=key[i];key[i]=key[j];key[j]=t;} if(pw[j]<pw[i]){int t=pw[i];pw[i]=pw[j];pw[j]=t;} }
    uint64_t h=1469598103934665603ULL; for(int i=0;i<40;i++){h^=key[i];h*=1099511628211ULL;} for(int i=0;i<40;i++){h^=pw[i]+7;h*=1099511628211ULL;}
    return h;
}
static long long naccepted=0, total=0;
static void consider(const u8*s0,const u8*s1,const u8*s2){
    const u8*sl[3]={s0,s1,s2}; u8 img[6][81]; int en[6];
    for(int g=0;g<6;g++){ for(int t=0;t<3;t++) memcpy(img[g]+27*t, sl[perm6[g][t]], 27);
        int w0=wt27(img[g]), w1=wt27(img[g]+27); en[g]=(w0<=w1 && w0+w1<=Lsum); }
    /* g=0 is the identity: it is enumerable (we generated it). Accept iff minimal among enumerable images. */
    for(int g=1;g<6;g++) if(en[g] && cmpf(img[g],img[0])<0) return;
    int distinct=0; for(int g=0;g<6;g++){ int dup=0; for(int h=0;h<g;h++) if(!cmpf(img[g],img[h])){dup=1;break;} if(!dup) distinct++; }
    naccepted++; total+=distinct;
    uint64_t h=invariant(img[0]);
    for(int i=0;i<nC;i++) if(C[i].h==h){C[i].cnt+=distinct; return;}
    C[nC].h=h; C[nC].cnt=distinct; memcpy(C[nC].rep,img[0],81); nC++; if(nC>=4096){printf("too many classes\n");exit(1);}
}

/* ---- stabiliser ---- */
static int inv3(int a){return a==1?1:2;}
static int matinv4(int M[4][4], int R[4][4]){ int A[4][8]; for(int i=0;i<4;i++) for(int j=0;j<8;j++) A[i][j]= j<4?M[i][j]:(j-4==i);
    for(int c=0;c<4;c++){ int p=-1; for(int i=c;i<4;i++) if(A[i][c]){p=i;break;} if(p<0) return 0;
        for(int j=0;j<8;j++){int t=A[c][j];A[c][j]=A[p][j];A[p][j]=t;} int iv=inv3(A[c][c]); for(int j=0;j<8;j++) A[c][j]=md(A[c][j]*iv);
        for(int i=0;i<4;i++) if(i!=c&&A[i][c]){int f=A[i][c]; for(int j=0;j<8;j++) A[i][j]=md(A[i][j]-f*A[c][j]);} }
    for(int i=0;i<4;i++) for(int j=0;j<4;j++) R[i][j]=A[i][j+4]; return 1; }
static int rank4(int V[][4], int n){ int A[8][4]; for(int i=0;i<n;i++) memcpy(A[i],V[i],sizeof A[i]); int r=0;
    for(int c=0;c<4&&r<n;c++){int p=-1; for(int i=r;i<n;i++) if(A[i][c]){p=i;break;} if(p<0) continue;
        for(int j=0;j<4;j++){int t=A[r][j];A[r][j]=A[p][j];A[p][j]=t;} int iv=inv3(A[r][c]); for(int j=0;j<4;j++) A[r][j]=md(A[r][j]*iv);
        for(int i=0;i<n;i++) if(i!=r&&A[i][c]){int f=A[i][c]; for(int j=0;j<4;j++) A[i][j]=md(A[i][j]-f*A[r][j]);} r++;} return r; }
static void co(int p,int*y){y[0]=p%3;y[1]=(p/3)%3;y[2]=(p/9)%3;y[3]=p/27;}
static long long stab_count(const u8*f){
    int sup[81],ns=0; for(int p=0;p<81;p++) if(f[p]) sup[ns++]=p;
    /* greedy affine frame in the support */
    int fr[5], nf=1; fr[0]=sup[0]; int V[4][4];
    for(int i=1;i<ns&&nf<5;i++){ int y0[4],y[4]; co(fr[0],y0); co(sup[i],y); for(int k=0;k<4;k++) V[nf-1][k]=md(y[k]-y0[k]);
        if(rank4(V,nf)==nf) fr[nf++]=sup[i]; }
    if(nf<5) return -1;  /* support does not span: handled separately */
    int P[4][4],Pi[4][4]; { int y0[4]; co(fr[0],y0); for(int i=0;i<4;i++){int y[4]; co(fr[i+1],y); for(int k=0;k<4;k++) P[k][i]=md(y[k]-y0[k]);} }
    matinv4(P,Pi);
    long long cnt=0;
    for(int lam=1;lam<=2;lam++){
        int q[5];
        /* depth-first over q_i in support with f(q_i) = lam * f(fr_i), affinely independent */
        int idx[5]={0,0,0,0,0}; int d=0;
        while(d>=0){
            if(idx[d]>=ns){ idx[d]=0; d--; if(d>=0) idx[d]++; continue; }
            int cand=sup[idx[d]];
            int ok = f[cand]==md(lam*f[fr[d]]);
            if(ok && d>0){ int Vq[4][4]; int y0[4]; co(q[0],y0); for(int i=1;i<d;i++){int y[4]; co(q[i],y); for(int k=0;k<4;k++) Vq[i-1][k]=md(y[k]-y0[k]);}
                int y[4]; co(cand,y); for(int k=0;k<4;k++) Vq[d-1][k]=md(y[k]-y0[k]); ok = rank4(Vq,d)==d; }
            if(!ok){ idx[d]++; continue; }
            q[d]=cand;
            if(d<4){ d++; idx[d]=0; continue; }
            /* build A: x -> q0 + M (x - p0), M = Q Pinv */
            int Q[4][4],M[4][4]; int y0[4]; co(q[0],y0);
            for(int i=0;i<4;i++){int y[4]; co(q[i+1],y); for(int k=0;k<4;k++) Q[k][i]=md(y[k]-y0[k]);}
            for(int i=0;i<4;i++) for(int j=0;j<4;j++){int s=0; for(int k=0;k<4;k++) s+=Q[i][k]*Pi[k][j]; M[i][j]=md(s);}
            int p0[4]; co(fr[0],p0); int good=1;
            for(int p=0;p<81&&good;p++){ int x[4]; co(p,x); int dx[4]; for(int k=0;k<4;k++) dx[k]=md(x[k]-p0[k]);
                int z[4]; for(int i=0;i<4;i++){int s=y0[i]; for(int k=0;k<4;k++) s+=M[i][k]*dx[k]; z[i]=md(s);}
                int qz=z[0]+3*z[1]+9*z[2]+27*z[3]; if(md(lam*f[qz])!=f[p]) good=0; }
            /* lam*f(Ax) = f(x) with f(A p_i)=lam f(p_i) -> lam*lam f(p_i) = f(p_i) ok since lam^2=1 */
            cnt+=good; idx[d]++;
        }
    }
    return cnt;
}

int main(int argc,char**argv){
    W=atoi(argv[1]); Lsum=(2*W)/3;
    for(int pass=0;pass<2;pass++) for(int a=0;a<27;a++){int e[3]={a%3,(a/3)%3,a/9}; int s=e[0]+e[1]+e[2]; if(s>3) continue; if((s==3)!=(pass==1)) continue; memcpy(mon3[nm3],e,sizeof e); nm3++;}
    for(int k=0;k<17;k++) for(int p=0;p<27;p++){int y[3]={p%3,(p/3)%3,p/9}; int v=1; for(int t=0;t<3;t++) for(int j=0;j<mon3[k][t];j++) v*=y[t]; G3[k][p]=md(v);}
    u8 z[27]={0}; dfs(0,z,0);
    for(int c=0;c<81;c++){int cf[4]={c%3,(c/3)%3,(c/9)%3,c/27}; for(int p=0;p<27;p++){int y[3]={p%3,(p/3)%3,p/9}; A1[c][p]=md(cf[0]+cf[1]*y[0]+cf[2]*y[1]+cf[3]*y[2]);}}
    { int g=0; for(int al=1;al<=2;al++) for(int c=0;c<3;c++){ for(int t=0;t<3;t++) perm6[g][t]=md(al*t+c); g++; } }
    for(int v=1;v<81;v++){int y[4]={v%3,(v/3)%3,(v/9)%3,v/27}; int f=-1; for(int k=0;k<4;k++) if(y[k]){f=y[k];break;} if(f!=1) continue; memcpy(dirs[ndir++],y,sizeof y);}
    if(ndir!=40){printf("dirs\n");return 1;}
    /* buckets by signature */
    int nsig=2187; int *cnt=calloc(nsig+1,sizeof(int)); for(size_t i=0;i<nL;i++) cnt[L[i].sig+1]++; for(int s=0;s<nsig;s++) cnt[s+1]+=cnt[s];
    size_t *ord=malloc(nL*sizeof(size_t)); int *pos=calloc(nsig,sizeof(int)); for(size_t i=0;i<nL;i++){int s=L[i].sig; ord[cnt[s]+pos[s]++]=i;}
    /* case a = 0: b ranges over all of RM(2,3) (signature 0, any weight <= Lsum) - enumerate RM(2,3) directly */
    { /* RM(2,3): the first 10 monomials (degree <= 2) */
      long long nb=1; for(int i=0;i<10;i++) nb*=3; u8 zero[27]={0};
      for(long long c=0;c<nb;c++){ long long cc=c; u8 b[27]={0}; for(int k=0;k<10;k++){int a=cc%3; cc/=3; if(a) for(int p=0;p<27;p++) b[p]=(b[p]+a*G3[k][p])%3;}
          int wb=wt27(b); if(wb>Lsum) continue;
          for(int h=0;h<81;h++){ u8 e[27]; for(int p=0;p<27;p++) e[p]=md(-(int)b[p]+A1[h][p]); if(wb+wt27(e)!=W) continue; consider(zero,b,e); } } }
    for(size_t ia=0;ia<nL;ia++){ word3*a=&L[ia]; if(a->w==0 || 2*a->w>Lsum) continue; int s=a->sig;
        for(int jb=cnt[s];jb<cnt[s+1];jb++){ word3*b=&L[ord[jb]]; if(b->w<a->w || a->w+b->w>Lsum) continue;
            for(int h=0;h<81;h++){ u8 e[27]; int we=0; for(int p=0;p<27;p++){ e[p]=md(-(int)a->v[p]-(int)b->v[p]+A1[h][p]); we+=e[p]!=0; }
                if(a->w+b->w+we!=W) continue; consider(a->v,b->v,e); } } }
    printf("W=%d: words counted %lld (accepted S3-classes %lld), invariant classes %d\n",W,total,naccepted,nC);
    const double AGL=1965150720.0; long long sumorb=0; int allok=1;
    for(int i=0;i<nC;i++){ long long st=stab_count(C[i].rep); long long orb = st>0 ? (long long)(2*AGL/st) : -1;
        int deg2=1; /* report an ANF-free description: values */
        printf(" class %d: count %lld  stab %lld  orbit %lld  %s\n",i,C[i].cnt,st,orb, orb==C[i].cnt?"= single orbit":"MISMATCH");
        if(orb!=C[i].cnt) allok=0; sumorb+=orb; (void)deg2;
        printf("   rep:"); for(int p=0;p<81;p++) printf("%d",C[i].rep[p]); printf("\n"); }
    printf("%s\n", allok?"ALL CLASSES ARE SINGLE ORBITS":"some class is not a single orbit (or non-spanning support)");
    return 0;
}
