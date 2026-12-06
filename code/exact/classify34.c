/* Exhaustive classification of the words of weight <= 24 in RM_3(3,4) (= C_5(4)), independent of DGM/Leducq.
 * f on F_3^4, point index y + 27*t (y in F_3^3, t = last coordinate). Slices a,b,e at t = 0,1,2 lie in RM(3,3);
 * f in RM(3,4) iff  a in RM(3,3),  b-a and e-a in RM(2,3) (same degree-3 coefficients), a+b+e in RM(1,3).
 * Some cyclic t-shift of any word of weight <= 24 has |a|+|b| <= 16, so enumerating such (a,b) and all 81 choices of
 * e = -a-b-g2 (g2 in RM(1,3)) and closing under cyclic t-shifts gives every word of weight <= 24.
 * Then the AGL(4,3)x{1,2} orbits of N18=(y0^2-1)y1 and N24=y0y1y2 are computed by BFS and compared with the sets.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef unsigned char u8;
static int md(int a){a%=3;return a<0?a+3:a;}

/* ---- hash set of 81-trit words ---- */
typedef struct { uint64_t k[3]; } key;
static key pack(const u8*f){ key K={{0,0,0}}; for(int i=0;i<81;i++) K.k[i/32] |= (uint64_t)f[i] << (2*(i%32)); return K; }
static void unpack(key K,u8*f){ for(int i=0;i<81;i++) f[i]=(K.k[i/32]>>(2*(i%32)))&3; }
typedef struct { key *t; u8 *used; size_t cap,n; } hset;
static void hinit(hset*h,size_t cap){h->cap=cap;h->n=0;h->t=calloc(cap,sizeof(key));h->used=calloc(cap,1);}
static uint64_t hh(key K){uint64_t x=K.k[0]*0x9E3779B97F4A7C15ULL ^ K.k[1]*0xC2B2AE3D27D4EB4FULL ^ K.k[2]*0x165667B19E3779F9ULL; x^=x>>29; return x;}
static int hadd(hset*h,key K){ size_t i=hh(K)&(h->cap-1);
    while(h->used[i]){ if(!memcmp(&h->t[i],&K,sizeof K)) return 0; i=(i+1)&(h->cap-1);} h->used[i]=1;h->t[i]=K;h->n++;
    if(h->n*2>h->cap){fprintf(stderr,"hash full\n");exit(1);} return 1; }
static int hhas(hset*h,key K){ size_t i=hh(K)&(h->cap-1); while(h->used[i]){ if(!memcmp(&h->t[i],&K,sizeof K)) return 1; i=(i+1)&(h->cap-1);} return 0; }

/* ---- RM(3,3) words of weight <= 12, with their degree-3 coefficient signature ---- */
static int mon3[17][3], nm3=0;
static u8 G3[17][27];
typedef struct { u8 v[27]; int w; int sig; } word3;
static word3 *L; static size_t nL=0, capL=0;
static void dfs(int k,u8*acc,int sig){
    if(k==nm3){ int w=0; for(int i=0;i<27;i++) w+=acc[i]!=0; if(w<=12){ if(nL==capL){capL=capL?2*capL:1<<16; L=realloc(L,capL*sizeof(word3));}
            memcpy(L[nL].v,acc,27); L[nL].w=w; L[nL].sig=sig; nL++; } return; }
    u8 nx[27]; int isdeg3 = (mon3[k][0]+mon3[k][1]+mon3[k][2]==3);
    for(int c=0;c<3;c++){ for(int i=0;i<27;i++) nx[i]=(acc[i]+c*G3[k][i])%3;
        dfs(k+1,nx, isdeg3 ? sig*3+c : sig); }
}

int main(void){
    /* monomials of RM(3,3), degree-3 ones last so the signature is built from them */
    for(int pass=0;pass<2;pass++) for(int a=0;a<27;a++){int e[3]={a%3,(a/3)%3,a/9}; int s=e[0]+e[1]+e[2];
        if(s>3) continue; if((s==3)!=(pass==1)) continue; memcpy(mon3[nm3],e,sizeof e); nm3++; }
    if(nm3!=17){printf("bad\n");return 1;}
    for(int k=0;k<17;k++) for(int p=0;p<27;p++){int y[3]={p%3,(p/3)%3,p/9}; int v=1; for(int t=0;t<3;t++) for(int j=0;j<mon3[k][t];j++) v*=y[t]; G3[k][p]=md(v);}
    u8 z[27]={0}; dfs(0,z,0);
    printf("RM(3,3) words of weight <= 12: %zu\n",nL);
    int wc[13]={0}; for(size_t i=0;i<nL;i++) wc[L[i].w]++; printf("  by weight:"); for(int w=0;w<=12;w++) if(wc[w]) printf(" %d:%d",w,wc[w]); printf("\n");
    /* RM(1,3): 81 affine functions */
    u8 A1[81][27]; for(int c=0;c<81;c++){int co[4]={c%3,(c/3)%3,(c/9)%3,c/27}; for(int p=0;p<27;p++){int y[3]={p%3,(p/3)%3,p/9}; A1[c][p]=md(co[0]+co[1]*y[0]+co[2]*y[1]+co[3]*y[2]);}}
    /* bucket by signature */
    int nsig=2187; int *cnt=calloc(nsig+1,sizeof(int)); for(size_t i=0;i<nL;i++) cnt[L[i].sig+1]++;
    for(int s=0;s<nsig;s++) cnt[s+1]+=cnt[s];
    size_t *ord=malloc(nL*sizeof(size_t)); int *pos=calloc(nsig,sizeof(int)); for(size_t i=0;i<nL;i++){int s=L[i].sig; ord[cnt[s]+pos[s]++]=i;}
    hset S; hinit(&S,1<<23);
    long long wtcount[82]={0};
    for(size_t ia=0;ia<nL;ia++){ word3*a=&L[ia]; if(a->w>8) continue; int s=a->sig;
        for(int jb=cnt[s];jb<cnt[s+1];jb++){ word3*b=&L[ord[jb]]; if(a->w+b->w>16) continue;
            for(int c=0;c<81;c++){ u8 e[27]; int we=0; for(int p=0;p<27;p++){ e[p]=md(-(int)a->v[p]-(int)b->v[p]-(int)A1[c][p]); we+=e[p]!=0; }
                int W=a->w+b->w+we; if(W>24) continue;
                u8 f[81]; const u8*sl[3]={a->v,b->v,e};
                for(int sh=0;sh<3;sh++){ for(int t=0;t<3;t++) memcpy(f+27*t,sl[(t+sh)%3],27); hadd(&S,pack(f)); }
            } } }
    for(size_t i=0;i<S.cap;i++) if(S.used[i]){u8 f[81]; unpack(S.t[i],f); int w=0; for(int p=0;p<81;p++) w+=f[p]!=0; wtcount[w]++;}
    printf("RM(3,4) words of weight <= 24 by weight:"); for(int w=0;w<=24;w++) if(wtcount[w]) printf(" %d:%lld",w,wtcount[w]); printf("\n");
    /* sanity: every stored word lies in RM(3,4): check against 50 parity checks (monomials of degree <= 4) */
    { int bad=0; for(size_t i=0;i<S.cap;i++) if(S.used[i]){u8 f[81]; unpack(S.t[i],f);
        for(int m=0;m<81;m++){int e[4]={m%3,(m/3)%3,(m/9)%3,m/27}; if(e[0]+e[1]+e[2]+e[3]>4) continue; int v=0;
            for(int p=0;p<81;p++){ if(!f[p]) continue; int y[4]={p%3,(p/3)%3,(p/9)%3,p/27}; int mv=1; for(int t=0;t<4;t++) for(int j=0;j<e[t];j++) mv*=y[t]; v+=f[p]*mv; }
            if(md(v)) {bad++;break;} } }
      printf("words failing the RM(3,4) parity check: %d\n",bad); }
    /* orbits under AGL(4,3) x {1,2} by BFS. Generators act on points. */
    int gen[6][81];
    for(int p=0;p<81;p++){ int y[4]={p%3,(p/3)%3,(p/9)%3,p/27}; int q[4];
        #define IDX(v) ((v)[0]+3*(v)[1]+9*(v)[2]+27*(v)[3])
        memcpy(q,y,sizeof q); q[0]=(q[0]+1)%3; gen[0][p]=IDX(q);                 /* translation */
        q[0]=y[1];q[1]=y[2];q[2]=y[3];q[3]=y[0]; gen[1][p]=IDX(q);                  /* 4-cycle */
        memcpy(q,y,sizeof q); q[0]=y[1]; q[1]=y[0]; gen[2][p]=IDX(q);              /* transposition */
        memcpy(q,y,sizeof q); q[0]=(2*y[0])%3; gen[3][p]=IDX(q);                   /* scaling */
        memcpy(q,y,sizeof q); q[0]=(y[0]+y[1])%3; gen[4][p]=IDX(q);                /* transvection */
        gen[5][p]=p; }
    const char*nm[2]={"N18","N24"};
    for(int which=0;which<2;which++){
        u8 f0[81]; for(int p=0;p<81;p++){int y[4]={p%3,(p/3)%3,(p/9)%3,p/27}; f0[p]= which==0? md((y[0]*y[0]-1)*y[1]) : md(y[0]*y[1]*y[2]);}
        hset O; hinit(&O,1<<21); key *Q=malloc(sizeof(key)*(1<<21)); size_t qh=0,qt=0; hadd(&O,pack(f0)); Q[qt++]=pack(f0);
        while(qh<qt){ u8 f[81],g[81]; unpack(Q[qh++],f);
            for(int k=0;k<6;k++){ for(int p=0;p<81;p++) g[p]= k==5 ? (2*f[p])%3 : f[gen[k][p]]; key K=pack(g); if(hadd(&O,K)) Q[qt++]=K; } }
        int w0=0; for(int p=0;p<81;p++) w0+=f0[p]!=0;
        size_t inS=0; for(size_t i=0;i<qt;i++) inS+=hhas(&S,Q[i]);
        printf("orbit of %s (weight %d): size %zu, contained in the found set: %zu; found words of that weight: %lld -> %s\n",
            nm[which],w0,qt,inS,wtcount[w0], (inS==qt && (long long)qt==wtcount[w0])?"CLASSIFIED (single orbit)":"NOT a single orbit");
        free(Q);
    }
    return 0;
}
