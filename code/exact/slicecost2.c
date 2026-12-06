/* Independent implementation (C) of the exact search in slicecost.py, with different algorithms:
 *  - outside g1 patterns: brute-force combinations, consistency tested with the left null space;
 *  - g0: for each query, the linear system G x = s (G = H2[:,T2]*diag(g2)) is solved by elimination, and every
 *    solution x in F_3^{T2} is enumerated and tested for integer sum R (no syndrome tables).
 * Usage: slicecost2 w {18|24}
 * Prints the number of weight-w words found (with projection g2 = N18 or N24) and verifies any hit directly.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int P4[81][4];
static int H3[31][81], H2[15][81], H4[50][81];
static int md(int a){a%=3; return a<0?a+3:a;}
static int inv3(int a){return a==1?1:2;}

static int build(int (*H)[81], int maxdeg){
    int r=0;
    for(int a=0;a<81;a++){ int e[4],x=a,s=0; for(int t=0;t<4;t++){e[t]=x%3;x/=3;s+=e[t];}
        if(s>maxdeg) continue;
        for(int p=0;p<81;p++){ int v=1; for(int t=0;t<4;t++){ for(int k=0;k<e[t];k++) v*=P4[p][t]; } H[r][p]=md(v); }
        r++; }
    return r;
}

/* Gaussian elimination on an nr x nc matrix (row-major, stride nc); returns rank, pivots in piv[] */
static int rref(int *A,int nr,int nc,int *piv){
    int r=0;
    for(int c=0;c<nc && r<nr;c++){
        int p=-1; for(int i=r;i<nr;i++) if(A[i*nc+c]){p=i;break;}
        if(p<0) continue;
        if(p!=r) for(int j=0;j<nc;j++){int t=A[r*nc+j];A[r*nc+j]=A[p*nc+j];A[p*nc+j]=t;}
        int iv=inv3(A[r*nc+c]); for(int j=0;j<nc;j++) A[r*nc+j]=md(A[r*nc+j]*iv);
        for(int i=0;i<nr;i++) if(i!=r && A[i*nc+c]){ int f=A[i*nc+c]; for(int j=0;j<nc;j++) A[i*nc+j]=md(A[i*nc+j]-f*A[r*nc+j]); }
        piv[r++]=c;
    }
    return r;
}

static int T2[81],nT,Out[81],nO,g2[81];
static int Pm[31][31],nP;          /* left null space rows of A=H3[:,T2] (as combos of H3 rows) */
static int Mo[31][81];             /* Mo = Pm * H3[:,Out] */
static int K0[81][81],k0;          /* kernel basis of A (vectors over T2) */
static int Gm[15][81];             /* G = H2[:,T2]*diag(g2) */
static int GN[81][81],gd;          /* nullspace basis of G */
static long long nq=0,nhits=0,ng1=0;
static int W,E;

/* solve A z = b for A = H3[:,T2]; returns 1 and z if consistent */
static int solveA(const int *b,int *z){
    int nc=nT+1; int *A=malloc(sizeof(int)*31*nc); int piv[82];
    for(int i=0;i<31;i++){ for(int j=0;j<nT;j++) A[i*nc+j]=H3[i][T2[j]]; A[i*nc+nT]=md(b[i]); }
    int r=rref(A,31,nc,piv); int ok=1;
    for(int i=0;i<r;i++) if(piv[i]==nT) ok=0;
    memset(z,0,sizeof(int)*nT);
    if(ok) for(int i=0;i<r;i++) z[piv[i]]=A[i*nc+nT];
    free(A); return ok;
}
/* solve G x = s; enumerate all solutions, count those with integer sum R; return count */
static long long solveG_count(const int *s,int R,int *xout){
    int nc=nT+1; int A[15*82]; int piv[82];
    for(int i=0;i<15;i++){ for(int j=0;j<nT;j++) A[i*nc+j]=Gm[i][j]; A[i*nc+nT]=md(s[i]); }
    int r=rref(A,15,nc,piv);
    for(int i=0;i<r;i++) if(piv[i]==nT) return 0;
    int x0[81]; memset(x0,0,sizeof x0); for(int i=0;i<r;i++) x0[piv[i]]=A[i*nc+nT];
    long long cnt=0; long long tot=1; for(int i=0;i<gd;i++) tot*=3;
    for(long long c=0;c<tot;c++){
        long long cc=c; int x[81]; memcpy(x,x0,sizeof(int)*nT);
        for(int i=0;i<gd;i++){ int a=cc%3; cc/=3; if(a) for(int j=0;j<nT;j++) x[j]=md(x[j]+a*GN[i][j]); }
        int sum=0; for(int j=0;j<nT;j++) sum+=x[j];
        if(sum==R){ cnt++; if(xout) memcpy(xout,x,sizeof(int)*nT); }
    }
    return cnt;
}

static int degree5(const int *f){ /* exact degree of a function on F_3^5 via butterfly */
    int c[243]; memcpy(c,f,sizeof c); int pw=1;
    for(int t=0;t<5;t++){ for(int i=0;i<243;i++){ if((i/pw)%3) continue; int f0=c[i],f1=c[i+pw],f2=c[i+2*pw];
            c[i]=f0; c[i+pw]=md(f2-f1); c[i+2*pw]=md(-(f0+f1+f2)); } pw*=3; }
    int d=-1; for(int i=0;i<243;i++) if(c[i]){int x=i,s=0;for(int t=0;t<5;t++){s+=x%3;x/=3;} if(s>d)d=s;}
    return d;
}

static void process_g1(const int *g1){
    ng1++;
    int base[81]; memset(base,0,sizeof base);
    for(int j=0;j<nT;j++){int y=T2[j]; base[y]=md(g2[y]*(g1[y]*g1[y]-1));}
    int O1[81],j1=0; for(int o=0;o<nO;o++) if(g1[Out[o]]) O1[j1++]=o;
    int rest[81],nr=0; for(int o=0;o<nO;o++) if(!g1[Out[o]]) rest[nr++]=o;
    for(int j0=0; 2*j1+3*j0<=E; j0++){
        int R=E-2*j1-3*j0;
        /* choose O0 (j0 <= 2) and values, and values on O1 */
        int idx[3]={0,0,0};
        long long nO0combos=1;
        /* iterate combinations of size j0 from rest */
        int comb[3]; for(int i=0;i<j0;i++) comb[i]=i;
        while(1){
            if(j0>0 && comb[j0-1]>=nr) break;
            int nv0=1<<j0; int nv1=1; for(int i=0;i<j1;i++) nv1*=3;
            for(int a=0;a<nv0;a++) for(int b=0;b<nv1;b++){
                int g0[81]; memcpy(g0,base,sizeof g0);
                for(int i=0;i<j0;i++) g0[Out[rest[comb[i]]]]=((a>>i)&1)?2:1;
                int bb=b; for(int i=0;i<j1;i++){ g0[Out[O1[i]]]=bb%3; bb/=3; }
                int s[15]; for(int i=0;i<15;i++){ int v=0; for(int p=0;p<81;p++) v+=H2[i][p]*g0[p]; s[i]=md(-v); }
                nq++;
                int x[81];
                long long c=solveG_count(s,R,x);
                if(c){ nhits+=c;
                    /* verify one hit directly */
                    int G0[81]; memcpy(G0,g0,sizeof G0); for(int j=0;j<nT;j++) G0[T2[j]]=md(G0[T2[j]]+g2[T2[j]]*x[j]);
                    int f[243],wt=0; for(int i=0;i<243;i++){int y=i%81,t=i/81; f[i]=md(G0[y]+t*g1[y]+t*t*g2[y]); wt+=f[i]!=0;}
                    if(nhits==c) printf("   hit: weight %d degree %d\n",wt,degree5(f));
                }
            }
            if(j0==0) break;
            /* next combination */
            int i=j0-1; while(i>=0 && comb[i]==nr-j0+i) i--; if(i<0) break; comb[i]++; for(int k=i+1;k<j0;k++) comb[k]=comb[k-1]+1;
        }
        (void)idx; (void)nO0combos;
    }
}

int main(int argc,char**argv){
    W=atoi(argv[1]); int typ=atoi(argv[2]);
    for(int p=0;p<81;p++){int x=p; for(int t=0;t<4;t++){P4[p][t]=x%3;x/=3;}}
    if(build(H3,3)!=31||build(H2,2)!=15||build(H4,4)!=50){printf("bad dims\n");return 1;}
    for(int p=0;p<81;p++){ int*y=P4[p]; g2[p]= typ==18 ? md((y[0]*y[0]-1)*y[1]) : md(y[0]*y[1]*y[2]); }
    for(int i=0;i<50;i++){int v=0; for(int p=0;p<81;p++) v+=H4[i][p]*g2[p]; if(md(v)){printf("g2 not in RM(3,4)\n");return 1;}}
    nT=nO=0; for(int p=0;p<81;p++){ if(g2[p]) T2[nT++]=p; else Out[nO++]=p; }
    E=W-nT; if(E<0){printf("w=%d N%d: E<0, nothing\n",W,typ);return 0;}
    int J1=E/2;
    /* left null space of A: reduce [A^T]?? use [A | I]: rows of I where A-part zero after elimination */
    { int nc=nT+31; int *A=calloc(31*nc,sizeof(int)); int piv[200];
      for(int i=0;i<31;i++){ for(int j=0;j<nT;j++) A[i*nc+j]=H3[i][T2[j]]; A[i*nc+nT+i]=1; }
      /* eliminate only on the first nT columns */
      int r=0;
      for(int c=0;c<nT && r<31;c++){ int p=-1; for(int i=r;i<31;i++) if(A[i*nc+c]){p=i;break;} if(p<0) continue;
        if(p!=r) for(int j=0;j<nc;j++){int t=A[r*nc+j];A[r*nc+j]=A[p*nc+j];A[p*nc+j]=t;}
        int iv=inv3(A[r*nc+c]); for(int j=0;j<nc;j++) A[r*nc+j]=md(A[r*nc+j]*iv);
        for(int i=0;i<31;i++) if(i!=r && A[i*nc+c]){int f=A[i*nc+c]; for(int j=0;j<nc;j++) A[i*nc+j]=md(A[i*nc+j]-f*A[r*nc+j]);}
        r++; }
      nP=31-r; for(int i=0;i<nP;i++) for(int j=0;j<31;j++) Pm[i][j]=A[(r+i)*nc+nT+j];
      free(A); (void)piv;
      for(int i=0;i<nP;i++) for(int o=0;o<nO;o++){ int v=0; for(int j=0;j<31;j++) v+=Pm[i][j]*H3[j][Out[o]]; Mo[i][o]=md(v); }
      /* sanity: Pm * A == 0 */
      for(int i=0;i<nP;i++) for(int c=0;c<nT;c++){int v=0; for(int j=0;j<31;j++) v+=Pm[i][j]*H3[j][T2[c]]; if(md(v)){printf("left null bug\n");return 1;}}
    }
    /* kernel of A */
    { int A[31*81]; int piv[81]; for(int i=0;i<31;i++) for(int j=0;j<nT;j++) A[i*nT+j]=H3[i][T2[j]];
      int r=rref(A,31,nT,piv); int isp[81]={0}; for(int i=0;i<r;i++) isp[piv[i]]=1; k0=0;
      for(int f=0;f<nT;f++) if(!isp[f]){ memset(K0[k0],0,sizeof(int)*nT); K0[k0][f]=1; for(int i=0;i<r;i++) K0[k0][piv[i]]=md(-A[i*nT+f]); k0++; } }
    /* G and its nullspace */
    for(int i=0;i<15;i++) for(int j=0;j<nT;j++) Gm[i][j]=md(H2[i][T2[j]]*g2[T2[j]]);
    { int A[15*81]; int piv[81]; memcpy(A,Gm,0); for(int i=0;i<15;i++) for(int j=0;j<nT;j++) A[i*nT+j]=Gm[i][j];
      int r=rref(A,15,nT,piv); int isp[81]={0}; for(int i=0;i<r;i++) isp[piv[i]]=1; gd=0;
      for(int f=0;f<nT;f++) if(!isp[f]){ memset(GN[gd],0,sizeof(int)*nT); GN[gd][f]=1; for(int i=0;i<r;i++) GN[gd][piv[i]]=md(-A[i*nT+f]); gd++; } }
    printf("w=%d N%d: |T2|=%d E=%d leftnull=%d dimK0=%d dimker(G)=%d\n",W,typ,nT,E,nP,k0,gd);
    /* brute-force outside patterns of size j1<=J1 */
    long long npat=0;
    for(int j1=0;j1<=J1;j1++){
        int comb[8]; for(int i=0;i<j1;i++) comb[i]=i;
        while(1){
            if(j1>0 && comb[j1-1]>=nO) break;
            int nv=1<<j1;
            for(int a=0;a<nv;a++){
                int u[81]={0}; for(int i=0;i<j1;i++) u[comb[i]]=((a>>i)&1)?2:1;
                int ok=1; for(int i=0;i<nP && ok;i++){int v=0; for(int i2=0;i2<j1;i2++) v+=Mo[i][comb[i2]]*u[comb[i2]]; if(md(v)) ok=0;}
                if(!ok) continue;
                npat++;
                int b[31]; for(int i=0;i<31;i++){int v=0; for(int i2=0;i2<j1;i2++) v+=H3[i][Out[comb[i2]]]*u[comb[i2]]; b[i]=md(-v);}
                int z0[81]; if(!solveA(b,z0)){printf("inconsistent?\n");return 1;}
                long long tot=1; for(int i=0;i<k0;i++) tot*=3;
                for(long long c=0;c<tot;c++){
                    long long cc=c; int z[81]; memcpy(z,z0,sizeof(int)*nT);
                    for(int i=0;i<k0;i++){int aa=cc%3; cc/=3; if(aa) for(int j=0;j<nT;j++) z[j]=md(z[j]+aa*K0[i][j]);}
                    int g1[81]={0}; for(int j=0;j<nT;j++) g1[T2[j]]=z[j]; for(int i=0;i<j1;i++) g1[Out[comb[i]]]=u[comb[i]];
                    for(int i=0;i<31;i++){int v=0; for(int p=0;p<81;p++) v+=H3[i][p]*g1[p]; if(md(v)){printf("g1 not in RM(4,4)\n");return 1;}}
                    process_g1(g1);
                }
            }
            if(j1==0) break;
            int i=j1-1; while(i>=0 && comb[i]==nO-j1+i) i--; if(i<0) break; comb[i]++; for(int k=i+1;k<j1;k++) comb[k]=comb[k-1]+1;
        }
    }
    printf("   outside patterns=%lld g1=%lld queries=%lld solutions=%lld\n",npat,ng1,nq,nhits);
    return 0;
}
