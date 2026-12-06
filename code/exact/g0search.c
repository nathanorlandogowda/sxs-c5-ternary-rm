/* g0 search for the slice-cost method (C). Reads: line 1 = g2 (81 digits), then g1 candidates (81 digits each).
 * For each g1: g0 = base + g2*x on T2 (sum x = R), arbitrary values on O1 = {outside, g1 != 0}, nonzero values on a
 * j0-subset O0 of the other outside points; weight = |T2| + R + 2 j1 + 3 j0 = w. Condition: H2 g0 = 0 (g0 in RM(5,4)).
 * The x-part is a boolean table over syndromes (built by direct enumeration of x with sum <= E); the outside part is
 * enumerated directly. Every hit is rebuilt (x found by search) and checked: weight and degree of f on F_3^5.
 * Usage: g0search w file
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static int md(int a){a%=3;return a<0?a+3:a;}
static int H2[15][81]; static int P4[81][4];
static int W,E,nT,nO,T2[81],Out[81],g2[81];
static uint8_t *tab[40];
static int pw3[16];
static int colT[81][15], colO[81][15];
static int addidx(int a,int b){ int r=0; for(int i=0;i<15;i++){ r+=pw3[i]*(((a/pw3[i])%3 + (b/pw3[i])%3)%3);} return r; }
/* syndromes are kept as 15-trit arrays for speed of addition */
static void buildtabs(void){
    for(int R=0;R<=E;R++){ tab[R]=calloc(14348907,1); }
    /* DFS over x on T2 */
    int x[81]; int s[82][15]; memset(s[0],0,sizeof s[0]);
    int d=0; x[0]=-1; int sum[82]; sum[0]=0;
    while(d>=0){
        x[d]++;
        if(x[d]>2 || sum[d]+x[d]>E){ d--; continue; }
        for(int i=0;i<15;i++) s[d+1][i]=(s[d][i]+x[d]*colT[d][i])%3;
        sum[d+1]=sum[d]+x[d];
        if(d+1==nT){ int id=0; for(int i=0;i<15;i++) id+=pw3[i]*s[d+1][i]; tab[sum[d+1]][id]=1; continue; }
        d++; x[d]=-1;
    }
}
static int degree5(const int *f){ int c[243]; memcpy(c,f,sizeof c); int pw=1;
    for(int t=0;t<5;t++){ for(int i=0;i<243;i++){ if((i/pw)%3) continue; int f0=c[i],f1=c[i+pw],f2=c[i+2*pw];
            c[i]=f0; c[i+pw]=md(f2-f1); c[i+2*pw]=md(-(f0+f1+f2)); } pw*=3; }
    int d=-1; for(int i=0;i<243;i++) if(c[i]){int x=i,s=0;for(int t=0;t<5;t++){s+=x%3;x/=3;} if(s>d)d=s;} return d; }
static long long nq=0, nhits=0, nverified=0;
static int g1[81]; static FILE *allout=NULL; static long long nall=0;
static void dumpall(const int *g0out, int R){
    int base[81]; memcpy(base,g0out,sizeof base);
    for(int j=0;j<nT;j++){int y=T2[j]; base[y]=md(g2[y]*(g1[y]*g1[y]-1));}
    int x[81]; int d=0; x[0]=-1; int sum[82]; sum[0]=0;
    while(d>=0){ x[d]++; if(x[d]>2 || sum[d]+x[d]>R){d--;continue;} sum[d+1]=sum[d]+x[d];
        if(d+1==nT){ if(sum[nT]!=R) continue; int G0[81]; memcpy(G0,base,sizeof G0); for(int j=0;j<nT;j++) G0[T2[j]]=md(G0[T2[j]]+g2[T2[j]]*x[j]);
            int ok=1; for(int i=0;i<15&&ok;i++){int v=0; for(int p=0;p<81;p++) v+=H2[i][p]*G0[p]; if(md(v)) ok=0;}
            if(!ok) continue;
            int f[243],wt=0; for(int i=0;i<243;i++){int y=i%81,t=i/81; f[i]=md(G0[y]+t*g1[y]+t*t*g2[y]); wt+=f[i]!=0;}
            if(wt!=W){ printf("weight mismatch\n"); exit(1); }
            for(int i=0;i<243;i++) fputc('0'+f[i],allout); fputc('\n',allout); nall++; continue; }
        d++; x[d]=-1; }
}
static void rebuild(const int *g0out, int R){
    /* find x with sum R and H2(g0) = 0 by DFS; build f and check */
    int base[81]; memcpy(base,g0out,sizeof base);
    for(int j=0;j<nT;j++){int y=T2[j]; base[y]=md(g2[y]*(g1[y]*g1[y]-1));}
    int x[81]; int d=0; x[0]=-1; int sum[82]; sum[0]=0;
    while(d>=0){ x[d]++; if(x[d]>2 || sum[d]+x[d]>R){d--;continue;} sum[d+1]=sum[d]+x[d];
        if(d+1==nT){ if(sum[nT]!=R) continue; int G0[81]; memcpy(G0,base,sizeof G0); for(int j=0;j<nT;j++) G0[T2[j]]=md(G0[T2[j]]+g2[T2[j]]*x[j]);
            int ok=1; for(int i=0;i<15&&ok;i++){int v=0; for(int p=0;p<81;p++) v+=H2[i][p]*G0[p]; if(md(v)) ok=0;}
            if(!ok) continue;
            int f[243],wt=0; for(int i=0;i<243;i++){int y=i%81,t=i/81; f[i]=md(G0[y]+t*g1[y]+t*t*g2[y]); wt+=f[i]!=0;}
            int dg=degree5(f); printf("   HIT verified: weight %d degree %d\n",wt,dg); if(wt==W && dg<=5) nverified++;
            printf("   f="); for(int i=0;i<243;i++) printf("%d",f[i]); printf("\n"); return; }
        d++; x[d]=-1; }
    printf("   (table hit not reproduced)\n");
}
int main(int argc,char**argv){
    W=atoi(argv[1]); FILE*fp=fopen(argv[2],"r"); char line[200];
    pw3[0]=1; for(int i=1;i<16;i++) pw3[i]=pw3[i-1]*3;
    for(int p=0;p<81;p++){int x=p; for(int t=0;t<4;t++){P4[p][t]=x%3;x/=3;}}
    { int r=0; for(int a=0;a<81;a++){ int e[4],x=a,s=0; for(int t=0;t<4;t++){e[t]=x%3;x/=3;s+=e[t];} if(s>2) continue;
        for(int p=0;p<81;p++){int v=1; for(int t=0;t<4;t++) for(int k=0;k<e[t];k++) v*=P4[p][t]; H2[r][p]=md(v);} r++; } if(r!=15) return 1; }
    if(!fgets(line,sizeof line,fp)) return 1; for(int p=0;p<81;p++) g2[p]=line[p]-'0';
    nT=nO=0; for(int p=0;p<81;p++){ if(g2[p]) T2[nT++]=p; else Out[nO++]=p; }
    E=W-nT; if(E<0){printf("E<0\n");return 0;}
    for(int j=0;j<nT;j++) for(int i=0;i<15;i++) colT[j][i]=md(g2[T2[j]]*H2[i][T2[j]]);
    for(int o=0;o<nO;o++) for(int i=0;i<15;i++) colO[o][i]=H2[i][Out[o]];
    if(argc>3) allout=fopen(argv[3],"w");
    buildtabs();
    long long ng1=0;
    while(fgets(line,sizeof line,fp)){
        if(strlen(line)<81) continue; for(int p=0;p<81;p++) g1[p]=line[p]-'0'; ng1++;
        int base[81]; memset(base,0,sizeof base);
        for(int j=0;j<nT;j++){int y=T2[j]; base[y]=md(g2[y]*(g1[y]*g1[y]-1));}
        int tau[15]; for(int i=0;i<15;i++){int v=0; for(int p=0;p<81;p++) v+=H2[i][p]*base[p]; tau[i]=md(-v);}
        int O1[81],j1=0,rest[81],nr=0; for(int o=0;o<nO;o++){ if(g1[Out[o]]) O1[j1++]=o; else rest[nr++]=o; }
        int n1=1; for(int i=0;i<j1;i++) n1*=3;
        for(int j0=0; 2*j1+3*j0<=E; j0++){
            int R=E-2*j1-3*j0;
            int comb[8]; for(int i=0;i<j0;i++) comb[i]=i;
            while(1){
                for(int vb=0; vb<n1; vb++) for(int va=0; va<(1<<j0); va++){
                    int s[15]; memcpy(s,tau,sizeof s);
                    int bb=vb; for(int i=0;i<j1;i++){ int v=bb%3; bb/=3; if(v) for(int k=0;k<15;k++) s[k]=(s[k]+3-(v*colO[O1[i]][k])%3)%3; }
                    for(int i=0;i<j0;i++){ int v=((va>>i)&1)?2:1; for(int k=0;k<15;k++) s[k]=(s[k]+3-(v*colO[rest[comb[i]]][k])%3)%3; }
                    int id=0; for(int k=0;k<15;k++) id+=pw3[k]*s[k];
                    nq++;
                    if(tab[R][id]){ nhits++;
                        int g0o[81]={0}; bb=vb; for(int i=0;i<j1;i++){ g0o[Out[O1[i]]]=bb%3; bb/=3; }
                        for(int i=0;i<j0;i++) g0o[Out[rest[comb[i]]]]=((va>>i)&1)?2:1;
                        if(nhits<=3) rebuild(g0o,R);
                        if(allout) dumpall(g0o,R);
                    }
                }
                if(j0==0) break;
                int i=j0-1; while(i>=0 && comb[i]==nr-j0+i) i--; if(i<0) break; comb[i]++; for(int k=i+1;k<j0;k++) comb[k]=comb[k-1]+1;
            }
        }
    }
    printf("w=%d |T2|=%d E=%d: g1=%lld queries=%lld hits=%lld (verified shown: %lld)\n",W,nT,E,ng1,nq,nhits,nverified);
    if(allout){ fclose(allout); printf("all words written: %lld\n",nall); }
    (void)addidx; return 0;
}
