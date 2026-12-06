/* Program A: all weights <= 16 of C_4(4) = RM_3(4,4), exhaustively (no projection lemma, no classification input).
 * f(y,t) = g0(y) + t g1(y) + t^2 g2(y), y in F_3^3, with g2 in RM(2,3), g1 in RM(3,3), g0 in RM(4,3).
 * g2 runs over orbit representatives of RM(2,3) under AGL(3,3) x F_3^* (computed here by BFS; acting on y and scaling
 * f preserves RM(4,4) and weights). g1 runs over all 3^17 words of RM(3,3), pruned by |supp g2| + 2*#{y: g2=0,g1!=0}
 * <= 16 (valid lower bound on the weight). For each surviving (g2,g1), a DP over the 27 fibres, with state = syndrome of
 * g0 against RM(1,3) (the dual of RM(4,3)), gives the exact set of achievable weights <= 16.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static int md(int a){a%=3;return a<0?a+3:a;}
static int mon[27][3], nmon=0, deg[27];
static int MV[27][27]; /* MV[k][p] = monomial k at point p */
static uint64_t key27(const int*v){uint64_t k=0; for(int p=26;p>=0;p--) k=k*3+v[p]; return k;}
static int cmpu(const void*a,const void*b){uint64_t x=*(uint64_t*)a,y=*(uint64_t*)b; return x<y?-1:x>y;}
int main(void){
    for(int d=0;d<=6;d++) for(int a=0;a<27;a++){int e[3]={a%3,(a/3)%3,a/9}; if(e[0]+e[1]+e[2]!=d) continue; memcpy(mon[nmon],e,sizeof e); deg[nmon]=d; nmon++;}
    for(int k=0;k<27;k++) for(int p=0;p<27;p++){int y[3]={p%3,(p/3)%3,p/9}; int v=1; for(int t=0;t<3;t++) for(int j=0;j<mon[k][t];j++) v*=y[t]; MV[k][p]=md(v);}
    int n2=0,n3=0,n1=0; for(int k=0;k<27;k++){ if(deg[k]<=1) n1++; if(deg[k]<=2) n2++; if(deg[k]<=3) n3++; }
    if(n1!=4||n2!=10||n3!=17){printf("dims\n");return 1;}
    /* all RM(2,3) words */
    int N2=59049; uint64_t *keys=malloc(N2*sizeof(uint64_t)); int (*words)[27]=malloc(sizeof(int[27])*N2);
    for(int c=0;c<N2;c++){ int cc=c, v[27]={0}; for(int k=0;k<10;k++){int a=cc%3; cc/=3; if(a) for(int p=0;p<27;p++) v[p]=(v[p]+a*MV[k][p])%3;} memcpy(words[c],v,sizeof v); keys[c]=key27(v); }
    uint64_t *sk=malloc(N2*sizeof(uint64_t)); memcpy(sk,keys,N2*sizeof(uint64_t)); qsort(sk,N2,sizeof(uint64_t),cmpu);
    for(int i=1;i<N2;i++) if(sk[i]==sk[i-1]){printf("dup\n");return 1;}
    int wh[28]={0}; for(int c=0;c<N2;c++){int w=0; for(int p=0;p<27;p++) w+=words[c][p]!=0; wh[w]++;}
    printf("RM(2,3) weight distribution:"); for(int w=0;w<=27;w++) if(wh[w]) printf(" %d:%d",w,wh[w]); printf("\n");
    /* orbits by BFS; generators on points */
    int gen[5][27];
    for(int p=0;p<27;p++){int y[3]={p%3,(p/3)%3,p/9}, q[3];
        q[0]=(y[0]+1)%3;q[1]=y[1];q[2]=y[2]; gen[0][p]=q[0]+3*q[1]+9*q[2];
        q[0]=y[1];q[1]=y[2];q[2]=y[0]; gen[1][p]=q[0]+3*q[1]+9*q[2];
        q[0]=y[1];q[1]=y[0];q[2]=y[2]; gen[2][p]=q[0]+3*q[1]+9*q[2];
        q[0]=(2*y[0])%3;q[1]=y[1];q[2]=y[2]; gen[3][p]=q[0]+3*q[1]+9*q[2];
        q[0]=(y[0]+y[1])%3;q[1]=y[1];q[2]=y[2]; gen[4][p]=q[0]+3*q[1]+9*q[2]; }
    char *vis=calloc(N2,1); int *queue=malloc(N2*sizeof(int)); int reps[2000], orbsz[2000], nrep=0;
    #define FIND(k) ((int)(((uint64_t*)bsearch(&(k),sk,N2,sizeof(uint64_t),cmpu))-sk))
    int *pos=malloc(N2*sizeof(int)); for(int c=0;c<N2;c++){ uint64_t k=keys[c]; pos[FIND(k)]=c; }
    for(int s=0;s<N2;s++){ int c0=pos[s]; if(vis[s]) continue; int qh=0,qt=0; queue[qt++]=c0; vis[s]=1;
        while(qh<qt){ int c=queue[qh++]; for(int g=0;g<6;g++){ int v[27]; for(int p=0;p<27;p++) v[p]= g==5 ? (2*words[c][p])%3 : words[c][gen[g][p]];
                uint64_t k=key27(v); uint64_t*f=bsearch(&k,sk,N2,sizeof(uint64_t),cmpu); if(!f){printf("not closed\n");return 1;} int i=(int)(f-sk); if(!vis[i]){vis[i]=1; queue[qt++]=pos[i];} } }
        reps[nrep]=c0; orbsz[nrep]=qt; nrep++; }
    long long tot=0; for(int i=0;i<nrep;i++) tot+=orbsz[i];
    printf("orbits of RM(2,3): %d (total %lld)\n",nrep,tot);
    uint32_t found=0; long long survivors=0;
    for(int r=0;r<nrep;r++){ int *g2=words[reps[r]]; int w2=0; for(int p=0;p<27;p++) w2+=g2[p]!=0; if(w2>16) continue;
        uint32_t fr=0;
        /* enumerate all RM(3,3) words g1 via mixed-radix counter with incremental update */
        int dig[17]={0}; int g1[27]={0};
        for(long long it=0; it<129140163LL; it++){
            if(it){ int k=0; while(1){ dig[k]++; for(int p=0;p<27;p++) g1[p]=(g1[p]+MV[k][p])%3; if(dig[k]<3) break; dig[k]=0; k++; } }
            int lb=w2; for(int p=0;p<27;p++) if(!g2[p]&&g1[p]) lb+=2; if(lb>16) continue;
            survivors++;
            int cost[27][3]; for(int p=0;p<27;p++) for(int a=0;a<3;a++){int c=0; for(int t=0;t<3;t++) c+= md(a+t*g1[p]+t*t*g2[p])!=0; cost[p][a]=c;}
            uint32_t dp[81], nd[81]; memset(dp,0,sizeof dp); dp[0]=1;
            for(int p=0;p<27;p++){ memset(nd,0,sizeof nd);
                for(int s=0;s<81;s++){ if(!dp[s]) continue; int sv[4]={s%3,(s/3)%3,(s/9)%3,s/27};
                    for(int a=0;a<3;a++){ int t2[4]; for(int i=0;i<4;i++) t2[i]=(sv[i]+a*MV[i][p])%3; int ns=t2[0]+3*t2[1]+9*t2[2]+27*t2[3];
                        nd[ns] |= (dp[s]<<cost[p][a]) & 0x1FFFF; } }
                memcpy(dp,nd,sizeof dp); }
            fr|=dp[0];
        }
        found|=fr;
        printf(" rep %d (|g2|=%d, orbit %d): weights <=16 found:",r,w2,orbsz[r]); for(int w=0;w<=16;w++) if(fr>>w&1) printf(" %d",w); printf("\n"); fflush(stdout);
    }
    printf("survivors %lld\nALL weights <= 16 of RM_3(4,4):",survivors); for(int w=0;w<=16;w++) if(found>>w&1) printf(" %d",w); printf("\n");
    return 0;
}
