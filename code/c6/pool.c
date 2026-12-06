/* Pool search for low weights of C_c(m) = RM_3(2m-c, m).
 * 1. Collect distinct random product words (affine factors and (1 - l^2) factors, total degree <= r, so they lie in the
 *    code by construction) with weight <= WP.
 * 2. All pairwise sums a + s b (s = 1, 2) and random triples; record weights <= WMAX.
 * Every word recorded as the first witness of a weight is degree-checked by interpolation and saved.
 * Usage: pool m c poolsize triples seed outprefix
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
int m,r,N,pw3[16]; unsigned long long rs=0x9E3779B97F4A7C15ULL;
static inline unsigned rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)rs;}
int degree(const signed char *f){ static signed char c[200000]; memcpy(c,f,N);
  for(int t=0;t<m;t++){int s=pw3[t]; for(int i=0;i<N;i++){ if((i/s)%3) continue; int f0=c[i],f1=c[i+s],f2=c[i+2*s];
      c[i]=f0; c[i+s]=((f2-f1)%3+3)%3; c[i+2*s]=((-(f0+f1+f2))%3+3)%3; }}
  int d=-1; for(int i=0;i<N;i++) if(c[i]){int x=i,dd=0; for(int t=0;t<m;t++){dd+=x%3;x/=3;} if(dd>d)d=dd;} return d;}
void affine(signed char *l){ int a[16],b=rnd()%3,nz=0; for(int t=0;t<m;t++){a[t]=rnd()%3; nz|=a[t];} if(!nz)a[rnd()%m]=1;
  for(int i=0;i<N;i++){int x=i,v=b; for(int t=0;t<m;t++){v+=a[t]*(x%3);x/=3;} l[i]=v%3;}}
/* products biased to high degree (low weight): mostly (1-l^2) factors */
void product(signed char *f){ static signed char l[200000]; int c0=1+rnd()%2; for(int i=0;i<N;i++) f[i]=c0;
  int d=0, target=r-(int)(rnd()%2);
  while(d<target){ affine(l);
    if(d+2<=target && (rnd()%5)<3){ for(int i=0;i<N;i++) f[i]=(f[i]*(1+2*l[i]*l[i]))%3; d+=2; }
    else { for(int i=0;i<N;i++) f[i]=(f[i]*l[i])%3; d+=1; } } }
int wt(const signed char*f){int w=0;for(int i=0;i<N;i++)w+=f[i]!=0;return w;}
uint64_t hsh(const signed char*f){uint64_t h=1469598103934665603ULL; for(int i=0;i<N;i++){h^=(unsigned char)f[i]; h*=1099511628211ULL;} return h;}
int main(int argc,char**argv){ m=atoi(argv[1]); int c=atoi(argv[2]); int PS=atoi(argv[3]); long long TR=atoll(argv[4]); rs^=atoll(argv[5])*2654435761ULL; const char*out=argv[6];
  r=2*m-c; N=1; for(int t=0;t<m;t++){pw3[t]=N;N*=3;}
  int WP=4*(c%2? 2:1)*1; (void)WP; int WMAX=100, WPOOL=60;
  signed char **P=malloc(sizeof(signed char*)*PS); uint64_t *H=malloc(sizeof(uint64_t)*PS); int np=0; long long tries=0;
  signed char *f=malloc(N), *g=malloc(N);
  while(np<PS && tries<200000000LL){ tries++; product(f); int w=wt(f); if(w==0||w>WPOOL) continue;
    uint64_t h=hsh(f); int dup=0; for(int i=0;i<np;i++) if(H[i]==h){dup=1;break;} if(dup) continue;
    P[np]=malloc(N); memcpy(P[np],f,N); H[np]=h; np++; }
  int seen[200]={0}; for(int i=0;i<np;i++){int w=wt(P[i]); if(w<=WMAX) seen[w]=1;}
  fprintf(stderr,"pool %d words after %lld tries\n",np,tries);
  FILE*o=fopen(out,"w");
  #define RECORD(vec,w) do{ if((w)<=WMAX && !seen[w]){ if(degree(vec)<=r){ seen[w]=1; fprintf(o,"%d ",w); for(int q=0;q<N;q++) fputc('0'+(vec)[q],o); fputc('\n',o); fflush(o);} else fprintf(stderr,"DEGREE BUG\n"); } }while(0)
  for(int i=0;i<np;i++) for(int j=i+1;j<np;j++) for(int s=1;s<=2;s++){ int w=0; for(int q=0;q<N;q++){ g[q]=(P[i][q]+s*P[j][q])%3; w+=g[q]!=0; } RECORD(g,w); }
  for(long long t=0;t<TR;t++){ int i=rnd()%np,j=rnd()%np,k=rnd()%np; int s=1+rnd()%2,u=1+rnd()%2; int w=0;
    for(int q=0;q<N;q++){ g[q]=(P[i][q]+s*P[j][q]+u*P[k][q])%3; w+=g[q]!=0; } RECORD(g,w); }
  fclose(o);
  printf("m=%d c=%d pool=%d weights<=%d:",m,c,np,WMAX); for(int w=0;w<=WMAX;w++) if(seen[w]) printf(" %d",w); printf("\n");
  return 0; }
