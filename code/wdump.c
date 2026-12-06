// Search weights of RM_3(r,m) (r = 2m-c). Words built as random products of affine factors / "indicator" factors
// (1 - l^2), plus sums of two such products, with total degree <= r; then random local moves adding a random product of
// small degree. Degree of every recorded word is verified exactly by ternary interpolation.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int m,r,N; unsigned long long rs=0x9E3779B97F4A7C15ULL;
static inline unsigned rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)rs;}
int pw3[16];
int degree(const signed char *f){ // max total degree of reduced polynomial
  static signed char c[59049]; memcpy(c,f,N);
  for(int t=0;t<m;t++){int s=pw3[t]; for(int i=0;i<N;i++){ if((i/s)%3) continue; int f0=c[i],f1=c[i+s],f2=c[i+2*s];
      c[i]=f0; c[i+s]=((f2-f1)%3+3)%3; c[i+2*s]=((-(f0+f1+f2))%3+3)%3; }}
  int d=-1; for(int i=0;i<N;i++) if(c[i]){int x=i,dd=0; for(int t=0;t<m;t++){dd+=x%3;x/=3;} if(dd>d)d=dd;} return d;}
void affine(signed char *l){ // random nonconstant affine function values
  int a[16],b=rnd()%3,nz=0; for(int t=0;t<m;t++){a[t]=rnd()%3; nz|=a[t];} if(!nz)a[rnd()%m]=1;
  for(int i=0;i<N;i++){int x=i,v=b; for(int t=0;t<m;t++){v+=a[t]*(x%3);x/=3;} l[i]=v%3;}}
void product(signed char *f,int deg){ // random product with total degree exactly <= deg
  for(int i=0;i<N;i++)f[i]=1+(rnd()%2); // nonzero constant start? use constant
  int c0=1+rnd()%2; for(int i=0;i<N;i++)f[i]=c0;
  signed char l[59049]; int d=0;
  while(d<deg){ int kind=rnd()%3; affine(l);
    if(kind==0 && d+2<=deg){ for(int i=0;i<N;i++) f[i]=(f[i]*(1+2*l[i]*l[i]))%3; d+=2; } // (1 - l^2) = 1 + 2 l^2
    else { int sh=rnd()%3; for(int i=0;i<N;i++) f[i]=(f[i]*((l[i]+sh)%3))%3; d+=1; } }
}
int wt(const signed char*f){int w=0;for(int i=0;i<N;i++)w+=f[i]!=0;return w;}
int main(int argc,char**argv){ m=atoi(argv[1]); int c=atoi(argv[2]); long long iters=atoll(argv[3]); rs^=atoll(argv[4]);
  r=2*m-c; N=1; for(int t=0;t<m;t++){pw3[t]=N;N*=3;}
  static char seen[60000]; FILE*out=fopen(argv[5],"w"); signed char f[59049],g[59049];
  for(long long it=0;it<iters;it++){
    int d1=rnd()%(r+1); product(f,d1);
    int mode=rnd()%3;
    if(mode>=1){ product(g,rnd()%(r+1)); int s=1+rnd()%2; for(int i=0;i<N;i++) f[i]=(f[i]+s*g[i])%3; }
    if(mode==2){ product(g,rnd()%(r+1)); for(int i=0;i<N;i++) f[i]=(f[i]+g[i])%3; }
    int w=wt(f); if(seen[w]) continue;
    if(degree(f)<=r){ seen[w]=1; fprintf(out,"%d ",w); for(int i=0;i<N;i++) fputc(48+f[i],out); fputc(10,out);} 
  }
  printf("m=%d c=%d r=%d weights:",m,c,r); for(int w=0;w<=N;w++) if(seen[w]) printf(" %d",w); printf("\nmissing in [1,%d]:",N); for(int w=1;w<=N;w++) if(!seen[w]) printf(" %d",w); printf("\n");}
