// Simulated annealing for a word of RM_3(r,m), r=2m-c, of exact target weight.
// Moves: f += s*h, h = random product of affine factors with degree <= r (so f stays in the code).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
int m,r,N,pw3[16]; unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)rs;}
static inline double ur(){return (rnd()&0xffffff)/16777216.0;}
void affine(signed char*l){int a[16],b=rnd()%3,nz=0;for(int t=0;t<m;t++){a[t]=rnd()%3;nz|=a[t];}if(!nz)a[rnd()%m]=1;
 for(int i=0;i<N;i++){int x=i,v=b;for(int t=0;t<m;t++){v+=a[t]*(x%3);x/=3;}l[i]=v%3;}}
void product(signed char*f){ // degree close to r: k indicators + affine factors
  static signed char l[200000]; for(int i=0;i<N;i++)f[i]=1; int d=0; int target=r-(int)(rnd()%3); if(target<0)target=0;
  while(d<target){ affine(l); if(d+2<=target && rnd()%4){for(int i=0;i<N;i++)f[i]=(f[i]*(1+2*l[i]*l[i]))%3;d+=2;}
    else{for(int i=0;i<N;i++)f[i]=(f[i]*l[i])%3;d+=1;} } }
int degree(const signed char*f){ static signed char c[200000]; memcpy(c,f,N);
  for(int t=0;t<m;t++){int s=pw3[t];for(int i=0;i<N;i++){if((i/s)%3)continue;int f0=c[i],f1=c[i+s],f2=c[i+2*s];
   c[i]=f0;c[i+s]=((f2-f1)%3+3)%3;c[i+2*s]=((-(f0+f1+f2))%3+3)%3;}}
  int d=-1;for(int i=0;i<N;i++)if(c[i]){int x=i,dd=0;for(int t=0;t<m;t++){dd+=x%3;x/=3;}if(dd>d)d=dd;}return d;}
int main(int argc,char**argv){m=atoi(argv[1]);int c=atoi(argv[2]);int tw=atoi(argv[3]);long long it=atoll(argv[4]);rs^=atoll(argv[5])*2654435761ULL;
 r=2*m-c;N=1;for(int t=0;t<m;t++){pw3[t]=N;N*=3;}
 signed char*f=malloc(N),*h=malloc(N),*g=malloc(N); product(f); int w=0;for(int i=0;i<N;i++)w+=f[i]!=0;
 double T=3.0; int best=1<<30;
 for(long long k=0;k<it;k++){ product(h); int s=1+rnd()%2; int nw=0; for(int i=0;i<N;i++){g[i]=(f[i]+s*h[i])%3; nw+=g[i]!=0;}
   if(nw==0) continue;
   int dE=abs(nw-tw)-abs(w-tw);
   if(dE<=0 || ur()<exp(-dE/T)){ memcpy(f,g,N); w=nw; }
   if(abs(w-tw)<best){best=abs(w-tw);}
   if(w==tw){ printf("FOUND m=%d c=%d w=%d deg=%d it=%lld\n",m,c,w,degree(f),k);
     FILE*o=fopen(argv[6],"w"); for(int i=0;i<N;i++)fputc('0'+f[i],o); fputc('\n',o); fclose(o); return 0;}
   T*=0.99999; if(T<0.3)T=3.0; }
 printf("notfound m=%d c=%d w=%d best_gap=%d\n",m,c,tw,best); return 1;}
