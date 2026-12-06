// Two-slice search: word of RM_3(2m-5,m) vanishing on x_m=0 with slices u (x_m=1) and v=y-u (x_m=2),
// u in RM_3(2m'-4,m'), y in RM_3(2m'-5,m'), m'=m-1. Weight = |u|+|y-u|. u,y random products / sums of products.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int m,N,pw3[16]; unsigned long long rs=1234567;
static inline unsigned rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)rs;}
void affine(signed char*l){int a[16],b=rnd()%3,nz=0;for(int t=0;t<m;t++){a[t]=rnd()%3;nz|=a[t];}if(!nz)a[rnd()%m]=1;
 for(int i=0;i<N;i++){int x=i,v=b;for(int t=0;t<m;t++){v+=a[t]*(x%3);x/=3;}l[i]=v%3;}}
void product(signed char*f,int deg){static signed char l[60000];for(int i=0;i<N;i++)f[i]=1;int d=0;
 int target=deg-(int)(rnd()%2);
 while(d<target){affine(l);if(d+2<=target&&rnd()%3){for(int i=0;i<N;i++)f[i]=(f[i]*(1+2*l[i]*l[i]))%3;d+=2;}
  else{for(int i=0;i<N;i++)f[i]=(f[i]*l[i])%3;d+=1;}}}
int main(int argc,char**argv){ int M=atoi(argv[1]); m=M-1; long long it=atoll(argv[2]); rs^=atoll(argv[3]);
 N=1;for(int t=0;t<m;t++){pw3[t]=N;N*=3;} int r4=2*m-4,r5=2*m-5;
 static signed char u[60000],y[60000],h[60000]; static long long cnt[64];
 for(long long k=0;k<it;k++){
   product(u,r4); if(rnd()%2){product(h,r4);int s=1+rnd()%2;for(int i=0;i<N;i++)u[i]=(u[i]+s*h[i])%3;}
   product(y,r5); if(rnd()%2){product(h,r5);int s=1+rnd()%2;for(int i=0;i<N;i++)y[i]=(y[i]+s*h[i])%3;}
   int wu=0,wv=0; for(int i=0;i<N;i++){wu+=u[i]!=0; wv+=((y[i]-u[i]+3)%3)!=0;}
   int w=wu+wv; if(wu&&wv&&w<64){ if(!cnt[w]) printf("w=%d (|u|=%d,|v|=%d)\n",w,wu,wv); cnt[w]++; }
 }
 printf("M=%d counts:",M); for(int w=0;w<64;w++) if(cnt[w]) printf(" %d:%lld",w,cnt[w]); printf("\n"); }
