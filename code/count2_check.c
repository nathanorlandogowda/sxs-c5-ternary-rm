// Independent check (different method: direct enumeration) of the two-moment counting contradiction for w=19..23.
#include <stdio.h>
int W3(int k){return k==6||k>=8;} int W4(int k){return k==9||k==12||k>=15;}
int main(){ for(int w=19;w<=23;w++){ int s2[64],np=0;
  for(int a=0;a<=w;a++)for(int b=a;b<=w;b++){int c=w-a-b; if(c<b)continue;
    int ok = a==0 ? (b>0&&W4(b)&&W4(c)) : (W3(a)&&W3(b)&&W3(c)); if(ok) s2[np++]=a*a+b*b+c*c; }
  int anyfeas=0;
  for(int D=3; D<w && D<=14; D++){ long long P=1; for(int i=0;i<D;i++)P*=3; P=(P-1)/2; long long p1=(P-1)/3;
    long long Q=(long long)w*(w-1)*p1 + w*P; int feas=0;
    if(np==1) feas = (s2[0]*P==Q);
    else if(np==2){ for(long long n=0;n<=P;n++) if(s2[0]*n+s2[1]*(P-n)==Q){feas=1;break;} }
    else if(np>0){ printf("unexpected np=%d\n",np); }
    if(feas){printf("w=%d D=%d FEASIBLE\n",w,D);anyfeas=1;} }
  printf("w=%d partitions=%d  feasible for some D<=14: %s\n",w,np,anyfeas?"YES":"no"); } }
