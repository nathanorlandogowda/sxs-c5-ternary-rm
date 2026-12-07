/* Positive control for comp.h (complete_fast), as selftest7.c: real words f of RM_3(8,7) (products of degree 7-8 and
 * sums of two), random invertible linear map; whenever e7 carries exactly one pair, g2 = -(sum over the e7 line) must
 * be completed (eq mode if the pair is equal, opp if opposite) and every hit must verify. Usage: ctl4 seed nwords */
#include "common.h"
#include "comp.h"
static unsigned long long rs=0x9E3779B97F4A7C15ULL; static unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)rs; }
static void aff7(signed char *l){ int a[7],b=rnd()%3,nz=0; for(int t=0;t<7;t++){a[t]=rnd()%3;nz|=a[t];} if(!nz)a[rnd()%7]=1;
  for(int i=0;i<CN7;i++){int x=i,v=b; for(int t=0;t<7;t++){v+=a[t]*(x%3);x/=3;} l[i]=v%3;}}
static void prod7(signed char *f){ signed char l[CN7]; int c0=1+rnd()%2; for(int i=0;i<CN7;i++) f[i]=c0; int d=0,target=8-(int)(rnd()%2);
  while(d<target){ aff7(l); if(d+2<=target&&(rnd()%5)<3){ for(int i=0;i<CN7;i++) f[i]=(f[i]*(1+2*l[i]*l[i]))%3; d+=2;} else { for(int i=0;i<CN7;i++) f[i]=(f[i]*l[i])%3; d+=1; } } }
int main(int argc,char**argv){ rs^=atoll(argv[1])*2654435761ULL; int NW=atoi(argv[2]); comp_init();
  static signed char P[400][CN7]; int np=0; while(np<400){ prod7(P[np]); int w=weight(P[np],CN7); if(w>0&&w<=60) np++; }
  long tested=0,single=0,found=0,missed=0,badver=0,m1=0,m2=0; signed char f[CN7],h[CN7],g[CN];
  for(long it=0; it<NW*200L && tested<NW; it++){ int i=rnd()%np,j=rnd()%np,s=1+rnd()%2; for(int q=0;q<CN7;q++) f[q]=(P[i][q]+s*P[j][q])%3;
    int w=weight(f,CN7); if(w<45||w>70) continue;
    int A[7][7]; for(;;){ int B[7][7]; for(int a=0;a<7;a++)for(int b=0;b<7;b++) A[a][b]=B[a][b]=rnd()%3; int r=0;
      for(int c=0;c<7&&r<7;c++){ int p=-1; for(int a=r;a<7;a++) if(B[a][c]){p=a;break;} if(p<0) continue; for(int b=0;b<7;b++){int t=B[p][b];B[p][b]=B[r][b];B[r][b]=t;}
        for(int a=0;a<7;a++) if(a!=r&&B[a][c]){ int fc=(B[a][c]*B[r][c])%3; for(int b=0;b<7;b++) B[a][b]=md3(B[a][b]-fc*B[r][b]); } r++; } if(r==7) break; }
    for(int x=0;x<CN7;x++){ int v[7],xx=x; for(int t=0;t<7;t++){v[t]=xx%3;xx/=3;} int y=0; for(int a=6;a>=0;a--){ int acc=0; for(int b=0;b<7;b++) acc+=A[a][b]*v[b]; y=y*3+acc%3; } h[x]=f[y]; }
    tested++; int two=0,three=0,eqp=0; for(int y=0;y<CN;y++){ int c=0,a=-1,b=-1; for(int t=0;t<3;t++) if(h[y+CN*t]){ c++; if(a<0)a=h[y+CN*t]; else b=h[y+CN*t]; } if(c==2){two++; eqp=(a==b);} if(c==3) three++; }
    if(two!=1||three) continue; single++;
    for(int y=0;y<CN;y++) g[y]=md3(-(h[y]+h[y+CN]+h[y+2*CN])); int k=weight(g,CN); int mode=eqp?1:2; if(k!=(eqp?w-1:w-2)){ printf("weight mismatch\n"); continue; }
    cstat st={0,0,0,0}; complete_fast(g,mode,&st,NULL); if(st.hits>0) found++; else missed++; if(st.verified!=st.hits) badver++; if(mode==1) m1++; else m2++; }
  printf("ctl4: tested=%ld single_pair=%ld (eq %ld, opp %ld) found=%ld missed=%ld hits_failing_verification_words=%ld\n",tested,single,m1,m2,found,missed,badver); return 0; }
