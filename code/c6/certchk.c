/* Independent check of the c = 6, m = 6 weight certificate and of its three-sum closure.
 * Each line of the input: "w d_0 d_1 ... d_728" written as "w digits" (f on F_3^6, index i = sum x_t 3^t).
 * Degree by the ternary Moebius butterfly (values -> coefficients of x^a); a word is accepted if its weight is w and
 * its degree is <= 2m - 6 = 6.  Then the closure T(A) = {a+b+c : a,b,c in A u {0}} is formed twice (m = 7, 8) and
 * the gaps in [51, 3^m] are printed.  One summary line per run.
 * Usage: certchk cert.txt
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define M 6
#define N 729
static int deg_of(const int *v){ int c[N]; memcpy(c,v,sizeof c); int s=1;
  for(int t=0;t<M;t++,s*=3) for(int i=0;i<N;i++){ if((i/s)%3) continue;
    int f0=c[i],f1=c[i+s],f2=c[i+2*s];          /* coefficients of 1, x, x^2 from values at 0,1,2 */
    c[i]=f0;
    /* interpolation: p(x)=f0 + a x + b x^2 with a+b=f1-f0, 2a+b=f2-f0 (mod 3) => a=f2-f1, b=f1-f0-a */
    int a=((f2-f1)%3+3)%3, b=(((f1-f0-a)%3)+6)%3; c[i+s]=a; c[i+2*s]=b; }
  int d=-1; for(int i=0;i<N;i++) if(c[i]){ int x=i,dd=0; for(int t=0;t<M;t++){dd+=x%3;x/=3;} if(dd>d)d=dd; } return d; }
static char *seen; static int cap;
static void closure(const char *A,int na,char *B,int nb){ /* B = A+A+A within [0,nb] */
  char *P=calloc(nb+1,1); for(int a=0;a<=na;a++) if(A[a]) for(int b=0;b<=na&&a+b<=nb;b++) if(A[b]) P[a+b]=1;
  memset(B,0,nb+1); for(int p=0;p<=nb;p++) if(P[p]) for(int c=0;c<=na&&p+c<=nb;c++) if(A[c]) B[p+c]=1; free(P); }
int main(int argc,char**argv){ FILE*fp=fopen(argv[1],"r"); if(!fp){puts("no file");return 1;}
  static char line[4096]; int v[N]; int nl=0,bad=0; cap=6561; seen=calloc(cap+1,1); seen[0]=1;
  while(fgets(line,sizeof line,fp)){ int w; char dig[1024]; if(sscanf(line,"%d %1000s",&w,dig)!=2) continue;
    if(strlen(dig)!=N){bad++;continue;} int wt=0; for(int i=0;i<N;i++){v[i]=dig[i]-'0'; wt+=v[i]!=0;}
    nl++; if(wt!=w||deg_of(v)>2*M-6){bad++;continue;} seen[w]=1; }
  char *W7=calloc(2188,1),*W8=calloc(6562,1); closure(seen,729,W7,2187); closure(W7,2187,W8,6561);
  printf("certchk: lines=%d bad=%d | m6 gaps in [51,729]:",nl,bad); int k=0;
  for(int x=51;x<=729;x++) if(!seen[x]&&k<6){printf(" %d",x);k++;}
  printf(" ... | m7 gaps in [51,2187]:"); for(int x=51;x<=2187;x++) if(!W7[x]) printf(" %d",x);
  printf(" | m8 gaps in [51,6561]:"); for(int x=51;x<=6561;x++) if(!W8[x]) printf(" %d",x);
  printf(" | below 51 (m6):"); for(int x=1;x<51;x++) if(seen[x]) printf(" %d",x); printf("\n"); return 0; }
