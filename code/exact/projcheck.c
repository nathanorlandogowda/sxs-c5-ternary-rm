/* Independent check (C) of the second closing argument for w = 31, D = 6 in the c = 5 proof:
 * for each weight-30 word g of RM_3(5,5) in the candidate files, compute all 121 projections
 * F_v(y) = sum_t g(y + t v) and their weights; count the words whose projections all have weight <= 27,
 * and also re-check that each word has weight 30 and degree <= 5.
 * Input lines: 243 digits (optionally preceded by other tokens; the last token of the line is used).
 * Usage: projcheck file...   Prints one summary line per file.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 243
static int deg5(const int *v){ int c[N]; memcpy(c,v,sizeof c); int s=1;
  for(int t=0;t<5;t++,s*=3) for(int i=0;i<N;i++){ if((i/s)%3) continue; int f0=c[i],f1=c[i+s],f2=c[i+2*s];
    int a=((f2-f1)%3+3)%3, b=((f1-f0-a)%3+6)%3; c[i+s]=a; c[i+2*s]=b; }
  int d=-1; for(int i=0;i<N;i++) if(c[i]){int x=i,dd=0; for(int t=0;t<5;t++){dd+=x%3;x/=3;} if(dd>d)d=dd;} return d; }
int main(int argc,char**argv){
  int dirs[121][5], nd=0;                           /* directions: first nonzero coordinate = 1 */
  for(int i=1;i<N;i++){ int v[5],x=i; for(int t=0;t<5;t++){v[t]=x%3;x/=3;} int k=0; while(!v[k])k++; if(v[k]!=1) continue;
    memcpy(dirs[nd++],v,sizeof v); }
  if(nd!=121){ puts("bad direction count"); return 1; }
  static char line[100000];
  for(int a=1;a<argc;a++){ FILE*fp=fopen(argv[a],"r"); if(!fp){printf("%s: cannot open\n",argv[a]); continue;}
    long nw=0,bad=0,allle27=0; int hist[244]={0};
    while(fgets(line,sizeof line,fp)){ char *tok=NULL,*p=strtok(line," \t\r\n"); while(p){tok=p;p=strtok(NULL," \t\r\n");}
      if(!tok||strlen(tok)!=N) continue; int g[N],wt=0; for(int i=0;i<N;i++){g[i]=tok[i]-'0'; wt+=g[i]!=0;}
      nw++; if(wt!=30||deg5(g)>5){bad++;continue;}
      int mx=0;
      for(int d=0;d<nd;d++){ int seen[N]={0}, w=0;
        for(int i=0;i<N;i++){ if(seen[i]) continue; int x[5],y=i; for(int t=0;t<5;t++){x[t]=y%3;y/=3;}
          int s=0; for(int k=0;k<3;k++){ int idx=0,pw=1; for(int t=0;t<5;t++){ idx+=((x[t]+k*dirs[d][t])%3)*pw; pw*=3; }
            seen[idx]=1; s+=g[idx]; }
          if(s%3) w++; }
        if(w>mx) mx=w; }
      hist[mx]++; if(mx<=27) allle27++; }
    printf("%s: words=%ld bad=%ld all_projections<=27: %ld | max-projection histogram:",argv[a],nw,bad,allle27);
    for(int i=0;i<=243;i++) if(hist[i]) printf(" %d:%d",i,hist[i]); printf("\n"); fclose(fp); }
  return 0; }
