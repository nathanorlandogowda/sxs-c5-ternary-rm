// Enumerate 3x3 grids of codim-2 piece sizes (0 or >=2) summing to w such that each of the 4 line classes of AG(2,3)
// gives an admissible hyperplane split. Print distinct (A,B): A = sum over the 4 classes of sum of squared line sums,
// B = sum of squared cells.
#include <stdio.h>
#include <stdlib.h>
int w; int BLOCK=0; int W3(int k){return k==6||k>=8;} int W4(int k){return k==9||k==12||k>=15;}
int adm(int a,int b,int c){int z=(a==0)+(b==0)+(c==0); if(z==0) return W3(a)&&W3(b)&&W3(c); if(z==1 && !BLOCK) return (a==0||W4(a))&&(b==0||W4(b))&&(c==0||W4(c)); return 0;}
int g[9]; // g[3*i+j], point (i,j)
static char seen[4000000];
int lines[4][3][3];
void build(){ int dirs[4][2]={{0,1},{1,0},{1,1},{1,2}};
  for(int d=0;d<4;d++){int n0=dirs[d][1],n1=(3-dirs[d][0])%3; int cnt[3]={0,0,0};
    for(int i=0;i<3;i++)for(int j=0;j<3;j++){int v=(n0*i+n1*j)%3; lines[d][v][cnt[v]++]=3*i+j;}}}
void rec(int k,int s){
  if(k==9){ if(s!=w) return; int A=0,B=0;
    for(int d=0;d<4;d++){int t[3]; for(int v=0;v<3;v++){t[v]=g[lines[d][v][0]]+g[lines[d][v][1]]+g[lines[d][v][2]];}
      if(!adm(t[0],t[1],t[2])) return; A+=t[0]*t[0]+t[1]*t[1]+t[2]*t[2];}
    for(int i=0;i<9;i++)B+=g[i]*g[i];
    int key=A*500+B; if(key<4000000&&!seen[key]){seen[key]=1; printf("%d %d\n",A,B);} return; }
  if(k==8){ int v=w-s; if(v==1) return; g[8]=v; rec(9,w); return; }
  for(int v=0;v<=w-s;v++){ if(v==1) continue; g[k]=v; rec(k+1,s+v);} }
int main(int argc,char**argv){ w=atoi(argv[1]); if(argc>2) BLOCK=1; build(); rec(0,0); }
