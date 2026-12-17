/* Max contact arc inside a given candidate point set of PG(2,q).
   Usage: subarc gf_table cand_file [initbest] [timelimit]
   cand_file: n then n lines "u1 u2 u4".  Exact branch and bound (complete flag printed). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
int q; int ADD[256][256], MUL[256][256], NEG[256];
static inline int sub(int a,int b){return ADD[a][NEG[b]];}
static inline void crs(const int*a,const int*b,int*c){c[0]=sub(MUL[a[1]][b[2]],MUL[a[2]][b[1]]);c[1]=sub(MUL[a[2]][b[0]],MUL[a[0]][b[2]]);c[2]=sub(MUL[a[0]][b[1]],MUL[a[1]][b[0]]);}
int n; int (*P)[3]; int (*LN)[3]; /* LN[i*n+j] line through i,j */
static inline int dotz(const int*a,const int*b){return ADD[ADD[MUL[a[0]][b[0]]][MUL[a[1]][b[1]]]][MUL[a[2]][b[2]]]==0;}
static inline int sameproj(const int*a,const int*b){ return MUL[a[0]][b[1]]==MUL[a[1]][b[0]]; } /* collinear with N=[0:0:1] */
static inline int ok4(int i,int j,int k,int l){ int D1[3],D2[3],D3[3];
  crs(LN[i*n+j],LN[k*n+l],D1); crs(LN[i*n+k],LN[j*n+l],D2); crs(LN[i*n+l],LN[j*n+k],D3);
  return !sameproj(D1,D2)&&!sameproj(D1,D3)&&!sameproj(D2,D3); }
int best=0,bestS[400],S[400]; double tlim=1e18; clock_t t0; int timedout=0; long long nodes=0;
static int NN[3]={0,0,1};
void rec(int k,int*C,int nc){ nodes++;
  if(k>best){best=k;memcpy(bestS,S,sizeof(int)*k);}
  if(k+nc<=best) return;
  if((nodes&1023)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlim){timedout=1;return;}
  if(timedout) return;
  int*D=malloc(sizeof(int)*(nc+1));
  for(int t=0;t<nc;t++){ if(k+(nc-t)<=best) break; int p=C[t],nd=0;
    for(int u=t+1;u<nc;u++){int c=C[u],good=1;
      if(sameproj(P[p],P[c])) good=0; /* p,c,N collinear */
      for(int a=0;a<k&&good;a++){ if(dotz(LN[p*n+c],P[S[a]])){good=0;break;}
        for(int b=a+1;b<k;b++) if(!ok4(S[a],S[b],p,c)){good=0;break;} }
      if(good) D[nd++]=c; }
    S[k]=p; rec(k+1,D,nd); if(timedout) break; }
  free(D); }
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); if(fscanf(f,"%d",&q)!=1) return 1;
  for(int i=0;i<q;i++)for(int j=0;j<q;j++)if(fscanf(f,"%d",&ADD[i][j])!=1)return 1;
  for(int i=0;i<q;i++)for(int j=0;j<q;j++)if(fscanf(f,"%d",&MUL[i][j])!=1)return 1;
  for(int a=0;a<q;a++)for(int b=0;b<q;b++)if(ADD[a][b]==0)NEG[a]=b;
  FILE*g=fopen(argv[2],"r"); if(fscanf(g,"%d",&n)!=1) return 1; P=malloc(sizeof(int)*3*n);
  for(int i=0;i<n;i++) if(fscanf(g,"%d %d %d",&P[i][0],&P[i][1],&P[i][2])!=3) return 1;
  best=argc>3?atoi(argv[3]):0; tlim=argc>4?atof(argv[4]):1e18; int init=best;
  LN=malloc(sizeof(int)*3*(size_t)n*n);
  for(int i=0;i<n;i++)for(int j=0;j<n;j++) crs(P[i],P[j],LN[i*n+j]);
  int*C=malloc(sizeof(int)*n),nc=0; for(int i=0;i<n;i++) if(!(P[i][0]==0&&P[i][1]==0)) C[nc++]=i;
  t0=clock(); rec(0,C,nc);
  printf("n %d best %d init %d complete %d nodes %lld time %.1f\n",n,best,init,!timedout,nodes,(double)(clock()-t0)/CLOCKS_PER_SEC);
  if(best>init){printf("arc:");for(int i=0;i<best;i++)printf(" [%d:%d:%d]",P[bestS[i]][0],P[bestS[i]][1],P[bestS[i]][2]);printf("\n");}
  return 0; }
