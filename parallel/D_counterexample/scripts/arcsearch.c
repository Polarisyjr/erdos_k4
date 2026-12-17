/* Exact maximum contact arc in PG(2,q), q odd.  A contact arc: A ∪ {N} is an arc
   (N=[0:0:1]) and for every 4-subset of A the three diagonal points have pairwise
   distinct projections from N (i.e. no two diagonal points collinear with N).
   Frame normalisation: A ⊇ {[1:0:0],[0:1:0],[1:1:1]} (stab(N) in PGL3 is sharply
   transitive on ordered triples completing N to a frame), valid whenever d_max>=3.
   Usage: arcsearch gf_table_file [mode] [seed] [timelimit]
   mode 0 = exact branch and bound; mode 1 = randomized restarts (lower bound). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
int q; int ADD[256][256], MUL[256][256], NEG[256], INV[256];
int np; int P[70000][3];
static inline int sub(int a,int b){return ADD[a][NEG[b]];}
void crs(const int*a,const int*b,int*c){c[0]=sub(MUL[a[1]][b[2]],MUL[a[2]][b[1]]);c[1]=sub(MUL[a[2]][b[0]],MUL[a[0]][b[2]]);c[2]=sub(MUL[a[0]][b[1]],MUL[a[1]][b[0]]);}
int idx_of(int*v){ /* normalise and index */
  int i=0; while(i<3&&v[i]==0)i++; if(i==3) return -1; int iv=INV[v[i]]; int w[3]; for(int j=0;j<3;j++) w[j]=MUL[v[j]][iv];
  if(w[0]==1) return w[1]*q+w[2]; if(w[1]==1) return q*q+w[2]; return q*q+q; }
unsigned short *LINE; /* LINE[a*np+b] = index of line through a,b (dual point index) */
int *PI; /* PI[dual-free]: projection from N of a point index: m-class 0..q (q = infinity) */
int projN(int i){ if(P[i][0]) return MUL[P[i][1]][INV[P[i][0]]]; if(P[i][1]) return q; return -1; }
int meetproj(int l1,int l2){ int c[3]; crs(P[l1],P[l2],c); int k=idx_of(c); return k<0?-2:projN(k);}
int *MP; /* MP[l1*np+l2] projection of intersection point of lines (as dual indices) */
int Nidx;
static inline int ok4(int i,int j,int k,int l){
  int a=MP[LINE[i*np+j]*np+LINE[k*np+l]], b=MP[LINE[i*np+k]*np+LINE[j*np+l]], c=MP[LINE[i*np+l]*np+LINE[j*np+k]];
  return a!=b && a!=c && b!=c; }
static inline int col(int i,int j,int k){ int c[3]; crs(P[i],P[j],c); return (MUL[c[0]][P[k][0]]+0, ADD[ADD[MUL[c[0]][P[k][0]]][MUL[c[1]][P[k][1]]]][MUL[c[2]][P[k][2]]]==0); }
int best=0; int K=1,KK=0; int bestS[200]; int S[200]; long long nodes=0; int mode=0; double tlim=1e18; clock_t t0;
int *ONLINE; /* ONLINE[l*np+p] */
void rec(int k,int*C,int nc){
  nodes++;
  if(k>best){best=k;memcpy(bestS,S,sizeof(int)*k); fprintf(stderr,"  best %d nodes %lld\n",best,nodes);}
  if(k+nc<=best) return;
  if(mode==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlim) return;
  int *D=malloc(sizeof(int)*nc);
  for(int t=0;t<nc;t++){
    if(k+(nc-t)<=best) break;
    if(k==3 && (t%K)!=KK) continue;
    int p=C[t]; int nd=0;
    for(int u=t+1;u<nc;u++){int c=C[u]; int good=1;
      if(LINE[p*np+c]==LINE[p*np+Nidx]) good=0;
      for(int a=0;a<k&&good;a++){ if(LINE[p*np+c]==LINE[p*np+S[a]]) {good=0;break;}
        for(int b=a+1;b<k;b++) if(!ok4(S[a],S[b],p,c)){good=0;break;} }
      if(good) D[nd++]=c; }
    S[k]=p; rec(k+1,D,nd);
    if(mode==1) break; /* randomized greedy: one branch */
  }
  free(D);
}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); fscanf(f,"%d",&q);
  for(int i=0;i<q;i++)for(int j=0;j<q;j++)fscanf(f,"%d",&ADD[i][j]);
  for(int i=0;i<q;i++)for(int j=0;j<q;j++)fscanf(f,"%d",&MUL[i][j]);
  for(int a=0;a<q;a++){for(int b=0;b<q;b++){if(ADD[a][b]==0)NEG[a]=b; if(MUL[a][b]==1)INV[a]=b;}}
  mode=argc>2?atoi(argv[2]):0; int seed=argc>3?atoi(argv[3]):1; if(argc>4) tlim=atof(argv[4]);
  int restarts=argc>5?atoi(argv[5]):1; int initbest=argc>6?atoi(argv[6]):3; if(argc>8){K=atoi(argv[7]);KK=atoi(argv[8]);}
  np=q*q+q+1;
  for(int a=0;a<q;a++)for(int b=0;b<q;b++){P[a*q+b][0]=1;P[a*q+b][1]=a;P[a*q+b][2]=b;}
  for(int b=0;b<q;b++){P[q*q+b][0]=0;P[q*q+b][1]=1;P[q*q+b][2]=b;}
  P[q*q+q][0]=0;P[q*q+q][1]=0;P[q*q+q][2]=1; Nidx=q*q+q;
  LINE=malloc(sizeof(unsigned short)*(size_t)np*np);
  for(int i=0;i<np;i++)for(int j=0;j<np;j++){ if(i==j){LINE[i*np+j]=65535;continue;} int c[3]; crs(P[i],P[j],c); LINE[i*np+j]=idx_of(c);} 
  MP=malloc(sizeof(int)*(size_t)np*np);
  for(int i=0;i<np;i++)for(int j=0;j<np;j++){ if(i==j){MP[i*np+j]=-3;continue;} MP[i*np+j]=meetproj(i,j);} 
  srand(seed); t0=clock();
  int f1=1*q*q/q*0; /* [1:0:0] -> index 0*q+0 = 0 ; [0:1:0] -> q*q+0 ; [1:1:1] -> 1*q+1 */
  int fr[3]={0,q*q,q+1}; (void)f1;
  int *C=malloc(sizeof(int)*np); int nc=0;
  for(int c=0;c<np;c++){ if(c==Nidx||c==fr[0]||c==fr[1]||c==fr[2]) continue; int good=1;
    int all[4]={fr[0],fr[1],fr[2],Nidx};
    for(int a=0;a<4&&good;a++)for(int b=a+1;b<4;b++) if(LINE[all[a]*np+c]==LINE[all[a]*np+all[b]]){good=0;break;}
    if(good && !ok4(fr[0],fr[1],fr[2],c)) good=0;
    if(good) C[nc++]=c; }
  S[0]=fr[0];S[1]=fr[1];S[2]=fr[2]; best=initbest; memcpy(bestS,S,sizeof(S));
  int overall=0;
  for(int r=0;r<restarts;r++){
    if(mode==1){ for(int i=nc-1;i>0;i--){int j=rand()%(i+1); int t=C[i];C[i]=C[j];C[j]=t;} best=0; }
    rec(3,C,nc);
    if(best>overall){overall=best;}
    if(mode==1) fprintf(stderr,"restart %d got %d\n",r,best);
  }
  double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
  printf("q %d mode %d best %d nodes %lld time %.1f complete %d\n",q,mode,overall,nodes,el, mode==0 && el<tlim);
  printf("arc:"); for(int i=0;i<overall&&mode==0;i++) printf(" [%d:%d:%d]",P[bestS[i]][0],P[bestS[i]][1],P[bestS[i]][2]); printf("\n");
  return 0; }
