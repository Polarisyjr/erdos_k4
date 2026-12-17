/* Greedy padding: start from a C4-free family (file1), try to add lines from a pool (file2)
   in random order, keeping C4-freeness (checked by enumerating 2-paths from the new line).
   Usage: greedy_pad base.txt pool.txt seed rounds out.txt ; input format as c4check. Heuristic (lower bound only). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int np,k; int nl=0,cap=0; int *L; int **inc; int *deg,*icap;
void addline(int*pts){ if(nl==cap){cap=cap?cap*2:1024; L=realloc(L,sizeof(int)*cap*k);} memcpy(L+nl*k,pts,sizeof(int)*k);
  for(int j=0;j<k;j++){int p=pts[j]; if(deg[p]==icap[p]){icap[p]=icap[p]?icap[p]*2:8; inc[p]=realloc(inc[p],sizeof(int)*icap[p]);} inc[p][deg[p]++]=nl;} nl++; }
int *head,*nxt,*X,*Y,*touched; int rcap=1<<16;
int creates_c4(int*pts){ /* would adding line with pts create a C4 (or share >=2 pts with a line)? */
  int used=0,nt=0,bad=0;
  /* duplicate / 2-point overlap check */
  for(int a=0;a<k;a++) for(int t=0;t<deg[pts[a]];t++){int m=inc[pts[a]][t]; for(int b=a+1;b<k;b++) for(int s=0;s<deg[pts[b]];s++) if(inc[pts[b]][s]==m) return 1;}
  for(int a=0;a<k&&!bad;a++){int x=pts[a]; for(int t=0;t<deg[x];t++){int l2=inc[x][t];
    for(int b=0;b<k;b++){int y=L[l2*k+b]; if(y==x) continue; for(int s=0;s<deg[y];s++){int l3=inc[y][s]; if(l3==l2) continue;
      if(used>=rcap){rcap*=2; nxt=realloc(nxt,sizeof(int)*rcap);X=realloc(X,sizeof(int)*rcap);Y=realloc(Y,sizeof(int)*rcap);}
      if(head[l3]==-1) touched[nt++]=l3; X[used]=x;Y[used]=y;nxt[used]=head[l3];head[l3]=used;used++; }}}}
  for(int i=0;i<nt;i++){int l3=touched[i]; /* also l3 might itself meet the new line: then paths l-x-l2-y-l3 plus l3 meets l at z: that's triangle, fine */
    for(int e=head[l3];e!=-1&&!bad;e=nxt[e]) for(int f=nxt[e];f!=-1;f=nxt[f]) if(X[e]!=X[f]&&Y[e]!=Y[f]){bad=1;break;}
    head[l3]=-1;}
  /* C4 where new line is l1 and l3 is ALSO new? impossible (only one new). But C4 where new line is adjacent: covered since every C4 through new line has it as some l1. */
  return bad; }
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); int n0; if(fscanf(f,"%d %d %d",&np,&n0,&k)!=3) return 1;
  inc=calloc(np,sizeof(int*)); deg=calloc(np,sizeof(int)); icap=calloc(np,sizeof(int));
  int maxl=4000000; head=malloc(sizeof(int)*maxl); for(int i=0;i<maxl;i++) head[i]=-1; touched=malloc(sizeof(int)*maxl);
  nxt=malloc(sizeof(int)*rcap);X=malloc(sizeof(int)*rcap);Y=malloc(sizeof(int)*rcap);
  int pts[64]; for(int i=0;i<n0;i++){for(int j=0;j<k;j++) if(fscanf(f,"%d",&pts[j])!=1) return 1; addline(pts);} fclose(f);
  FILE*g=fopen(argv[2],"r"); int np2,npool,k2; if(fscanf(g,"%d %d %d",&np2,&npool,&k2)!=3) return 1; int*pool=malloc(sizeof(int)*npool*k);
  for(int i=0;i<npool*k;i++) if(fscanf(g,"%d",&pool[i])!=1) return 1; fclose(g);
  int seed=atoi(argv[3]); int rounds=atoi(argv[4]); srand(seed);
  int*ord=malloc(sizeof(int)*npool); for(int i=0;i<npool;i++) ord[i]=i;
  for(int r=0;r<rounds;r++){ for(int i=npool-1;i>0;i--){int j=rand()%(i+1);int t=ord[i];ord[i]=ord[j];ord[j]=t;}
    int added=0; for(int i=0;i<npool;i++){int*p=pool+ord[i]*k; if(!creates_c4(p)){addline(p);added++;}}
    fprintf(stderr,"round %d added %d total %d\n",r,added,nl); if(!added) break; }
  FILE*o=fopen(argv[5],"w"); fprintf(o,"%d %d %d\n",np,nl,k); for(int i=0;i<nl;i++){for(int j=0;j<k;j++) fprintf(o,"%d ",L[i*k+j]); fprintf(o,"\n");} fclose(o);
  printf("base %d final %d\n",n0,nl); return 0; }
