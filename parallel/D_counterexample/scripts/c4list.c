/* Independent C4 / triangle checker for families of lines (as point sets).
   Uses only the definition: a C4 of lines is l1,l2,l3,l4 distinct with
   l_i ∩ l_{i+1} a single point, the four points distinct.
   Input (stdin, text): npoints nlines k   then nlines rows of k point ids.
   Method: for each l1, enumerate all 2-paths l1 -x- l2 -y- l3 (x != y,
   l2 != l1, l3 != l2, l3 != l1).  A C4 exists iff for some (l1,l3) two
   such paths (l2,x,y),(l4,x',y') have x!=x' and y!=y'.
   Counts each C4 exactly 8 times (4 choices of l1 x 2 orientations) -> divide.
   Also counts triangles (3 lines pairwise meeting in 3 distinct points).
   Output: lines, points, maxdeg, C4count, triangles, also flags lines that are
   duplicates or that meet in >=2 points (not lines). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef long long ll;
int main(int argc,char**argv){
  int np,nl,k; if(scanf("%d %d %d",&np,&nl,&k)!=3) return 1;
  int *L=malloc(sizeof(int)*(size_t)nl*k);
  for(ll i=0;i<(ll)nl*k;i++) if(scanf("%d",&L[i])!=1) return 2;
  int *deg=calloc(np,sizeof(int));
  for(ll i=0;i<(ll)nl*k;i++) deg[L[i]]++;
  int *off=malloc(sizeof(int)*(np+1)); off[0]=0; int maxdeg=0;
  for(int p=0;p<np;p++){off[p+1]=off[p]+deg[p]; if(deg[p]>maxdeg)maxdeg=deg[p];}
  int *inc=malloc(sizeof(int)*(size_t)off[np]); int *fill=calloc(np,sizeof(int));
  for(int l=0;l<nl;l++) for(int j=0;j<k;j++){int p=L[(ll)l*k+j]; inc[off[p]+fill[p]++]=l;}
  /* sanity: two distinct lines share <=1 point */
  int *mark=malloc(sizeof(int)*nl); for(int i=0;i<nl;i++)mark[i]=-1;
  int *cnt=calloc(nl,sizeof(int)); ll bad=0;
  for(int l=0;l<nl;l++){
    for(int j=0;j<k;j++){int p=L[(ll)l*k+j]; for(int t=off[p];t<off[p+1];t++){int m=inc[t]; if(m==l)continue; if(mark[m]!=l){mark[m]=l;cnt[m]=0;} cnt[m]++; if(cnt[m]==2) bad++;}}
  }
  if(bad){printf("ERROR: %lld pairs of lines share >=2 points\n",bad);}
  /* per l1 buckets: for each l3, list of (x,y) (l2 implied unique by x,y? l2 is line through x and y: unique if lines pairwise share <=1 point) */
  int *head=malloc(sizeof(int)*nl); for(int i=0;i<nl;i++)head[i]=-1;
  int cap=1<<20; int *LID=malloc(sizeof(int)*cap),*nx=malloc(sizeof(int)*cap),*X=malloc(sizeof(int)*cap),*Y=malloc(sizeof(int)*cap);
  int *touched=malloc(sizeof(int)*nl); 
  ll c4x8=0, tri6=0;
  for(int l1=0;l1<nl;l1++){
    int used=0,nt=0;
    for(int a=0;a<k;a++){int x=L[(ll)l1*k+a];
      for(int t=off[x];t<off[x+1];t++){int l2=inc[t]; if(l2==l1)continue;
        for(int b=0;b<k;b++){int y=L[(ll)l2*k+b]; if(y==x)continue;
          for(int s=off[y];s<off[y+1];s++){int l3=inc[s]; if(l3==l2||l3==l1)continue;
            /* is y on l1? then l1,l2 share x,y -> impossible given check */
            if(used>=cap){cap*=2;nx=realloc(nx,sizeof(int)*cap);X=realloc(X,sizeof(int)*cap);LID=realloc(LID,sizeof(int)*cap);Y=realloc(Y,sizeof(int)*cap);}
            if(head[l3]==-1) touched[nt++]=l3;
            X[used]=x;Y[used]=y;LID[used]=l2;nx[used]=head[l3];head[l3]=used;used++;
          }}}}
    for(int i=0;i<nt;i++){int l3=touched[i];
      /* triangle: l3 meets l1 at a point z distinct from x,y : count paths where l3 ∩ l1 = z exists */
      for(int e=head[l3];e!=-1;e=nx[e]) for(int f=nx[e];f!=-1;f=nx[f]) if(X[e]!=X[f]&&Y[e]!=Y[f]) { c4x8+=2; int a=LID[e],b=LID[f]; if(l1<a&&l1<b&&l1<l3){ if(a>b){int t=a;a=b;b=t;} printf("%d %d %d %d\n",l1,a,l3,b);} }
      head[l3]=-1;}
  }
  /* triangles: for each point-pair-free approach: for each l1, l2 meeting l1 at x, l3 meeting l2 at y!=x and meeting l1 at z not in {x,y} */
  int *ptmark=calloc(np,sizeof(int)); int stamp=0; ll tri=0;
  int *lmark=malloc(sizeof(int)*nl); for(int i=0;i<nl;i++) lmark[i]=-1; int *lpt=malloc(sizeof(int)*nl);
  for(int l1=0;l1<nl;l1++){
    /* mark lines meeting l1 and the meeting point */
    for(int a=0;a<k;a++){int x=L[(ll)l1*k+a]; for(int t=off[x];t<off[x+1];t++){int m=inc[t]; if(m==l1)continue; lmark[m]=l1; lpt[m]=x;}}
    for(int a=0;a<k;a++){int x=L[(ll)l1*k+a]; for(int t=off[x];t<off[x+1];t++){int l2=inc[t]; if(l2<=l1)continue;
      for(int b=0;b<k;b++){int y=L[(ll)l2*k+b]; if(y==x)continue; for(int s=off[y];s<off[y+1];s++){int l3=inc[s]; if(l3<=l2)continue; if(lmark[l3]==l1 && lpt[l3]!=x && lpt[l3]!=y) tri++;}}}}
  }
  (void)ptmark;(void)stamp;
  fprintf(stderr,"lines %d points %d k %d maxdeg %d C4 %lld triangles %lld badpairs %lld\n",nl,np,k,maxdeg,c4x8/8,tri,bad);
  return 0;
}
