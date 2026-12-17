// Exact maximum of |L ∩ C| over all linear complexes C (hyperplanes of PG(9,q)) for a line family L in AG(4,q), q prime.
// Input: family file in route-D format: "npoints nlines q" then each line as list of q point ids (pid = v0 + q v1 + q^2 v2 + q^3 v3).
// Output: max count, number of maximizing complexes (projective), top omega vectors (first few), histogram of counts.
// Plücker order: (01)(02)(03)(04)(12)(13)(14)(23)(24)(34), homogeneous coords u=(1,P), v=(0,D).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
static int q;
static int md(int a){a%=q; if(a<0)a+=q; return a;}
int main(int argc,char**argv){
  if(argc<2){fprintf(stderr,"usage: maxcomplex file [maxprint]\n");return 1;}
  int maxprint = argc>2?atoi(argv[2]):5;
  FILE*f=fopen(argv[1],"r"); int np,n; if(fscanf(f,"%d %d %d",&np,&n,&q)!=3) return 1;
  int (*pl)[10]=malloc(sizeof(int[10])*n);
  for(int i=0;i<n;i++){
    int pts[64]; for(int k=0;k<q;k++) if(fscanf(f,"%d",&pts[k])!=1) return 1;
    int P[4],Q[4],D[4];
    for(int c=0,t=pts[0];c<4;c++){P[c]=t%q;t/=q;}
    for(int c=0,t=pts[1];c<4;c++){Q[c]=t%q;t/=q;}
    for(int c=0;c<4;c++) D[c]=md(Q[c]-P[c]);
    int u[5]={1,P[0],P[1],P[2],P[3]}, v[5]={0,D[0],D[1],D[2],D[3]};
    int k=0; for(int a=0;a<5;a++)for(int b=a+1;b<5;b++) pl[i][k++]=md(u[a]*v[b]-u[b]*v[a]);
  }
  fclose(f);
  int inv[64]; for(int a=1;a<q;a++) for(int b=1;b<q;b++) if(a*b%q==1) inv[a]=b;
  // per line lookup: given s (partial sum over first 9 coords), which last coord c gives zero: tgt[i][s] in 0..q-1, or q (=all c, when p9=0 & s=0), or -1 (none)
  int *tgt=malloc(sizeof(int)*n*q);
  for(int i=0;i<n;i++) for(int s=0;s<q;s++){
    if(pl[i][9]) tgt[i*q+s]=md(-s*inv[pl[i][9]]);
    else tgt[i*q+s]= (s==0)? q : -1;
  }
  long long hist[4096]; memset(hist,0,sizeof hist);
  int best=-1; long long nbest=0; int bestw[64][10]; int nbw=0;
  // case: prefix all zero, omega = e9
  { int c=0; for(int i=0;i<n;i++) if(pl[i][9]==0) c++; hist[c]++; best=c; nbest=1; for(int k=0;k<10;k++) bestw[0][k]=(k==9); nbw=1; }
  for(int lead=0; lead<9; lead++){
    int F=8-lead; // free coords lead+1..8
    int nch = 1; int chunkc = F>=2?2:F; for(int t=0;t<chunkc;t++) nch*=q;
    #pragma omp parallel
    {
      long long lh[4096]; memset(lh,0,sizeof lh);
      int lbest=-1; long long lnb=0; int lbw[64][10]; int lnbw=0;
      int *s=malloc(sizeof(int)*n); int cnt[64];
      #pragma omp for schedule(dynamic)
      for(int ch=0; ch<nch; ch++){
        int w[10]; memset(w,0,sizeof w); w[lead]=1;
        int t=ch; for(int k=0;k<chunkc;k++){ w[lead+1+k]=t%q; t/=q; }
        for(int i=0;i<n;i++){ int a=0; for(int k=0;k<9;k++) a+=w[k]*pl[i][k]; s[i]=a%q; }
        int lo=lead+1+chunkc; // inner odometer coords lo..8
        while(1){
          memset(cnt,0,sizeof cnt); int base=0;
          for(int i=0;i<n;i++){ int c=tgt[i*q+s[i]]; if(c==q) base++; else if(c>=0) cnt[c]++; }
          for(int c=0;c<q;c++){ int v=base+cnt[c]; lh[v]++;
            if(v>lbest){lbest=v;lnb=1;lnbw=0;}
            else if(v==lbest) lnb++;
            if(v==lbest && lnbw<64){ for(int k=0;k<9;k++) lbw[lnbw][k]=w[k]; lbw[lnbw][9]=c; lnbw++; }
          }
          // odometer
          int k=8;
          while(k>=lo){ w[k]++; for(int i=0;i<n;i++){ int a=s[i]+pl[i][k]; s[i]= a>=q? a-q : a; } if(w[k]<q) break; w[k]=0; k--; }
          if(k<lo) break;
        }
      }
      #pragma omp critical
      {
        for(int v=0;v<4096;v++) hist[v]+=lh[v];
        if(lbest>best){best=lbest;nbest=lnb;nbw=0;}
        else if(lbest==best) nbest+=lnb;
        if(lbest==best) for(int j=0;j<lnbw && nbw<64;j++){ memcpy(bestw[nbw],lbw[j],sizeof(int)*10); nbw++; }
      }
      free(s);
    }
  }
  printf("q=%d nlines=%d max_in_complex=%d frac=%.4f n_maximizers=%lld\n",q,n,best,(double)best/n,nbest);
  for(int j=0;j<nbw && j<maxprint;j++){ printf("omega"); for(int k=0;k<10;k++) printf(" %d",bestw[j][k]); printf("\n"); }
  printf("hist(count:num_complexes) top:");
  int shown=0; for(int v=4095;v>=0 && shown<12;v--) if(hist[v]){ printf(" %d:%lld",v,hist[v]); shown++; }
  printf("\n");
  return 0;
}
