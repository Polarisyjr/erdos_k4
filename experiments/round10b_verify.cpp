// Round 10b verifier: direct enumeration of all quadrilaterals among the
// coloured lines of the contact family K_q = {L(a,b,c,d,e)}, classified by
// colour pattern, plus I_RB bookkeeping and endpoint (2-path) statistics.
//
// Independent of the search code: lines are materialised as point sets via
// field arithmetic; two lines meet iff they share a point; a quadrilateral is
// four distinct lines L1..L4 with L_i meeting L_{i+1} and the four meeting
// points pairwise distinct.  Each quadrilateral is found 4 times (choice of L1;
// {L2,L4} unordered) and the totals are divided by 4.
//
// usage: round10b_verify q CONSTR [args]
//   CONSTR = KC  c1,c2,...     red {c=0,a!=0}, blue {a=0, c in C}
//            A4 alpha          red {a=0, all c}, blue {a!=0, c=alpha}, alpha in {zero,sq}
//            K2                round8 construction K2
//            FILE path         lines "a b c d e col" (col 1=R, 2=B), field elements as ints
// field: q prime, or q=9 (F_3[i]/(i^2+1), element = u+3v), q=25 not supported.
#include <bits/stdc++.h>
using namespace std;
int q; vector<vector<int>> ADD, MUL; vector<int> NEG;
void build_field(){
  ADD.assign(q,vector<int>(q)); MUL.assign(q,vector<int>(q)); NEG.assign(q,0);
  bool prime=true; for(int p=2;p*p<=q;p++) if(q%p==0) prime=false;
  if(prime){ for(int i=0;i<q;i++)for(int j=0;j<q;j++){ADD[i][j]=(i+j)%q;MUL[i][j]=(i*j)%q;} }
  else if(q==9){ for(int i=0;i<9;i++)for(int j=0;j<9;j++){int a=i%3,b=i/3,c=j%3,d=j/3;
      ADD[i][j]=((a+c)%3)+3*((b+d)%3);
      int re=((a*c-b*d)%3+3)%3, im=(a*d+b*c)%3; MUL[i][j]=re+3*im;} }
  else { fprintf(stderr,"unsupported q\n"); exit(1);}
  for(int i=0;i<q;i++) for(int j=0;j<q;j++) if(ADD[i][j]==0) NEG[i]=j;
}
inline int ad(int a,int b){return ADD[a][b];} inline int mu(int a,int b){return MUL[a][b];}
struct Line{int a,b,c,d,e,col;};
int main(int argc,char**argv){
  if(argc<3){fprintf(stderr,"usage\n");return 1;}
  q=atoi(argv[1]); build_field(); string cons=argv[2];
  vector<Line> L;
  auto inC=[&](vector<int>&C,int c){return find(C.begin(),C.end(),c)!=C.end();};
  if(cons=="KC"){ vector<int>C; {string s=argv[3]; stringstream ss(s); string t; while(getline(ss,t,',')) C.push_back(stoi(t));}
    for(int a=0;a<q;a++)for(int b=0;b<q;b++)for(int c=0;c<q;c++)for(int d=0;d<q;d++)for(int e=0;e<q;e++){
      if(c==0&&a!=0) L.push_back({a,b,c,d,e,1}); else if(a==0&&inC(C,c)) L.push_back({a,b,c,d,e,2}); }
  } else if(cons=="A4"){ string al=argv[3];
    for(int a=0;a<q;a++)for(int b=0;b<q;b++)for(int c=0;c<q;c++)for(int d=0;d<q;d++)for(int e=0;e<q;e++){
      int alpha = (al=="zero")?0:mu(a,a);
      if(a==0) L.push_back({a,b,c,d,e,1}); else if(c==alpha) L.push_back({a,b,c,d,e,2}); }
  } else if(cons=="K2"){
    for(int a=0;a<q;a++)for(int b=0;b<q;b++)for(int c=0;c<2;c++)for(int d=0;d<q;d++)for(int e=0;e<q;e++){
      if(a==0&&c==1) L.push_back({a,b,c,d,e,2}); else if((c==0&&a!=0)||(c==1&&a==1)) L.push_back({a,b,c,d,e,1}); }
  } else if(cons=="FILE"){ FILE*f=fopen(argv[3],"r"); int a,b,c,d,e,col; while(fscanf(f,"%d %d %d %d %d %d",&a,&b,&c,&d,&e,&col)==6) if(col) L.push_back({a,b,c,d,e,col}); fclose(f);
  } else {fprintf(stderr,"bad constr\n");return 1;}
  int n=L.size(); int NP=q*q*q*q;
  auto pid=[&](int x,int y,int z,int w){return ((x*q+y)*q+z)*q+w;};
  vector<vector<int>> LP(n,vector<int>(q)); vector<vector<int>> PL(NP);
  for(int i=0;i<n;i++){auto&l=L[i]; for(int x=0;x<q;x++){int y=ad(mu(l.a,x),l.b), z=ad(mu(l.c,x),l.d), w=ad(mu(l.b,x),l.e); int p=pid(x,y,z,w); LP[i][x]=p; PL[p].push_back(i);} }
  // sanity: distinct lines
  { set<array<int,5>> S; for(auto&l:L) S.insert({l.a,l.b,l.c,l.d,l.e}); if((int)S.size()!=n){fprintf(stderr,"duplicate lines\n");return 1;} }
  // degrees and I_RB
  long long IRB=0, Icross=0, Isame=0, Iplane=0; int maxdeg=0; long long nR=0,nB=0;
  for(auto&l:L) (l.col==1?nR:nB)++;
  for(int p=0;p<NP;p++){ auto&v=PL[p]; maxdeg=max(maxdeg,(int)v.size());
    for(int i:v) for(int j:v) if(L[i].col==1&&L[j].col==2){ IRB++; if(L[i].c!=L[j].c) Icross++; else Isame++;
        if(L[i].a==L[j].a&&L[i].b==L[j].b&&L[i].e==L[j].e) Iplane++; } }
  printf("q=%d constr=%s lines R=%lld B=%lld maxdeg=%d (maxdeg/q=%.3f)\n",q,cons.c_str(),nR,nB,maxdeg,(double)maxdeg/q);
  printf("  I_RB=%lld  cross-copy=%lld same-copy=%lld in-plane=%lld   I/q^5=%.4f I/q^6=%.4f\n",IRB,Icross,Isame,Iplane,IRB/pow(q,5),IRB/pow(q,6));
  // adjacency with meeting points
  vector<vector<pair<int,int>>> N(n);
  for(int p=0;p<NP;p++){auto&v=PL[p]; for(int i:v)for(int j:v) if(i!=j) N[i].push_back({j,p});}
  // quadrilateral enumeration
  map<string,long long> cnt; vector<int> meet1(n,-1), stamp(n,-1);
  vector<vector<pair<int,int>>> common(n); vector<int> touched;
  for(int L1=0;L1<n;L1++){
    for(auto [j,p]:N[L1]){meet1[j]=p; stamp[j]=L1;}
    touched.clear();
    for(auto [L2,p1]:N[L1]){
      for(auto [L3,p2]:N[L2]){ if(L3==L1||p2==p1) continue; if(common[L3].empty()) touched.push_back(L3); common[L3].push_back({L2,p2}); }
    }
    for(int L3:touched){ auto&cs=common[L3];
      for(size_t s=0;s<cs.size();s++) for(size_t t=s+1;t<cs.size();t++){
        int L2=cs[s].first, v2=cs[s].second, L4=cs[t].first, v3=cs[t].second;
        int v1=meet1[L2], v4=meet1[L4];
        int vv[4]={v1,v2,v3,v4}; bool ok=true;
        for(int x=0;x<4;x++)for(int y=x+1;y<4;y++) if(vv[x]==vv[y]) ok=false;
        if(!ok) continue;
        int c1=L[L1].col,c2=L[L2].col,c3=L[L3].col,c4=L[L4].col; int r=(c1==1)+(c2==1)+(c3==1)+(c4==1);
        string key;
        if(r==4) key="RRRR"; else if(r==0) key="BBBB"; else if(r==3) key="3R1B"; else if(r==1) key="1R3B";
        else key = (c1==c3)?"RBRB":"RRBB";
        cnt[key]++; }
      cs.clear(); }
  }
  long long two=0; printf("  quadrilaterals by pattern:");
  for(string k:{"RRRR","BBBB","3R1B","1R3B","RRBB","RBRB"}){ long long v=cnt[k]; if(v%4){printf(" [count %s not divisible by 4!]",k.c_str());} printf(" %s=%lld",k.c_str(),v/4); if(k=="RRBB"||k=="RBRB") two+=v/4; }
  printf("\n  2+2 quadrilaterals = %lld %s\n", two, two==0?"(2+2-FREE)":"");
  // endpoint statistics for cross-plane mixed 2-paths (dense pair table only for small q)
  if((long long)NP*NP <= 400000000LL){
    vector<unsigned short> RX((size_t)NP*NP,0); // RX[X*NP+Z] = # cross-plane mixed paths with red end X, blue end Z
    long long paths=0;
    for(int Y=0;Y<NP;Y++){ auto&v=PL[Y];
      for(int i:v) for(int j:v){ if(L[i].col!=1||L[j].col!=2) continue;
        if(L[i].a==L[j].a&&L[i].b==L[j].b&&L[i].e==L[j].e) continue; // in-plane
        for(int X:LP[i]) if(X!=Y) for(int Z:LP[j]) if(Z!=Y){ RX[(size_t)X*NP+Z]++; paths++; } } }
    long long pairs1=0,pairs2=0,maxor=0,maxun=0, both=0; long long unordered_pairs=(long long)NP*(NP-1)/2;
    for(int X=0;X<NP;X++) for(int Z=X+1;Z<NP;Z++){ int a=RX[(size_t)X*NP+Z], b=RX[(size_t)Z*NP+X];
      maxor=max(maxor,(long long)max(a,b)); maxun=max(maxun,(long long)(a+b)); if(a+b>=1) pairs1++; if(a+b>=2) pairs2++; if(a&&b) both++; }
    printf("  cross-plane mixed 2-paths=%lld  (=(q-1)^2*I_crossplane? I_crossplane=%lld)\n",paths,IRB-Iplane);
    printf("  unordered point pairs=%lld  with>=1 mixed path: %lld (frac %.4f)  with>=2: %lld  max per orientation=%lld  max per pair=%lld  pairs with both orientations=%lld\n",
      unordered_pairs,pairs1,(double)pairs1/unordered_pairs,pairs2,maxor,maxun,both);
  }
  return 0;
}
