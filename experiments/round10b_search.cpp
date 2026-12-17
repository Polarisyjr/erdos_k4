// Round 10b search: 2+2-free colourings of K_q restricted to a set CL of
// c-classes, maximising the cross-copy part of the (truncated) I_RB.
//
// Exact 2+2 penalty (zero iff 2+2-free):
//   pen = sum over unordered point pairs {X,Z} of  C(mix,2) + rr*bb
//         (mix/rr/bb = numbers of CROSS-PLANE coloured 2-paths X-Y-Z)
//       + number of 2+2 quadrilaterals lying in a single plane Pi_{a,b,e}.
// Two cross-plane 2-paths with equal endpoints never share a line (check S5 of
// round10b_structure.py), so each such pair is a genuine quadrilateral; every
// quadrilateral with lines in >= 2 planes has a diagonal whose two 2-paths are
// cross-plane; quadrilaterals inside one plane are counted by the planar term.
//
// usage: round10b_search q classes(comma) K0 seconds seed init out
//   init in {rand, empty, KC, K2, A4}
// Objective: sum over points with d_R+d_B <= K0*q of sum_{c!=c'} d^c_R d^{c'}_B.
#include <bits/stdc++.h>
using namespace std;
int q,k; vector<int> CL; int NP, NL;
mt19937_64 rng;
inline int md(long long a){a%=q; if(a<0)a+=q; return (int)a;}
struct LineInfo{int a,b,ci,d,e; int plane; array<int,16> pt;};
vector<LineInfo> LI; vector<vector<int>> PL; // point -> lines
vector<vector<int>> planeLines;              // plane id -> lines
vector<signed char> col;                     // 0 none,1 R,2 B
vector<int> dR, dB;                          // per point per class: NP*k
vector<int> tR, tB;
vector<uint16_t> MIX, RR, BB;                // unordered pair tables
double K0;
inline size_t pidx(int X,int Z){ if(X>Z) swap(X,Z); return (size_t)X*NP+Z; }
inline long long g(long long m,long long r,long long b){return m*(m-1)/2 + r*b;}
long long pointObj(int X){ if(tR[X]+tB[X] > K0*q) return 0; long long s=(long long)tR[X]*tB[X];
  for(int i=0;i<k;i++) s-= (long long)dR[X*k+i]*dB[X*k+i]; return s; }
// planar: intersection of two lines in the same plane: slopes c, intercepts d
inline int planarMeet(int L1,int L2){ // returns x or -1 if parallel
  int c1=CL[LI[L1].ci], c2=CL[LI[L2].ci]; if(c1==c2) return -1;
  // c1 x + d1 = c2 x + d2 -> x = (d2-d1)/(c1-c2)
  int num=md(LI[L2].d-LI[L1].d), den=md(c1-c2); int inv=1; for(int t=0;t<q-2;t++) inv=md((long long)inv*den);
  return md((long long)num*inv); }
long long planarCount(int L, int cL){ // # planar 2+2 quads containing L with L coloured cL
  if(cL==0) return 0; auto& P=planeLines[LI[L].plane]; vector<int> nb; vector<int> xs;
  for(int M:P) if(M!=L && col[M]){ int x=planarMeet(L,M); if(x>=0){nb.push_back(M); xs.push_back(x);} }
  long long cnt=0;
  for(size_t i=0;i<nb.size();i++) for(size_t j=i+1;j<nb.size();j++){
    if(xs[i]==xs[j]) continue; int L2=nb[i], L4=nb[j];
    int x23=0; for(int L3:P){ if(L3==L||L3==L2||L3==L4||!col[L3]) continue;
      int a=planarMeet(L2,L3), b=planarMeet(L4,L3); if(a<0||b<0) continue;
      // vertices: (xs[i] on L), (a on L2/L3), (b on L3/L4), (xs[j]); distinct points in plane <=> distinct (x) along L3 etc.
      if(a==b) continue;            // L2,L3,L4 concurrent on L3 => v2==v3
      if(a==xs[i]) continue;        // v1==v2 (both on L2)
      if(b==xs[j]) continue;        // v3==v4 (both on L4)
      int c1=cL,c2=col[L2],c3=col[L3],c4=col[L4]; int r=(c1==1)+(c2==1)+(c3==1)+(c4==1);
      if(r==2) cnt++; (void)x23; }
  }
  return cnt; }
// cross-plane delta when L changes colour o->n; if apply, update tables
long long crossDelta(int L,int o,int n,bool apply){
  long long d=0; auto& li=LI[L];
  for(int yi=0;yi<q;yi++){ int Y=li.pt[yi];
    for(int M:PL[Y]){ if(M==L||!col[M]||LI[M].plane==li.plane) continue; int cm=col[M];
      for(int xi=0;xi<q;xi++){ if(xi==yi) continue; int X=li.pt[xi];
        for(int zi=0;zi<q;zi++){ if(zi==yi) continue; int Z=LI[M].pt[zi];
          size_t id=pidx(X,Z); long long m=MIX[id],r=RR[id],b=BB[id]; long long before=g(m,r,b);
          auto rem=[&](int c){ if(c==0) return; if(c!=cm) m--; else if(c==1) r--; else b--; };
          auto add=[&](int c){ if(c==0) return; if(c!=cm) m++; else if(c==1) r++; else b++; };
          rem(o); add(n); d+= g(m,r,b)-before;
          if(apply){MIX[id]=m;RR[id]=r;BB[id]=b;} } } } }
  return d; }
long long objDelta(int L,int o,int n,bool apply){
  long long d=0; int ci=LI[L].ci;
  for(int xi=0;xi<q;xi++){ int X=LI[L].pt[xi]; long long before=pointObj(X);
    if(o==1){dR[X*k+ci]--;tR[X]--;} else if(o==2){dB[X*k+ci]--;tB[X]--;}
    if(n==1){dR[X*k+ci]++;tR[X]++;} else if(n==2){dB[X*k+ci]++;tB[X]++;}
    d+=pointObj(X)-before;
    if(!apply){ if(n==1){dR[X*k+ci]--;tR[X]--;} else if(n==2){dB[X*k+ci]--;tB[X]--;}
                if(o==1){dR[X*k+ci]++;tR[X]++;} else if(o==2){dB[X*k+ci]++;tB[X]++;} } }
  return d; }
long long curObj=0, curPen=0;
void setColor(int L,int n){ int o=col[L]; if(o==n) return;
  long long pd=planarCount(L,n)-planarCount(L,o);
  long long cd=crossDelta(L,o,n,true); long long od=objDelta(L,o,n,true);
  col[L]=n; curPen+=cd+pd; curObj+=od; }
int main(int argc,char**argv){
  q=atoi(argv[1]); {string s=argv[2]; stringstream ss(s); string t; while(getline(ss,t,',')) CL.push_back(stoi(t));} k=CL.size();
  K0=atof(argv[3]); double secs=atof(argv[4]); rng.seed(atoll(argv[5])); string init=argv[6]; string out=argv[7];
  NP=q*q*q*q; PL.assign(NP,{}); map<array<int,3>,int> planeId;
  for(int a=0;a<q;a++)for(int b=0;b<q;b++)for(int ci=0;ci<k;ci++)for(int d=0;d<q;d++)for(int e=0;e<q;e++){
    LineInfo l; l.a=a;l.b=b;l.ci=ci;l.d=d;l.e=e; int c=CL[ci];
    array<int,3> key={a,b,e}; if(!planeId.count(key)){int id=planeId.size(); planeId[key]=id; planeLines.push_back({});}
    l.plane=planeId[key];
    for(int x=0;x<q;x++){int y=md(a*x+b),z=md(c*x+d),w=md(b*x+e); l.pt[x]=((x*q+y)*q+z)*q+w;}
    int id=LI.size(); LI.push_back(l); planeLines[l.plane].push_back(id); for(int x=0;x<q;x++) PL[l.pt[x]].push_back(id); }
  NL=LI.size(); col.assign(NL,0); dR.assign(NP*k,0); dB.assign(NP*k,0); tR.assign(NP,0); tB.assign(NP,0);
  MIX.assign((size_t)NP*NP,0); RR.assign((size_t)NP*NP,0); BB.assign((size_t)NP*NP,0);
  auto cidx=[&](int c){ for(int i=0;i<k;i++) if(CL[i]==c) return i; return -1; };
  for(int L=0;L<NL;L++){ auto&l=LI[L]; int c=CL[l.ci]; int want=0;
    if(init=="rand") want=rng()%3;
    else if(init=="KC"){ if(c==0&&l.a!=0) want=1; else if(l.a==0&&c!=0 && 2*c<q) want=2; } // C' = {1..(q-1)/2} ∩ classes
    else if(init=="K2"){ if(l.a==0&&c==1) want=2; else if((c==0&&l.a!=0)||(c==1&&l.a==1)) want=1; }
    else if(init=="A4"){ if(l.a==0) want=1; else if(c==0) want=2; }
    if(want) setColor(L,want); }
  (void)cidx;
  fprintf(stderr,"init %s: obj=%lld pen=%lld\n",init.c_str(),curObj,curPen);
  auto t0=chrono::steady_clock::now(); auto el=[&](){return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
  long long bestObj=-1; vector<signed char> best;
  auto record=[&](){ if(curPen==0 && curObj>bestObj){bestObj=curObj; best=col;} };
  record();
  // phase 1: annealing with rising lambda
  double T0=atof(getenv("T0")?getenv("T0"):"1.0")*q, lam=atof(getenv("LAM")?getenv("LAM"):"1.0"); long long it=0; double phase1=secs*0.7;
  while(el()<phase1){
    for(int rep=0;rep<200;rep++){ it++;
      int L=rng()%NL; int o=col[L]; int n=(o+1+rng()%2)%3;
      double frac=el()/phase1; double T=T0*(1-frac)+0.05; double lamc=lam*pow(40.0,frac);
      long long pd=planarCount(L,n)-planarCount(L,o); long long cd=crossDelta(L,o,n,false); long long od=objDelta(L,o,n,false);
      double df=od-lamc*(cd+pd);
      if(df>=0 || exp(df/T) > (double)(rng()%1000000)/1e6){ crossDelta(L,o,n,true); objDelta(L,o,n,true); col[L]=n; curPen+=cd+pd; curObj+=od; record(); }
    } }
  // phase 2: greedy repair to pen=0 (uncolour lines that reduce penalty most among samples)
  while(curPen>0){ long long bestRed=0; int bl=-1;
    for(int s=0;s<400;s++){ int L=rng()%NL; if(!col[L]) continue; long long red=-(crossDelta(L,col[L],0,false)+planarCount(L,0)-planarCount(L,col[L]));
      if(red>bestRed){bestRed=red;bl=L;} }
    if(bl<0){ for(int L=0;L<NL;L++) if(col[L]){ long long red=-(crossDelta(L,col[L],0,false)-planarCount(L,col[L])); if(red>bestRed){bestRed=red;bl=L;} } }
    if(bl<0) break; setColor(bl,0); }
  record();
  // phase 3: feasible hill climbing (accept pen-preserving moves with obj >= current)
  while(el()<secs){ for(int rep=0;rep<200;rep++){ int L=rng()%NL; int o=col[L]; int n=(o+1+rng()%2)%3;
      long long od=objDelta(L,o,n,false); if(od<0) continue;
      long long pd=planarCount(L,n)-planarCount(L,o); if(pd>0) continue; long long cd=crossDelta(L,o,n,false); if(cd+pd>0) continue;
      crossDelta(L,o,n,true); objDelta(L,o,n,true); col[L]=n; curPen+=cd+pd; curObj+=od; record(); } }
  printf("q=%d classes=%s K0=%.2f init=%s seed=%s it=%lld best_cross=%lld  best/q^5=%.4f best/q^6=%.4f final(obj=%lld pen=%lld)\n",
    q,argv[2],K0,init.c_str(),argv[5],it,bestObj,bestObj/pow(q,5),bestObj/pow(q,6),curObj,curPen);
  FILE*f=fopen(out.c_str(),"w"); for(int L=0;L<NL;L++) if(best.size()&&best[L]) fprintf(f,"%d %d %d %d %d %d\n",LI[L].a,LI[L].b,CL[LI[L].ci],LI[L].d,LI[L].e,(int)best[L]); fclose(f);
  return 0; }
