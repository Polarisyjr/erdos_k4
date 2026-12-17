// Round 7: colourings of the sheet graph H_q = Cay(F_q^2, C), C = {(u, -u^3/3) : u != 0}, q prime > 3.
// Every v5-host quadrilateral whose dual points lie on a fixed parabola Pi and in a fixed kappa-class
// is a parallelogram (v, v+a, v+a+b, v+b), a,b in C (see proofs/conlon_round7_random_side.md, section 5).
// This tool searches for colourings (R/B/uncoloured) of the q^2 vertices with no forbidden parallelogram,
// maximising E_RB = #{(v,c): v red, v+c blue, c in C}.
// Build: g++ -O2 -std=c++17 -o round7_hq_search round7_hq_search.cpp
// Usage: round7_hq_search <q> <forbid: pair|22> <seconds> <seed>
// Output: best E_RB found (after repair, recounted from scratch), |R|, |B|, and baselines.
#include <bits/stdc++.h>
using namespace std;
typedef long long ll;
int q, N; vector<int> cu, cs; // C elements (u, s)
int md(ll x){ x%=q; if(x<0) x+=q; return (int)x; }
inline int add(int v,int u,int s){ int x=v/q, t=v%q; return md(x+u)*q+md(t+s); }
inline int sub(int v,int u,int s){ int x=v/q, t=v%q; return md(x-u)*q+md(t-s); }
bool forbidPair=true;
// pattern check for cyclic colours (c0,c1,c2,c3), 1=R 2=B 0=none
inline bool bad(int c0,int c1,int c2,int c3){
    if(!c0||!c1||!c2||!c3) return false;
    int r=(c0==1)+(c1==1)+(c2==1)+(c3==1);
    if(r!=2) return false;
    if(forbidPair) return c0==c1 || c1==c2; // adjacent equal => paired (RRBB rotation)
    return true;
}
vector<int> col;
// number of ordered (v,i,j) forbidden parallelograms containing vertex w (position-weighted, each counted once per position)
ll violAt(int w){
    ll cnt=0; int K=cu.size();
    for(int i=0;i<K;i++) for(int j=0;j<K;j++){
        if(j==i) continue;
        if(md(cu[i]+cu[j])==0) continue;
        int au=cu[i],as=cs[i],bu=cu[j],bs=cs[j];
        // w at position 0
        { int v=w, v1=add(v,au,as), v2=add(v1,bu,bs), v3=add(v,bu,bs); if(bad(col[v],col[v1],col[v2],col[v3])) cnt++; }
        { int v=sub(w,au,as), v1=w, v2=add(v1,bu,bs), v3=add(v,bu,bs); if(bad(col[v],col[v1],col[v2],col[v3])) cnt++; }
        { int v=sub(sub(w,au,as),bu,bs), v1=add(v,au,as), v2=w, v3=add(v,bu,bs); if(bad(col[v],col[v1],col[v2],col[v3])) cnt++; }
        { int v=sub(w,bu,bs), v1=add(v,au,as), v2=add(v1,bu,bs), v3=w; if(bad(col[v],col[v1],col[v2],col[v3])) cnt++; }
    }
    return cnt;
}
ll totalViol(){ ll c=0; int K=cu.size();
    for(int v=0;v<N;v++) for(int i=0;i<K;i++) for(int j=0;j<K;j++){
        if(j==i||md(cu[i]+cu[j])==0) continue;
        int v1=add(v,cu[i],cs[i]), v2=add(v1,cu[j],cs[j]), v3=add(v,cu[j],cs[j]);
        if(bad(col[v],col[v1],col[v2],col[v3])) c++; }
    return c; }
ll rbAt(int w){ // red-blue edges incident to w
    ll c=0; for(size_t i=0;i<cu.size();i++){ int x=add(w,cu[i],cs[i]); if((col[w]==1&&col[x]==2)||(col[w]==2&&col[x]==1)) c++; } return c; }
ll totalRB(){ ll c=0; for(int v=0;v<N;v++) if(col[v]==1) for(size_t i=0;i<cu.size();i++) if(col[add(v,cu[i],cs[i])]==2) c++; return c; }

int main(int argc,char**argv){
    if(argc<5){ fprintf(stderr,"usage: q pair|22 seconds seed\n"); return 1; }
    q=atoi(argv[1]); forbidPair=string(argv[2])=="pair"; double secs=atof(argv[3]); unsigned seed=atoi(argv[4]);
    N=q*q; int inv3=1; while((3*inv3)%q!=1) inv3++;
    for(int u=1;u<q;u++){ cu.push_back(u); cs.push_back(md(-(ll)u*u%q*u%q*inv3)); }
    mt19937 rng(seed);
    // baseline: x-only colouring, red x in A, blue x in A' with (A-A) and (A'-A') meeting only in 0 (pair-free); greedy
    col.assign(N,0);
    // run annealing
    vector<int> best; ll bestRB=-1;
    auto t0=chrono::steady_clock::now();
    double lam=1.0;
    for(int v=0;v<N;v++){ int r=rng()%3; col[v]=r; }
    ll V=totalViol(), E=totalRB();
    double T=2.0; long it=0;
    while(true){
        if((it&1023)==0){ double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count(); if(el>secs) break; T=2.0*(1-el/secs)+0.05; lam = 0.6 + 2.0*el/secs; }
        it++;
        int w=rng()%N; int old=col[w]; int nw=(old+1+rng()%2)%3;
        ll v0=violAt(w), e0=rbAt(w);
        col[w]=nw; ll v1=violAt(w), e1=rbAt(w);
        // violAt counts each forbidden parallelogram once per position of w; w appears once per parallelogram generically
        double d=(double)(e1-e0) - lam*(double)(v1-v0)/1.0;
        if(d>=0 || exp(d/T) > (rng()%1000000)/1e6){ V+=v1-v0; E+=e1-e0;
            if(V==0 && E>bestRB){ bestRB=E; best=col; } }
        else col[w]=old;
    }
    // repair final state too, keep the best
    while(V>0){ int bw=-1; ll bv=0; for(int w=0;w<N;w++) if(col[w]){ ll x=violAt(w); if(x>bv){bv=x;bw=w;} } col[bw]=0; V=totalViol(); }
    E=totalRB(); if(E>bestRB){ bestRB=E; best=col; }
    col=best; ll chkV=totalViol(), chkE=totalRB(); int nr=0,nb=0; for(int v=0;v<N;v++){ nr+=col[v]==1; nb+=col[v]==2; }
    printf("q=%d forbid=%s secs=%.0f seed=%u iters=%ld best_E_RB=%lld recount_E=%lld viol=%lld |R|=%d |B|=%d E/q^2=%.3f E/q^2.5=%.4f bound2phi_q^2.5=%.1f\n",
        q,argv[2],secs,seed,it,bestRB,chkE,chkV,nr,nb,chkE/(double)q/q,chkE/pow(q,2.5),2*1.6180339887*pow(q,2.5));
    return 0;
}
