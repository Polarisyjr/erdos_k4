// Round 6 tool: colored quadrilateral counts and 2+2-free local search on algebraic hosts in F_q^4 (q odd prime).
// Build: g++ -O2 -std=c++17 -o round6_c4tool round6_c4tool.cpp
// Usage:
//   round6_c4tool stats  <host> <q> <coloring> [m]
//   round6_c4tool search <host> <q> <forbid> <seconds> <seed>
// hosts: monsterA | wenger | v5 | full (full = all lines of AG(4,q), only for q=3)
// colorings for stats: lin (monsterA: slope of A in [0,m) red, [m,2m) blue),
//                      slope (v5/wenger: line slope a / direction t in [0,m) red, [m,2m) blue),
//                      sidon (monsterA/v5: red [0,k), blue c+k*[0,k), k=floor(sqrt q))
// forbid for search: 22 (no quadrilateral with exactly two red and two blue lines) | alt (no RBRB) | pair (no RRBB)
#include <bits/stdc++.h>
using namespace std;
typedef long long ll;

int q;
vector<vector<int>> lines;         // line -> q point ids
vector<vector<int>> ptLines;       // point -> line ids
vector<array<int,4>> lineParam;    // host parameters (for colorings)
int NP;

int pid(int a,int b,int c,int d){ return ((a*q+b)*q+c)*q+d; }
int md(ll x){ x%=q; if(x<0) x+=q; return (int)x; }

void addLine(const vector<int>& pts, array<int,4> par){
    lines.push_back(pts); lineParam.push_back(par);
}

void buildHost(const string& host){
    NP=q*q*q*q; lines.clear(); lineParam.clear();
    if(host=="monsterA"){
        // A=(a1,a0), B=(b1,b0) slope/intercept pairs; C = M1 A + M2 B, M1=diag(1,2), M2=[[0,1],[1,0]]
        for(int a1=0;a1<q;a1++)for(int a0=0;a0<q;a0++)for(int b1=0;b1<q;b1++)for(int b0=0;b0<q;b0++){
            int c1=md(a1+b0), c0=md(2*a0+b1);
            vector<int> pts(q);
            for(int x=0;x<q;x++) pts[x]=pid(x,md((ll)a1*x+a0),md((ll)b1*x+b0),md((ll)c1*x+c0));
            addLine(pts,{a1,a0,b1,b0});
        }
    } else if(host=="v5"){
        // (x, a x + b, a^2 x + d, b x + e)
        for(int a=0;a<q;a++)for(int b=0;b<q;b++)for(int d=0;d<q;d++)for(int e=0;e<q;e++){
            vector<int> pts(q);
            for(int x=0;x<q;x++) pts[x]=pid(x,md((ll)a*x+b),md((ll)a*a%q*x+d),md((ll)b*x+e));
            addLine(pts,{a,b,d,e});
        }
    } else if(host=="wenger"){
        // direction (1,t,t^2,t^3), base (0,y,z,w)
        for(int t=0;t<q;t++)for(int y=0;y<q;y++)for(int z=0;z<q;z++)for(int w=0;w<q;w++){
            vector<int> pts(q);
            int t2=md((ll)t*t), t3=md((ll)t2*t);
            for(int x=0;x<q;x++) pts[x]=pid(x,md(y+(ll)t*x),md(z+(ll)t2*x),md(w+(ll)t3*x));
            addLine(pts,{t,y,z,w});
        }
    } else if(host=="full"){
        set<vector<int>> seen;
        for(int P=0;P<NP;P++){
            int p[4]={P/(q*q*q),(P/(q*q))%q,(P/q)%q,P%q};
            // directions with first nonzero = 1
            for(int D=1; D<NP; D++){
                int d[4]={D/(q*q*q),(D/(q*q))%q,(D/q)%q,D%q};
                int f=0; while(d[f]==0) f++;
                if(d[f]!=1) continue;
                vector<int> pts(q);
                for(int s=0;s<q;s++) pts[s]=pid(md(p[0]+s*d[0]),md(p[1]+s*d[1]),md(p[2]+s*d[2]),md(p[3]+s*d[3]));
                vector<int> key=pts; sort(key.begin(),key.end());
                if(seen.count(key)) continue;
                seen.insert(key); addLine(pts,{D,0,0,0});
            }
        }
    } else { fprintf(stderr,"unknown host\n"); exit(1); }
    ptLines.assign(NP,{});
    for(int L=0;L<(int)lines.size();L++) for(int P:lines[L]) ptLines[P].push_back(L);
}

// enumerate all quadrilaterals of the (sub)family given by mask active[L]; callback with cyclic lines.
// Each unoriented quadrilateral is reported exactly once (X = minimum vertex, Z = opposite vertex).
template<class F> void enumC4(const vector<char>& active, F cb){
    vector<vector<array<int,3>>> bucket(NP);
    vector<int> touched;
    for(int X=0;X<NP;X++){
        touched.clear();
        for(int L1:ptLines[X]) if(active[L1]) for(int Y:lines[L1]) if(Y>X) for(int L2:ptLines[Y]) if(L2!=L1 && active[L2]) for(int Z:lines[L2]) if(Z>X && Z!=Y){
            if(bucket[Z].empty()) touched.push_back(Z);
            bucket[Z].push_back({L1,Y,L2});
        }
        for(int Z:touched){
            auto& b=bucket[Z];
            for(size_t i=0;i<b.size();i++)for(size_t j=i+1;j<b.size();j++){
                if(b[i][1]==b[j][1]) continue;
                int a=b[i][0],c=b[i][2],e=b[j][0],g=b[j][2];
                if(a==e||a==g||c==e||c==g) continue;
                cb(a,c,g,e); // cyclic: L1=a (X..Y), L2=c (Y..Z), L3=g (Z..Y'), L4=e (Y'..X)
            }
            b.clear();
        }
    }
}

// pattern of 4 cyclic colors (1=R,2=B): 0 mono, 1 three-one, 2 alternating, 3 paired
int pattern(int c1,int c2,int c3,int c4){
    int r=(c1==1)+(c2==1)+(c3==1)+(c4==1);
    if(r==0||r==4) return 0;
    if(r==1||r==3) return 1;
    if(c1==c3) return 2;
    return 3;
}

vector<int> col;
ll IRB(){ ll s=0; for(int X=0;X<NP;X++){ ll r=0,b=0; for(int L:ptLines[X]){ if(col[L]==1) r++; else if(col[L]==2) b++; } s+=r*b; } return s; }

void colorScheme(const string& host,const string& scheme,int m){
    col.assign(lines.size(),0);
    int k=(int)floor(sqrt((double)q)); while((k+1)*(k+1)<=q) k++;
    for(size_t L=0;L<lines.size();L++){
        int v = lineParam[L][0]; // monsterA: a1 ; v5: a ; wenger: t
        if(scheme=="lin"||scheme=="slope"){
            if(v<m) col[L]=1; else if(v<2*m) col[L]=2;
        } else if(scheme=="sidon"){
            // red {0..k-1}; blue {c + j k}, j<k ; choose c=2k so that sumsets avoid each other when possible
            if(v<k) col[L]=1;
            else { for(int j=0;j<k;j++) if(md(2*k+(ll)j*k)==v) col[L]=2; }
        } else if(scheme=="all"){ col[L]=1;
        } else if(scheme=="cubic"){
            // monsterA only: lambda(P) = c1*a1 + c2*a0 + c3*b1 + c4*b0 with lambda(w(t)) = p0 + p1 t + p2 t^2 + p3 t^3 having no root;
            // red iff lambda = 0, blue iff lambda in {1..(q-1)/2}
            static int c[4]={-1,0,0,0};
            if(c[0]<0){
                for(int p0=1;p0<q && c[0]<0;p0++)for(int p1=0;p1<q && c[0]<0;p1++){ // p(t)=t^3+p1 t+p0
                    bool root=false; for(int t=0;t<q;t++) if(md((ll)t*t%q*t+(ll)p1*t+p0)==0) root=true;
                    if(!root){ int p2=0,p3=1; c[0]=p0; c[1]=p3; c[2]=md(p1+p3); c[3]=md(-p0-p2); }
                }
            }
            auto& P=lineParam[L];
            int lam=md((ll)c[0]*P[0]+(ll)c[1]*P[1]+(ll)c[2]*P[2]+(ll)c[3]*P[3]);
            if(lam==0) col[L]=1; else if(lam<=(q-1)/2) col[L]=2;
        }
    }
}

int main(int argc,char**argv){
    if(argc<4){ fprintf(stderr,"usage\n"); return 1; }
    string mode=argv[1], host=argv[2]; q=atoi(argv[3]);
    buildHost(host);
    // degree statistics
    int dmin=INT_MAX,dmax=0; for(int X=0;X<NP;X++){ dmin=min(dmin,(int)ptLines[X].size()); dmax=max(dmax,(int)ptLines[X].size()); }
    if(mode=="stats"){
        string scheme=argv[4]; int m = argc>5? atoi(argv[5]) : (q+1)/4;
        colorScheme(host,scheme,m);
        vector<char> act(lines.size()); int nR=0,nB=0;
        for(size_t L=0;L<lines.size();L++){ act[L]= col[L]!=0; nR+=col[L]==1; nB+=col[L]==2; }
        ll cnt[4]={0,0,0,0};
        enumC4(act,[&](int a,int b,int c,int d){ cnt[pattern(col[a],col[b],col[c],col[d])]++; });
        ll irb=IRB();
        printf("host=%s q=%d scheme=%s m=%d hostlines=%zu deg[%d,%d] red=%d blue=%d I_RB=%lld I_RB/q^5=%.4f I_RB/q^6=%.5f quads: mono=%lld three-one=%lld alternating=%lld paired=%lld\n",
            host.c_str(),q,scheme.c_str(),m,lines.size(),dmin,dmax,nR,nB,irb,irb/pow(q,5),irb/pow(q,6),cnt[0],cnt[1],cnt[2],cnt[3]);
        return 0;
    }
    if(mode=="search"){
        string forbid=argv[4]; double secs=atof(argv[5]); unsigned seed=atoi(argv[6]);
        mt19937 rng(seed);
        int nL=lines.size();
        vector<char> act(nL,1);
        vector<array<int,4>> quads;
        enumC4(act,[&](int a,int b,int c,int d){ quads.push_back({a,b,c,d}); });
        vector<vector<int>> lq(nL);
        for(size_t i=0;i<quads.size();i++) for(int j=0;j<4;j++) lq[quads[i][j]].push_back(i);
        auto bad=[&](int c1,int c2,int c3,int c4)->int{
            if(!c1||!c2||!c3||!c4) return 0;
            int p=pattern(c1,c2,c3,c4);
            if(forbid=="22") return p>=2;
            if(forbid=="alt") return p==2;
            if(forbid=="pair") return p==3;
            return 0;
        };
        col.assign(nL,0);
        vector<int> dR(NP,0),dB(NP,0);
        vector<int> viol(nL,0); // number of bad quads containing line
        ll V=0, I=0;
        auto quadBad=[&](int id){ auto&Q=quads[id]; return bad(col[Q[0]],col[Q[1]],col[Q[2]],col[Q[3]]); };
        auto deltaI=[&](int L,int nc)->ll{
            ll d=0; int oc=col[L];
            for(int X:lines[L]){
                ll r=dR[X],b=dB[X];
                ll before=r*b;
                if(oc==1) r--; else if(oc==2) b--;
                if(nc==1) r++; else if(nc==2) b++;
                d+=r*b-before;
            }
            return d;
        };
        auto deltaV=[&](int L,int nc)->ll{
            ll d=0; int oc=col[L];
            for(int id:lq[L]){ int b0=quadBad(id); col[L]=nc; int b1=quadBad(id); col[L]=oc; d+=b1-b0; }
            return d;
        };
        auto apply=[&](int L,int nc){
            int oc=col[L];
            for(int id:lq[L]){ int b0=quadBad(id); col[L]=nc; int b1=quadBad(id); col[L]=oc;
                if(b0!=b1){ int s=b1-b0; V+=s; for(int j=0;j<4;j++) viol[quads[id][j]]+=s; } }
            for(int X:lines[L]){ ll r=dR[X],b=dB[X]; I-=r*b; if(oc==1) dR[X]--; else if(oc==2) dB[X]--; if(nc==1) dR[X]++; else if(nc==2) dB[X]++; I+=(ll)dR[X]*dB[X]; }
            col[L]=nc;
        };
        // feasible-best tracking: repair copy
        ll best=-1; vector<int> bestCol;
        auto repairAndRecord=[&](){
            vector<int> save=col; vector<int> sdR=dR,sdB=dB,sv=viol; ll sV=V,sI=I;
            while(V>0){ int w=-1,wv=0; for(int L=0;L<nL;L++) if(viol[L]>wv){wv=viol[L];w=L;} apply(w,0); }
            // greedy fill
            bool improved=true;
            while(improved){ improved=false;
                vector<int> ord(nL); iota(ord.begin(),ord.end(),0); shuffle(ord.begin(),ord.end(),rng);
                for(int L:ord) if(col[L]==0){ for(int nc=1;nc<=2;nc++){ if(deltaV(L,nc)==0 && deltaI(L,nc)>0){ apply(L,nc); improved=true; break; } } }
            }
            if(I>best){ best=I; bestCol=col; }
            col=save; dR=sdR; dB=sdB; viol=sv; V=sV; I=sI;
        };
        // init random
        for(int L=0;L<nL;L++){ int nc=rng()%3; apply(L,nc); }
        double W=2.0; // penalty weight per violated quadrilateral
        auto t0=chrono::steady_clock::now();
        double T=2.0; ll it=0;
        while(true){
            it++;
            if((it&1023)==0){
                double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
                if(el>secs) break;
                T=2.0*(1-el/secs)+0.05;
                if((it&((1<<17)-1))==0) repairAndRecord();
            }
            int L=rng()%nL; int nc=rng()%3; if(nc==col[L]) continue;
            double d = (double)deltaI(L,nc) - W*(double)deltaV(L,nc);
            if(d>=0 || exp(d/T) > (rng()/(double)rng.max())) apply(L,nc);
        }
        repairAndRecord();
        int nR=0,nB=0; for(int c:bestCol){ nR+=c==1; nB+=c==2; }
        printf("search host=%s q=%d forbid=%s hostquads=%zu secs=%.0f seed=%u best_I_RB=%lld I_RB/q^5=%.4f I_RB/q^6=%.5f red=%d blue=%d\n",
            host.c_str(),q,forbid.c_str(),quads.size(),secs,seed,best,best/pow(q,5),best/pow(q,6),nR,nB);
        // independent recheck of the best coloring
        col=bestCol; vector<char> a2(nL); for(int L=0;L<nL;L++) a2[L]=col[L]!=0;
        ll cnt[4]={0,0,0,0}; enumC4(a2,[&](int a,int b,int c,int d){ cnt[pattern(col[a],col[b],col[c],col[d])]++; });
        printf("  recheck: I_RB=%lld mono=%lld three-one=%lld alternating=%lld paired=%lld\n",IRB(),cnt[0],cnt[1],cnt[2],cnt[3]);
        return 0;
    }
    return 0;
}
