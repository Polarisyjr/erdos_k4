// Round 11a: adversarial search over GLOBAL slope fields alpha : K^3 -> K, maximising a surrogate of
// CL(alpha) = mean over Wenger base points of alpha(G_X0).
// Geometry (built in K^4 by round11a_dump.py from round11a_core.Geometry): for base point k and vertex v,
// the star-line index S[k][v], second-line index L2[k][v], offset u[k][v]; for each far step delta, the
// far point (t,y,w) part of the key.  z of far point = alpha(S)*u + alpha(L2)*delta (field ops by tables).
// Score per base point (mode):
//   0  Caro-Wei sum  sum_v 1/(deg v + 1)          (lower bound on alpha(G))
//   1  greedy min-degree independent set size      (lower bound on alpha(G))
//   2  -e(G)                                       (minimise quadrilaterals through base points)
//   3  number of vertices of degree 0              (isolated vertices)
//   4  #base points with e(G) <= theta*|V| (as count) + tiny tie-break -e/(|V| q^3)
//   5  exp(-e(G)/(theta |V|))                      (smooth count of sparse base points)
//   6  -e(G)/|V| on a subset S only (theta = fraction of base points; theta < 0: S = {x0 = 0})
// Objective = sum over base points.  Single-entry moves alpha[l] <- random value; simulated annealing.
// Usage: round11a_anneal geomfile mode iters T0 T1 seed outfile [init_alpha_file] [theta]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <random>
#include <algorithm>
#include <chrono>
using namespace std;

int q, nB, nV, nd, NL;
vector<int> Aadd, Mmul, S, L2, U, DL, KB;  // KB[(k*nV+v)*nd+j] = key without z (z multiplied by q)
vector<int> alpha_;
int mode; double theta;
vector<int> stamp, cnt, head;
int curstamp = 0;

struct Eval { double score; long edges; };

static vector<int> keys, deg, nxt;
static vector<int> adjStart, adjList;

Eval eval_bp(int k) {
    int nk = nV * nd;
    keys.resize(nk);
    deg.assign(nV, 0);
    curstamp++;
    const int q2 = q * q, q3 = q2 * q;
    (void)q3;
    for (int v = 0; v < nV; v++) {
        int c = alpha_[S[k * nV + v]], c2 = alpha_[L2[k * nV + v]];
        int zP = Mmul[c * q + U[k * nV + v]];
        for (int j = 0; j < nd; j++) {
            int z = Aadd[zP * q + Mmul[c2 * q + DL[j]]];
            int key = KB[(long)(k * nV + v) * nd + j] + z * q;
            keys[v * nd + j] = key;
            if (stamp[key] != curstamp) { stamp[key] = curstamp; cnt[key] = 0; }
            cnt[key]++;
        }
    }
    long e = 0;
    for (int v = 0; v < nV; v++)
        for (int j = 0; j < nd; j++) {
            int c = cnt[keys[v * nd + j]];
            deg[v] += c - 1;
        }
    for (int v = 0; v < nV; v++) e += deg[v];
    e /= 2;
    Eval r; r.edges = e;
    if (mode == 0) {
        double s = 0; for (int v = 0; v < nV; v++) s += 1.0 / (deg[v] + 1); r.score = s;
    } else if (mode == 2) {
        r.score = -(double)e;
    } else if (mode == 3) {
        int s = 0; for (int v = 0; v < nV; v++) s += (deg[v] == 0); r.score = s;
    } else if (mode == 6) {
        r.score = -(double)e / nV;
    } else if (mode == 5) {
        r.score = exp(-(double)e / (theta * nV));
    } else if (mode == 4) {
        r.score = (e <= theta * nV ? 1.0 : 0.0) - 1e-3 * (double)e / nV;
    } else {
        // build adjacency: group vertices by key via head lists
        curstamp++;
        nxt.assign(nk, -1);
        for (int i = 0; i < nk; i++) {
            int key = keys[i];
            if (stamp[key] != curstamp) { stamp[key] = curstamp; head[key] = -1; }
            nxt[i] = head[key]; head[key] = i;
        }
        adjStart.assign(nV + 1, 0);
        for (int v = 0; v < nV; v++) adjStart[v + 1] = adjStart[v] + deg[v];
        adjList.assign(adjStart[nV], 0);
        vector<int> fill(adjStart.begin(), adjStart.end() - 1);
        for (int i = 0; i < nk; i++) {
            int v = i / nd;
            for (int p = head[keys[i]]; p != -1; p = nxt[p]) {
                int w = p / nd;
                if (w != v) adjList[fill[v]++] = w;
            }
        }
        // greedy min degree with bucket queue
        vector<int> d(deg.begin(), deg.end());
        vector<char> alive(nV, 1);
        int maxd = 0; for (int v = 0; v < nV; v++) maxd = max(maxd, d[v]);
        vector<vector<int>> B(maxd + 1);
        for (int v = 0; v < nV; v++) B[d[v]].push_back(v);
        int taken = 0, cur = 0, remaining = nV;
        while (remaining > 0) {
            cur = 0;
            int v = -1;
            while (v < 0) {
                while (cur <= maxd && B[cur].empty()) cur++;
                int cand = B[cur].back(); B[cur].pop_back();
                if (alive[cand] && d[cand] == cur) v = cand;
            }
            taken++;
            alive[v] = 0; remaining--;
            for (int p = adjStart[v]; p < adjStart[v + 1]; p++) {
                int w = adjList[p];
                if (!alive[w]) continue;
                alive[w] = 0; remaining--;
                for (int p2 = adjStart[w]; p2 < adjStart[w + 1]; p2++) {
                    int x = adjList[p2];
                    if (alive[x]) { d[x]--; B[d[x]].push_back(x); }
                }
            }
        }
        r.score = taken;
    }
    return r;
}

int main(int argc, char** argv) {
    if (argc < 8) { fprintf(stderr, "usage\n"); return 1; }
    FILE* f = fopen(argv[1], "rb");
    int hdr[4];
    if (fread(hdr, 4, 4, f) != 4) return 1;
    q = hdr[0]; nB = hdr[1]; nV = hdr[2]; nd = hdr[3]; NL = q * q * q;
    auto rd = [&](vector<int>& a, long n) { a.resize(n); if ((long)fread(a.data(), 4, n, f) != n) exit(2); };
    rd(Aadd, q * q); rd(Mmul, q * q); rd(S, (long)nB * nV); rd(L2, (long)nB * nV); rd(U, (long)nB * nV);
    rd(DL, nd); rd(KB, (long)nB * nV * nd);
    fclose(f);
    mode = atoi(argv[2]);
    long iters = atol(argv[3]);
    double T0 = atof(argv[4]), T1 = atof(argv[5]);
    unsigned seed = atoi(argv[6]);
    theta = argc > 9 ? atof(argv[9]) : 0.25;
    mt19937_64 rng(seed);
    alpha_.resize(NL);
    if (argc > 8 && strcmp(argv[8], "-") != 0) {
        FILE* g = fopen(argv[8], "r");
        for (int i = 0; i < NL; i++) if (fscanf(g, "%d", &alpha_[i]) != 1) exit(3);
        fclose(g);
    } else {
        for (int i = 0; i < NL; i++) alpha_[i] = rng() % q;
    }
    int NK = q * q * q * q;
    stamp.assign(NK, 0); cnt.assign(NK, 0); head.assign(NK, -1);
    // lines -> affected base points
    vector<vector<int>> aff(NL);
    for (int k = 0; k < nB; k++) {
        vector<int> ls;
        for (int v = 0; v < nV; v++) { ls.push_back(S[k * nV + v]); ls.push_back(L2[k * nV + v]); }
        sort(ls.begin(), ls.end()); ls.erase(unique(ls.begin(), ls.end()), ls.end());
        for (int l : ls) aff[l].push_back(k);
    }
    // mode 6: minimise sum of e over a subset S of base points (theta = fraction; theta < 0: S = {x0 = 0})
    vector<char> inS(nB, 1);
    if (mode == 6) {
        for (int k = 0; k < nB; k++) {
            if (theta < 0) inS[k] = (k < q * q);
            else inS[k] = ((double)((unsigned)((unsigned long)k * 2654435761UL) & 0xffffffffUL) / 4294967296.0) < theta;
        }
        int c = 0; for (int k = 0; k < nB; k++) c += inS[k];
        fprintf(stderr, "subset S: %d of %d base points\n", c, nB);
    }
    vector<double> sc(nB); vector<long> ed(nB);
    double tot = 0; long totE = 0;
    for (int k = 0; k < nB; k++) { Eval r = eval_bp(k); if (mode == 6 && !inS[k]) r.score = 0; sc[k] = r.score; ed[k] = r.edges; tot += r.score; totE += r.edges; }
    fprintf(stderr, "init score %.3f (per bp %.3f), edges/bp/|V| %.3f\n", tot, tot / nB, (double)totE / nB / nV);
    double best = tot; vector<int> bestA = alpha_;
    auto t0 = chrono::steady_clock::now();
    vector<double> nsc; vector<long> ned;
    for (long it = 0; it < iters; it++) {
        double T = T0 * pow(T1 / T0, (double)it / iters);
        int l = rng() % NL;
        int old = alpha_[l], nw = rng() % q;
        if (nw == old) continue;
        alpha_[l] = nw;
        double d = 0;
        auto& A = aff[l];
        nsc.resize(A.size()); ned.resize(A.size());
        for (size_t i = 0; i < A.size(); i++) { Eval r = eval_bp(A[i]); if (mode == 6 && !inS[A[i]]) r.score = 0; nsc[i] = r.score; ned[i] = r.edges; d += r.score - sc[A[i]]; }
        uniform_real_distribution<double> ur(0, 1);
        if (d >= 0 || ur(rng) < exp(d / T)) {
            for (size_t i = 0; i < A.size(); i++) { totE += ned[i] - ed[A[i]]; sc[A[i]] = nsc[i]; ed[A[i]] = ned[i]; }
            tot += d;
            if (tot > best + 1e-9) { best = tot; bestA = alpha_; }
        } else alpha_[l] = old;
        if (it % (iters / 20 + 1) == 0) {
            double secs = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            fprintf(stderr, "it %ld T %.4f score %.3f (per bp %.3f) best %.3f edges/bp/|V| %.3f [%.0fs]\n", it, T, tot,
                    tot / nB, best / nB, (double)totE / nB / nV, secs);
        }
    }
    FILE* o = fopen(argv[7], "w");
    for (int i = 0; i < NL; i++) fprintf(o, "%d\n", bestA[i]);
    fclose(o);
    printf("best score %.4f per bp %.4f\n", best, best / nB);
    return 0;
}
