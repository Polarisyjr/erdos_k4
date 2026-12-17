// Round 10a: lower bounds for alpha(Lambda'_{b0}) with the star labels b0 FIXED (lambda form).
// Input (written by round10a_anneal.py): "nV nE q", the q x q subtraction table of K, then nE lines
// "v1 v2 phi": the edge (v1,v2) of the Wenger closure graph survives iff lam[v1] - lam[v2] == phi
// (phi = 0 on two-time clique edges).  Simulated annealing on |U| - pen * #surviving edges inside U,
// moves: toggle v in U, relabel v.  Output: best |U| with 0 surviving edges (re-checked from scratch).
// Optional init file: nV lines "inU lam".
// Build: g++ -O2 -std=c++17 -o round10a_local round10a_local.cpp
// Usage: round10a_local graphfile seed seconds [initfile|-] [dumpfile]
#include <bits/stdc++.h>
using namespace std;
int q, nV, nE;
vector<vector<int>> Sub;
vector<int> e1, e2, ph, lam, inU;
vector<vector<int>> inc;
mt19937_64 rng;
inline bool kept(int e) { return Sub[lam[e1[e]]][lam[e2[e]]] == ph[e]; }
inline int other(int e, int v) { return e1[e] == v ? e2[e] : e1[e]; }
int keptAt(int v) { int k = 0; for (int e : inc[v]) if (inU[other(e, v)] && kept(e)) k++; return k; }
double urand() { return (rng() >> 11) * (1.0 / 9007199254740992.0); }
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage\n"); return 1; }
    FILE *f = fopen(argv[1], "r");
    if (fscanf(f, "%d %d %d", &nV, &nE, &q) != 3) return 1;
    Sub.assign(q, vector<int>(q));
    for (int i = 0; i < q; i++) for (int j = 0; j < q; j++) if (fscanf(f, "%d", &Sub[i][j]) != 1) return 1;
    e1.resize(nE); e2.resize(nE); ph.resize(nE); inc.assign(nV, {});
    for (int e = 0; e < nE; e++) {
        if (fscanf(f, "%d %d %d", &e1[e], &e2[e], &ph[e]) != 3) return 1;
        inc[e1[e]].push_back(e); inc[e2[e]].push_back(e);
    }
    fclose(f);
    rng.seed(atoll(argv[2]));
    double secs = atof(argv[3]);
    lam.assign(nV, 0); inU.assign(nV, 0);
    for (auto &x : lam) x = rng() % q;
    if (argc >= 5 && string(argv[4]) != "-") {
        FILE *g = fopen(argv[4], "r");
        for (int v = 0; v < nV; v++) if (fscanf(g, "%d %d", &inU[v], &lam[v]) != 2) return 1;
        fclose(g);
    }
    long long KE = 0; int U = 0;
    for (int v = 0; v < nV; v++) U += inU[v];
    for (int e = 0; e < nE; e++) if (inU[e1[e]] && inU[e2[e]] && kept(e)) KE++;
    int bestU = KE == 0 ? U : 0; vector<int> bestIn = inU, bestL = lam;
    auto t0 = chrono::steady_clock::now();
    auto el = [&]() { return chrono::duration<double>(chrono::steady_clock::now() - t0).count(); };
    double lam0 = 0.3, lam1 = 4.0, T0 = 0.6, T1 = 0.02, frac = 0;
    long long it = 0;
    while (true) {
        if ((it & 1023) == 0) { frac = el() / (0.9 * secs); if (frac >= 1) break; }
        it++;
        double pen = lam0 * pow(lam1 / lam0, frac), T = T0 * pow(T1 / T0, frac);
        int v = rng() % nV;
        if (urand() < 0.5) {
            int k = keptAt(v);
            double d = inU[v] ? (-1 + pen * k) : (1 - pen * k);
            if (d >= 0 || urand() < exp(d / T)) {
                if (inU[v]) { inU[v] = 0; U--; KE -= k; } else { inU[v] = 1; U++; KE += k; }
            }
        } else {
            if (!inU[v]) { lam[v] = rng() % q; continue; }
            int old = lam[v], k0 = keptAt(v);
            lam[v] = rng() % q;
            int k1 = keptAt(v);
            double d = -pen * (k1 - k0);
            if (d >= 0 || urand() < exp(d / T)) KE += k1 - k0; else lam[v] = old;
        }
        if (KE == 0 && U > bestU) { bestU = U; bestIn = inU; bestL = lam; }
    }
    while (KE > 0) {
        int bv = -1, bk = 0;
        for (int v = 0; v < nV; v++) if (inU[v]) { int k = keptAt(v); if (k > bk) { bk = k; bv = v; } }
        inU[bv] = 0; U--; KE -= bk;
    }
    for (int pass = 0; pass < 3; pass++)
        for (int v = 0; v < nV; v++) if (!inU[v]) {
            for (int c = 0; c < q && !inU[v]; c++) { lam[v] = c; if (keptAt(v) == 0) { inU[v] = 1; U++; } }
        }
    if (U > bestU) { bestU = U; bestIn = inU; bestL = lam; }
    inU = bestIn; lam = bestL;
    long long chk = 0; int cnt = 0;
    for (int e = 0; e < nE; e++) if (inU[e1[e]] && inU[e2[e]] && kept(e)) chk++;
    for (int v = 0; v < nV; v++) cnt += inU[v];
    printf("graph=%s seed=%s q=%d |V|=%d best|U|=%d recheck_kept=%lld |U|/|V|=%.4f |U|/(q-1)^2=%.3f\n",
           argv[1], argv[2], q, nV, cnt, chk, cnt / (double)nV, cnt / pow(q - 1, 2));
    if (argc >= 6) {
        FILE *o = fopen(argv[5], "w");
        for (int v = 0; v < nV; v++) fprintf(o, "%d %d\n", inU[v], lam[v]);
        fclose(o);
    }
    return 0;
}
