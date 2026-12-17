// Round 9b: local relaxation of the base-point closure argument.
// Input: round9b_local_graph.py output (Wenger-level closure graph at the origin, field tables).
// Labels: b0[s] (alpha on the q star lines) and B[v] (alpha on the line L(v)).  An edge (v1,v2)
// survives in F_alpha iff H = b0[s1] x4 - b0[s2] x2 + B[v1](x3-x4) + B[v2](x2-x3) = 0.
// Mode "fixed": labels read from an alpha table (q^3 values, index (a q + b) q + e); maximise an
//   independent set U of the surviving graph G_X0 (simulated annealing on |U| - lam * #kept edges).
// Mode "free": labels are optimised too (adversarial local alpha); initial labels from the alpha
//   file if given, else random.
// Output: best |U| with 0 kept edges, re-checked from scratch.
// Build: g++ -O2 -std=c++17 -o round9b_local round9b_local.cpp
// Usage: round9b_local graphfile mode seed seconds [alphafile or -] [dumpfile]
#include <bits/stdc++.h>
using namespace std;
int q, nV, nE;
vector<vector<int>> Ad, Mu;
vector<int> neg_;
vector<array<int, 3>> V;          // s, x4, m
vector<array<int, 7>> E;          // v1 v2 s1 s2 x4 x2 x3
vector<int> c14, c23;             // x3-x4, x2-x3
vector<vector<int>> inc;          // edges at vertex
vector<vector<int>> incS;         // edges using star s (as s1 or s2)
vector<int> b0, B, inU;
mt19937_64 rng;
inline int add(int a, int b) { return Ad[a][b]; }
inline int mul(int a, int b) { return Mu[a][b]; }
inline int sub(int a, int b) { return Ad[a][neg_[b]]; }
inline bool kept(int e) {
    auto &x = E[e];
    int h = sub(mul(b0[x[2]], x[4]), mul(b0[x[3]], x[5]));
    h = add(h, mul(B[x[0]], c14[e]));
    h = add(h, mul(B[x[1]], c23[e]));
    return h == 0;
}
inline int other(int e, int v) { return E[e][0] == v ? E[e][1] : E[e][0]; }
int keptAt(int v) {  // kept edges from v to U (v itself may or may not be in U)
    int k = 0;
    for (int e : inc[v]) if (inU[other(e, v)] && kept(e)) k++;
    return k;
}
long long totalKept() {
    long long k = 0;
    for (int e = 0; e < nE; e++) if (inU[E[e][0]] && inU[E[e][1]] && kept(e)) k++;
    return k;
}
double urand() { return (rng() >> 11) * (1.0 / 9007199254740992.0); }
int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage\n"); return 1; }
    FILE *f = fopen(argv[1], "r");
    if (fscanf(f, "%d %d %d", &nV, &nE, &q) != 3) return 1;
    Ad.assign(q, vector<int>(q)); Mu.assign(q, vector<int>(q)); neg_.assign(q, 0);
    for (int i = 0; i < q; i++) for (int j = 0; j < q; j++) if (fscanf(f, "%d", &Ad[i][j]) != 1) return 1;
    for (int i = 0; i < q; i++) for (int j = 0; j < q; j++) if (fscanf(f, "%d", &Mu[i][j]) != 1) return 1;
    for (int i = 0; i < q; i++) for (int j = 0; j < q; j++) if (Ad[i][j] == 0) neg_[i] = j;
    V.resize(nV); E.resize(nE);
    for (auto &v : V) for (int k = 0; k < 3; k++) if (fscanf(f, "%d", &v[k]) != 1) return 1;
    for (auto &e : E) for (int k = 0; k < 7; k++) if (fscanf(f, "%d", &e[k]) != 1) return 1;
    fclose(f);
    string mode = argv[2];
    rng.seed(atoll(argv[3]));
    double secs = atof(argv[4]);
    c14.resize(nE); c23.resize(nE);
    inc.assign(nV, {}); incS.assign(q, {});
    for (int e = 0; e < nE; e++) {
        c14[e] = sub(E[e][6], E[e][4]); c23[e] = sub(E[e][5], E[e][6]);
        inc[E[e][0]].push_back(e); inc[E[e][1]].push_back(e);
        incS[E[e][2]].push_back(e); incS[E[e][3]].push_back(e);
    }
    b0.assign(q, 0); B.assign(nV, 0); inU.assign(nV, 0);
    if (argc >= 6 && string(argv[5]) != "-") {
        vector<int> T(q * q * q);
        FILE *g = fopen(argv[5], "r");
        for (auto &t : T) if (fscanf(g, "%d", &t) != 1) return 1;
        fclose(g);
        for (int s = 0; s < q; s++) b0[s] = T[(s * q + 0) * q + 0];
        for (int v = 0; v < nV; v++) {
            int s = V[v][0], x = V[v][1], m = V[v][2];
            int bb = mul(sub(s, m), x), ee = neg_[mul(bb, x)];
            B[v] = T[(m * q + bb) * q + ee];
        }
    } else {
        for (auto &x : b0) x = rng() % q;
        for (auto &x : B) x = rng() % q;
    }
    bool freeL = mode == "free";
    auto t0 = chrono::steady_clock::now();
    auto el = [&]() { return chrono::duration<double>(chrono::steady_clock::now() - t0).count(); };
    long long KE = 0; int U = 0;
    int bestU = 0; vector<int> bestIn, bestB, bestb0;
    double lam0 = 0.3, lam1 = 4.0, T0 = 0.6, T1 = 0.02, frac = 0;
    long long it = 0;
    auto record = [&]() {
        if (KE == 0 && U > bestU) { bestU = U; bestIn = inU; bestB = B; bestb0 = b0; }
    };
    while (true) {
        if ((it & 1023) == 0) { frac = el() / (0.9 * secs); if (frac >= 1) break; }
        it++;
        double lam = lam0 * pow(lam1 / lam0, frac), T = T0 * pow(T1 / T0, frac);
        double r = urand();
        if (!freeL || r < 0.6) {
            int v = rng() % nV;
            int k = keptAt(v);
            double d = inU[v] ? (-1 + lam * k) : (1 - lam * k);
            if (d >= 0 || urand() < exp(d / T)) {
                if (inU[v]) { inU[v] = 0; U--; KE -= k; } else { inU[v] = 1; U++; KE += k; }
                record();
            }
        } else if (r < 0.98) {
            int v = rng() % nV;
            if (!inU[v]) continue;
            int old = B[v], k0 = keptAt(v);
            B[v] = rng() % q;
            int k1 = keptAt(v);
            double d = -lam * (k1 - k0);
            if (d >= 0 || urand() < exp(d / T)) { KE += k1 - k0; record(); } else B[v] = old;
        } else {
            int s = rng() % q, old = b0[s];
            long long k0 = 0, k1 = 0;
            for (int e : incS[s]) if (inU[E[e][0]] && inU[E[e][1]] && kept(e)) k0++;
            b0[s] = rng() % q;
            for (int e : incS[s]) if (inU[E[e][0]] && inU[E[e][1]] && kept(e)) k1++;
            double d = -lam * (k1 - k0);
            if (d >= 0 || urand() < exp(d / T)) { KE += k1 - k0; record(); } else b0[s] = old;
        }
    }
    // repair: remove vertices with most kept edges, then greedily add free vertices
    while (KE > 0) {
        int bv = -1, bk = 0;
        for (int v = 0; v < nV; v++) if (inU[v]) { int k = keptAt(v); if (k > bk) { bk = k; bv = v; } }
        inU[bv] = 0; U--; KE -= bk;
    }
    for (int pass = 0; pass < 3; pass++)
        for (int v = 0; v < nV; v++) if (!inU[v] && keptAt(v) == 0) { inU[v] = 1; U++; }
    record();
    inU = bestIn; B = bestB; b0 = bestb0;
    long long chk = totalKept();
    int cnt = 0; for (int v = 0; v < nV; v++) cnt += inU[v];
    printf("graph=%s mode=%s alpha=%s seed=%s q=%d |V|=%d |E|=%d best|U|=%d recheck_kept=%lld |U|/|V|=%.4f |U|/(q-1)^2=%.3f\n",
           argv[1], mode.c_str(), argc >= 6 ? argv[5] : "-", argv[3], q, nV, nE, cnt, chk, cnt / (double)nV, cnt / pow(q - 1, 2));
    if (argc >= 7) {
        FILE *o = fopen(argv[6], "w");
        for (int s = 0; s < q; s++) fprintf(o, "%d ", b0[s]);
        fprintf(o, "\n");
        for (int v = 0; v < nV; v++) fprintf(o, "%d %d %d %d %d\n", V[v][0], V[v][1], V[v][2], inU[v], B[v]);
        fclose(o);
    }
    return 0;
}
