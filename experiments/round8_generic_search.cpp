// Round 8: generic search for 2+2-free red/blue colourings of a TRIANGLE-FREE partial linear space
// given as an explicit incidence list, maximising I_RB = sum_X d_R(X) d_B(X).
// Input file format: "np nl k" then nl lines of k point indices (each line has exactly k points).
// Triangle-freeness must be verified separately (round8_wenger3d_geometry.py / round8_contact_cross.py);
// under it, two distinct 2-paths with the same endpoints form a genuine quadrilateral, so the number
// of 2+2 quadrilaterals is sum over endpoint pairs of C(mix,2) + rr*bb.
// Simulated annealing on I_RB - lambda*penalty, greedy repair, feasible hill climbing, recount.
// Build: g++ -O2 -std=c++17 -o round8_generic_search round8_generic_search.cpp
// Usage: round8_generic_search incidence_file seed seconds outfile [initfile]
//   env LAM0, LAM1, T0, T1 control the schedules (defaults 1, 3k, 0.4k, 0.05).
#include <bits/stdc++.h>
using namespace std;
typedef long long ll;
int NP, NL, K;
vector<int> LP;                 // LP[l*K+i]
vector<vector<int>> PLv;        // lines through each point
vector<uint8_t> MIX, RR, BB;
vector<int> col, dR, dB;
ll I_RB = 0, PEN = 0;
inline ll penOf(int m, int r, int b) { return (ll)m * (m - 1) / 2 + (ll)r * b; }
inline int ptype(int c1, int c2) { if (!c1 || !c2) return 0; if (c1 != c2) return 1; return c1 == 1 ? 2 : 3; }
inline void addType(size_t k, int t, int s) { if (t == 1) MIX[k] += s; else if (t == 2) RR[k] += s; else if (t == 3) BB[k] += s; }
pair<ll, ll> setColour(int l, int cn) {
    int co = col[l];
    if (co == cn) return {0, 0};
    ll dI = 0, dP = 0;
    const int *lp = &LP[(size_t)l * K];
    for (int i = 0; i < K; i++) {
        int Y = lp[i];
        ll before = (ll)dR[Y] * dB[Y];
        if (co == 1) dR[Y]--; else if (co == 2) dB[Y]--;
        if (cn == 1) dR[Y]++; else if (cn == 2) dB[Y]++;
        dI += (ll)dR[Y] * dB[Y] - before;
        for (int m : PLv[Y]) {
            if (m == l) continue;
            int cm = col[m];
            if (!cm) continue;
            int to = ptype(co, cm), tn = ptype(cn, cm);
            if (to == tn) continue;
            const int *mp = &LP[(size_t)m * K];
            for (int ii = 0; ii < K; ii++) {
                int X = lp[ii];
                if (X == Y) continue;
                for (int jj = 0; jj < K; jj++) {
                    int Z = mp[jj];
                    if (Z == Y) continue;
                    size_t k = X < Z ? (size_t)X * NP + Z : (size_t)Z * NP + X;
                    ll pb = penOf(MIX[k], RR[k], BB[k]);
                    addType(k, to, -1);
                    addType(k, tn, +1);
                    dP += penOf(MIX[k], RR[k], BB[k]) - pb;
                }
            }
        }
    }
    col[l] = cn; I_RB += dI; PEN += dP;
    return {dI, dP};
}
mt19937_64 rng;
double urand() { return (rng() >> 11) * (1.0 / 9007199254740992.0); }
int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: incfile seed seconds outfile [initfile]\n"); return 1; }
    FILE *f = fopen(argv[1], "r");
    if (fscanf(f, "%d %d %d", &NP, &NL, &K) != 3) return 1;
    LP.resize((size_t)NL * K);
    for (size_t i = 0; i < LP.size(); i++) if (fscanf(f, "%d", &LP[i]) != 1) return 1;
    fclose(f);
    rng.seed(atoll(argv[2]));
    double secs = atof(argv[3]);
    PLv.assign(NP, {});
    for (int l = 0; l < NL; l++) for (int i = 0; i < K; i++) PLv[LP[(size_t)l * K + i]].push_back(l);
    MIX.assign((size_t)NP * NP, 0); RR.assign((size_t)NP * NP, 0); BB.assign((size_t)NP * NP, 0);
    col.assign(NL, 0); dR.assign(NP, 0); dB.assign(NP, 0);
    if (argc >= 6) {
        FILE *g = fopen(argv[5], "r");
        for (int l = 0; l < NL; l++) { int c; if (fscanf(g, "%d", &c) != 1) c = 0; setColour(l, c); }
        fclose(g);
    }
    double lam0 = getenv("LAM0") ? atof(getenv("LAM0")) : 1.0, lam1 = getenv("LAM1") ? atof(getenv("LAM1")) : 3.0 * K;
    double T0 = getenv("T0") ? atof(getenv("T0")) : 0.4 * K, T1 = getenv("T1") ? atof(getenv("T1")) : 0.05;
    auto t0 = chrono::steady_clock::now();
    auto elapsed = [&]() { return chrono::duration<double>(chrono::steady_clock::now() - t0).count(); };
    double annealT = secs * 0.85, frac = 0;
    vector<int> best; ll bestI = -1; ll it = 0;
    if (PEN == 0) { bestI = I_RB; best = col; }
    while (true) {
        if ((it & 255) == 0) { frac = elapsed() / annealT; if (frac >= 1) break; }
        it++;
        double lam = lam0 * pow(lam1 / lam0, frac), T = T0 * pow(T1 / T0, frac);
        int u = rng() % NL, co = col[u], cn = (co + 1 + (rng() % 2)) % 3;
        auto d = setColour(u, cn);
        double df = d.first - lam * d.second;
        if (df >= 0 || urand() < exp(df / T)) { if (PEN == 0 && I_RB > bestI) { bestI = I_RB; best = col; } }
        else setColour(u, co);
    }
    while (PEN > 0) {
        vector<pair<double, int>> sc;
        for (int u = 0; u < NL; u++) {
            int co = col[u]; if (!co) continue;
            auto d = setColour(u, 0); setColour(u, co);
            if (d.second >= 0) continue;
            sc.push_back({(double)(-d.second) / (1.0 + (double)(-d.first)), u});
        }
        if (sc.empty()) break;
        sort(sc.rbegin(), sc.rend());
        size_t take = max<size_t>(1, sc.size() / 20);
        for (size_t i = 0; i < take && PEN > 0; i++) { int u = sc[i].second, co = col[u]; auto d = setColour(u, 0); if (d.second >= 0) setColour(u, co); }
    }
    bool improved = true;
    while (improved && elapsed() < secs * 1.5) {
        improved = false;
        vector<int> order(NL); iota(order.begin(), order.end(), 0); shuffle(order.begin(), order.end(), rng);
        for (int u : order) {
            int co = col[u];
            for (int cn = 0; cn < 3; cn++) {
                if (cn == co) continue;
                auto d = setColour(u, cn);
                if (PEN == 0 && d.first > 0) { improved = true; co = cn; } else setColour(u, co);
            }
        }
    }
    if (PEN == 0 && I_RB > bestI) { bestI = I_RB; best = col; }
    if (bestI < 0) { printf("no feasible colouring\n"); return 0; }
    vector<int> R(NP, 0), B(NP, 0);
    for (int l = 0; l < NL; l++) for (int i = 0; i < K; i++) { int p = LP[(size_t)l * K + i]; if (best[l] == 1) R[p]++; else if (best[l] == 2) B[p]++; }
    ll I = 0; int nr = 0, nb = 0, maxd = 0;
    for (int p = 0; p < NP; p++) { I += (ll)R[p] * B[p]; maxd = max(maxd, R[p] + B[p]); }
    for (int l = 0; l < NL; l++) { nr += best[l] == 1; nb += best[l] == 2; }
    FILE *o = fopen(argv[4], "w");
    for (int l = 0; l < NL; l++) fprintf(o, "%d\n", best[l]);
    fclose(o);
    printf("inc=%s seed=%s iters=%lld I_RB=%lld |R|=%d |B|=%d maxdeg=%d\n", argv[1], argv[2], it, I, nr, nb, maxd);
    return 0;
}
