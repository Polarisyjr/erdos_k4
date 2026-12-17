// Round 8: search for 2+2-free red/blue colourings of the 3D Wenger (Heisenberg) line geometry
//   points (x,y,w) in F_q^3, lines W(a,b,e) = {(x, a x + b, b x + e)},
// maximising I_RB = sum_X d_R(X) d_B(X).  (Point degree <= q, so the degree truncation of
// round 7 section 9.1 is automatic for any K0 >= 1.)
// The geometry is triangle-free (verified in round8_wenger3d_geometry.py, and it is a subgeometry of
// the generalized quadrangle W(q)), so the 2+2 quadrilaterals are exactly the pairs of distinct
// 2-paths with the same endpoints whose four lines carry exactly two reds.  For an endpoint pair with
// counts (mix, rr, bb) of mixed / red-red / blue-blue 2-paths the number of 2+2 quadrilaterals is
// C(mix,2) + rr*bb  (each quadrilateral is seen from both diagonals).
// Simulated annealing on I_RB - lambda*penalty, then greedy repair to penalty 0, then feasible
// hill climbing; the final colouring is recounted from scratch and written to a file.
// Modes: free (each line independently), einv (colour depends only on (a,b): invariant under
// w-translations).
// Build: g++ -O2 -std=c++17 -o round8_wenger_search round8_wenger_search.cpp
// Usage: round8_wenger_search q seed seconds mode outfile
#include <bits/stdc++.h>
using namespace std;
typedef long long ll;
int q, N;
int ADD[16][16], MUL[16][16], NEG[16];
void buildField() {
    if (q == 9) {
        for (int a = 0; a < 9; a++) for (int b = 0; b < 9; b++) {
            int u1 = a % 3, v1 = a / 3, u2 = b % 3, v2 = b / 3;
            ADD[a][b] = (u1 + u2) % 3 + 3 * ((v1 + v2) % 3);
            MUL[a][b] = (((u1 * u2 - v1 * v2) % 3 + 3) % 3) + 3 * ((u1 * v2 + v1 * u2) % 3);
        }
    } else {
        for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) { ADD[a][b] = (a + b) % q; MUL[a][b] = (a * b) % q; }
    }
    for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) if (ADD[a][b] == 0) NEG[a] = b;
}
vector<int> LP, PL; // LP[l*q+x], PL[p*q+a]
vector<uint8_t> MIX, RR, BB;
vector<int> col, dR, dB;
ll I_RB = 0, PEN = 0;
inline ll penOf(int m, int r, int b) { return (ll)m * (m - 1) / 2 + (ll)r * b; }
inline int ptype(int c1, int c2) { // 0 none,1 mix,2 rr,3 bb
    if (!c1 || !c2) return 0;
    if (c1 != c2) return 1;
    return c1 == 1 ? 2 : 3;
}
inline void addType(size_t k, int t, int s) {
    if (t == 1) MIX[k] += s; else if (t == 2) RR[k] += s; else if (t == 3) BB[k] += s;
}
// change colour of line l to cn; returns (dI, dPen); applies the change.
pair<ll, ll> setColour(int l, int cn) {
    int co = col[l];
    if (co == cn) return {0, 0};
    ll dI = 0, dP = 0;
    const int *lp = &LP[(size_t)l * q];
    for (int i = 0; i < q; i++) {
        int Y = lp[i];
        // I change at Y
        ll before = (ll)dR[Y] * dB[Y];
        if (co == 1) dR[Y]--; else if (co == 2) dB[Y]--;
        if (cn == 1) dR[Y]++; else if (cn == 2) dB[Y]++;
        dI += (ll)dR[Y] * dB[Y] - before;
        const int *pl = &PL[(size_t)Y * q];
        for (int j = 0; j < q; j++) {
            int m = pl[j];
            if (m == l) continue;
            int cm = col[m];
            if (!cm) continue;
            int to = ptype(co, cm), tn = ptype(cn, cm);
            if (to == tn) continue;
            const int *mp = &LP[(size_t)m * q];
            for (int ii = 0; ii < q; ii++) {
                int X = lp[ii];
                if (X == Y) continue;
                for (int jj = 0; jj < q; jj++) {
                    int Z = mp[jj];
                    if (Z == Y) continue;
                    size_t k = X < Z ? (size_t)X * N + Z : (size_t)Z * N + X;
                    ll pb = penOf(MIX[k], RR[k], BB[k]);
                    addType(k, to, -1);
                    addType(k, tn, +1);
                    dP += penOf(MIX[k], RR[k], BB[k]) - pb;
                }
            }
        }
    }
    col[l] = cn;
    I_RB += dI;
    PEN += dP;
    return {dI, dP};
}
mt19937_64 rng;
double urand() { return (rng() >> 11) * (1.0 / 9007199254740992.0); }

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: q seed seconds mode(free|einv) outfile [initfile]\n"); return 1; }
    q = atoi(argv[1]);
    unsigned long long seed = atoll(argv[2]);
    double secs = atof(argv[3]);
    string mode = argv[4];
    string outf = argv[5];
    bool einv = (mode == "einv");
    rng.seed(seed);
    N = q * q * q;
    buildField();
    LP.assign((size_t)N * q, 0); PL.assign((size_t)N * q, 0);
    for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) for (int e = 0; e < q; e++) {
        int l = (a * q + b) * q + e;
        for (int x = 0; x < q; x++) {
            int y = ADD[MUL[a][x]][b], w = ADD[MUL[b][x]][e];
            LP[(size_t)l * q + x] = (x * q + y) * q + w;
        }
    }
    for (int x = 0; x < q; x++) for (int y = 0; y < q; y++) for (int w = 0; w < q; w++) {
        int p = (x * q + y) * q + w;
        for (int a = 0; a < q; a++) {
            int b = ADD[y][NEG[MUL[a][x]]];
            int e = ADD[w][NEG[MUL[b][x]]];
            PL[(size_t)p * q + a] = (a * q + b) * q + e;
        }
    }
    MIX.assign((size_t)N * N, 0); RR.assign((size_t)N * N, 0); BB.assign((size_t)N * N, 0);
    col.assign(N, 0); dR.assign(N, 0); dB.assign(N, 0);
    if (argc >= 7) {
        FILE *f = fopen(argv[6], "r");
        for (int l = 0; l < N; l++) { int c; if (fscanf(f, "%d", &c) != 1) c = 0; setColour(l, c); }
        fclose(f);
    }
    int units = einv ? q * q : N; // move units
    auto applyUnit = [&](int u, int cn) -> pair<ll, ll> {
        if (!einv) return setColour(u, cn);
        ll a = 0, b = 0;
        for (int e = 0; e < q; e++) { auto r = setColour(u * q + e, cn); a += r.first; b += r.second; }
        return {a, b};
    };
    auto unitColour = [&](int u) { return einv ? col[u * q] : col[u]; };
    auto t0 = chrono::steady_clock::now();
    auto elapsed = [&]() { return chrono::duration<double>(chrono::steady_clock::now() - t0).count(); };
    double annealT = secs * 0.85;
    vector<int> best; ll bestI = -1;
    ll it = 0;
    double lam0 = getenv("LAM0") ? atof(getenv("LAM0")) : 0.3, lam1 = getenv("LAM1") ? atof(getenv("LAM1")) : 3.0 * q;
    double T0 = getenv("T0") ? atof(getenv("T0")) : 0.5 * q, T1 = getenv("T1") ? atof(getenv("T1")) : 0.05;
    double frac = 0;
    while (true) {
        if ((it & 255) == 0) { frac = elapsed() / annealT; if (frac >= 1) break; }
        it++;
        double lam = lam0 * pow(lam1 / lam0, frac);
        double T = T0 * pow(T1 / T0, frac);
        int u = rng() % units;
        int co = unitColour(u);
        int cn = (co + 1 + (rng() % 2)) % 3;
        auto d = applyUnit(u, cn);
        double df = d.first - lam * d.second;
        if (df >= 0 || urand() < exp(df / T)) {
            if (PEN == 0 && I_RB > bestI) { bestI = I_RB; best = col; }
        } else {
            applyUnit(u, co);
        }
    }
    // repair: score every coloured unit by penalty reduction per I loss, remove the best ones
    // (re-validated one at a time), repeat until the penalty is zero
    while (PEN > 0) {
        vector<pair<double,int>> sc;
        for (int u = 0; u < units; u++) {
            int co = unitColour(u);
            if (!co) continue;
            auto d = applyUnit(u, 0);
            applyUnit(u, co);
            if (d.second >= 0) continue;
            sc.push_back({(double)(-d.second) / (1.0 + (double)(-d.first)), u});
        }
        if (sc.empty()) break;
        sort(sc.rbegin(), sc.rend());
        size_t take = max<size_t>(1, sc.size() / 20);
        for (size_t i = 0; i < take && PEN > 0; i++) {
            int u = sc[i].second, co = unitColour(u);
            auto d = applyUnit(u, 0);
            if (d.second >= 0) applyUnit(u, co);
        }
    }
    // feasible hill climbing
    bool improved = true;
    while (improved && elapsed() < secs) {
        improved = false;
        vector<int> order(units); iota(order.begin(), order.end(), 0); shuffle(order.begin(), order.end(), rng);
        for (int u : order) {
            int co = unitColour(u);
            for (int cn = 0; cn < 3; cn++) {
                if (cn == co) continue;
                auto d = applyUnit(u, cn);
                if (PEN == 0 && d.first > 0) { improved = true; co = cn; }
                else applyUnit(u, co);
            }
        }
    }
    if (PEN == 0 && I_RB > bestI) { bestI = I_RB; best = col; }
    // recount best from scratch
    if (bestI < 0) { printf("q=%d seed=%llu mode=%s: no feasible colouring found\n", q, seed, mode.c_str()); return 0; }
    vector<int> R(N, 0), B(N, 0);
    for (int l = 0; l < N; l++) for (int x = 0; x < q; x++) {
        int p = LP[(size_t)l * q + x];
        if (best[l] == 1) R[p]++; else if (best[l] == 2) B[p]++;
    }
    ll I = 0; int nr = 0, nb = 0, maxd = 0, rich = 0;
    for (int p = 0; p < N; p++) { I += (ll)R[p] * B[p]; maxd = max(maxd, R[p] + B[p]); if (min(R[p], B[p]) * 4 >= q) rich++; }
    for (int l = 0; l < N; l++) { nr += best[l] == 1; nb += best[l] == 2; }
    FILE *f = fopen(outf.c_str(), "w");
    for (int l = 0; l < N; l++) fprintf(f, "%d\n", best[l]);
    fclose(f);
    printf("q=%d seed=%llu mode=%s iters=%lld I_RB=%lld |R|=%d |B|=%d maxdeg=%d rich(min>=q/4)=%d I/q^3=%.3f I/q^4=%.4f\n",
           q, seed, mode.c_str(), it, I, nr, nb, maxd, rich, I / pow(q, 3), I / pow(q, 4));
    return 0;
}
