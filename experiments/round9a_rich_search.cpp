// Round 9a: search for 2+2-free red/blue colourings of ONE 3D Wenger copy
//   points (x,y,w) in F_q^3, lines W(a,b,e) = {(x, a x + b, b x + e)}
// with MANY theta-rich points (min(d_R, d_B) >= theta).
// 2+2 bookkeeping as in round8_wenger_search.cpp: the geometry is triangle-free, so for an endpoint
// pair with (mix, rr, bb) 2-path counts the number of 2+2 quadrilaterals is C(mix,2) + rr*bb.
// Objective: sum_X g(X) - lambda * PEN,
//   g(X) = min(min(dR,dB), theta) + BONUS*[min(dR,dB) >= theta] + IW * dR*dB / q
// Simulated annealing with increasing lambda, greedy repair to PEN = 0, feasible hill climbing.
// Modes: free (each line), einv (colour depends only on (a,b)).
// Init: none | linestar | fibrestar | file:<path>
// Build: g++ -O2 -std=c++17 -o round9a_rich_search round9a_rich_search.cpp
// Usage: round9a_rich_search q seed seconds mode theta outfile [init]
#include <bits/stdc++.h>
using namespace std;
typedef long long ll;
int q, N, theta;
double BONUS = 2.0, IW = 0.0;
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
vector<int> LP, PL;
vector<uint8_t> MIX, RR, BB;
vector<int> col, dR, dB;
double SCORE = 0; ll PEN = 0;
inline double gOf(int r, int b) {
    int m = min(r, b);
    return (double)min(m, theta) + (m >= theta ? BONUS : 0.0) + IW * r * b / q;
}
inline ll penOf(int m, int r, int b) { return (ll)m * (m - 1) / 2 + (ll)r * b; }
inline int ptype(int c1, int c2) { if (!c1 || !c2) return 0; if (c1 != c2) return 1; return c1 == 1 ? 2 : 3; }
inline void addType(size_t k, int t, int s) { if (t == 1) MIX[k] += s; else if (t == 2) RR[k] += s; else if (t == 3) BB[k] += s; }
pair<double, ll> setColour(int l, int cn) {
    int co = col[l];
    if (co == cn) return {0, 0};
    double dS = 0; ll dP = 0;
    const int *lp = &LP[(size_t)l * q];
    for (int i = 0; i < q; i++) {
        int Y = lp[i];
        double before = gOf(dR[Y], dB[Y]);
        if (co == 1) dR[Y]--; else if (co == 2) dB[Y]--;
        if (cn == 1) dR[Y]++; else if (cn == 2) dB[Y]++;
        dS += gOf(dR[Y], dB[Y]) - before;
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
                    addType(k, to, -1); addType(k, tn, +1);
                    dP += penOf(MIX[k], RR[k], BB[k]) - pb;
                }
            }
        }
    }
    col[l] = cn; SCORE += dS; PEN += dP;
    return {dS, dP};
}
mt19937_64 rng;
double urand() { return (rng() >> 11) * (1.0 / 9007199254740992.0); }
int richCount(const vector<int> &c, ll *Iout) {
    vector<int> R(N, 0), B(N, 0);
    for (int l = 0; l < N; l++) for (int x = 0; x < q; x++) { int p = LP[(size_t)l * q + x]; if (c[l] == 1) R[p]++; else if (c[l] == 2) B[p]++; }
    int rich = 0; ll I = 0;
    for (int p = 0; p < N; p++) { if (min(R[p], B[p]) >= theta) rich++; I += (ll)R[p] * B[p]; }
    if (Iout) *Iout = I;
    return rich;
}
int main(int argc, char **argv) {
    if (argc < 7) { fprintf(stderr, "usage: q seed seconds mode theta outfile [init]\n"); return 1; }
    q = atoi(argv[1]); unsigned long long seed = atoll(argv[2]); double secs = atof(argv[3]);
    string mode = argv[4]; theta = atoi(argv[5]); string outf = argv[6];
    string init = argc >= 8 ? argv[7] : "none";
    if (getenv("BONUS")) BONUS = atof(getenv("BONUS"));
    if (getenv("IW")) IW = atof(getenv("IW"));
    bool einv = (mode == "einv");
    rng.seed(seed); N = q * q * q; buildField();
    LP.assign((size_t)N * q, 0); PL.assign((size_t)N * q, 0);
    for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) for (int e = 0; e < q; e++) {
        int l = (a * q + b) * q + e;
        for (int x = 0; x < q; x++) { int y = ADD[MUL[a][x]][b], w = ADD[MUL[b][x]][e]; LP[(size_t)l * q + x] = (x * q + y) * q + w; }
    }
    for (int x = 0; x < q; x++) for (int y = 0; y < q; y++) for (int w = 0; w < q; w++) {
        int p = (x * q + y) * q + w;
        for (int a = 0; a < q; a++) { int b = ADD[y][NEG[MUL[a][x]]]; int e = ADD[w][NEG[MUL[b][x]]]; PL[(size_t)p * q + a] = (a * q + b) * q + e; }
    }
    MIX.assign((size_t)N * N, 0); RR.assign((size_t)N * N, 0); BB.assign((size_t)N * N, 0);
    col.assign(N, 0); dR.assign(N, 0); dB.assign(N, 0);
    for (int p = 0; p < N; p++) SCORE += gOf(0, 0);
    if (init == "linestar") { // L0 = W(0,0,0) uncoloured; at each of its points the other lines alternate by slope parity
        for (int x = 0; x < q; x++) { int p = LP[x]; for (int a = 1; a < q; a++) setColour(PL[(size_t)p * q + a], (a % 2) ? 1 : 2); }
    } else if (init == "fibrestar") { // points (0,0,w)
        for (int w = 0; w < q; w++) { int p = w; for (int a = 0; a < q; a++) setColour(PL[(size_t)p * q + a], (a % 2) ? 1 : 2); }
    } else if (init.rfind("file:", 0) == 0) {
        FILE *f = fopen(init.substr(5).c_str(), "r");
        for (int l = 0; l < N; l++) { int c; if (fscanf(f, "%d", &c) != 1) c = 0; setColour(l, c); }
        fclose(f);
    }
    int units = einv ? q * q : N;
    auto applyUnit = [&](int u, int cn) -> pair<double, ll> {
        if (!einv) return setColour(u, cn);
        double a = 0; ll b = 0;
        for (int e = 0; e < q; e++) { auto r = setColour(u * q + e, cn); a += r.first; b += r.second; }
        return {a, b};
    };
    auto unitColour = [&](int u) { return einv ? col[u * q] : col[u]; };
    auto t0 = chrono::steady_clock::now();
    auto elapsed = [&]() { return chrono::duration<double>(chrono::steady_clock::now() - t0).count(); };
    double annealT = secs * 0.8;
    vector<int> best; int bestRich = -1;
    if (PEN == 0) { best = col; bestRich = richCount(col, nullptr); }
    ll it = 0;
    double lam0 = getenv("LAM0") ? atof(getenv("LAM0")) : 0.05, lam1 = getenv("LAM1") ? atof(getenv("LAM1")) : 3.0;
    double T0 = getenv("T0") ? atof(getenv("T0")) : 1.0, T1 = getenv("T1") ? atof(getenv("T1")) : 0.02;
    double frac = 0;
    while (true) {
        if ((it & 255) == 0) { frac = elapsed() / annealT; if (frac >= 1) break; }
        it++;
        double lam = lam0 * pow(lam1 / lam0, frac), T = T0 * pow(T1 / T0, frac);
        int u = rng() % units, co = unitColour(u), cn = (co + 1 + (rng() % 2)) % 3;
        auto d = applyUnit(u, cn);
        double df = d.first - lam * d.second;
        if (df >= 0 || urand() < exp(df / T)) {
            if (PEN == 0 && (it & 63) == 0) { int r = richCount(col, nullptr); if (r > bestRich) { bestRich = r; best = col; } }
        } else applyUnit(u, co);
    }
    while (PEN > 0) {
        vector<pair<double, int>> sc;
        for (int u = 0; u < units; u++) {
            int co = unitColour(u); if (!co) continue;
            auto d = applyUnit(u, 0); applyUnit(u, co);
            if (d.second >= 0) continue;
            sc.push_back({(double)(-d.second) / (1.0 + max(0.0, -d.first)), u});
        }
        if (sc.empty()) break;
        sort(sc.rbegin(), sc.rend());
        size_t take = max<size_t>(1, sc.size() / 20);
        for (size_t i = 0; i < take && PEN > 0; i++) { int u = sc[i].second, co = unitColour(u); auto d = applyUnit(u, 0); if (d.second >= 0) applyUnit(u, co); }
    }
    bool improved = true;
    while (improved && elapsed() < secs) {
        improved = false;
        vector<int> order(units); iota(order.begin(), order.end(), 0); shuffle(order.begin(), order.end(), rng);
        for (int u : order) {
            int co = unitColour(u);
            for (int cn = 0; cn < 3; cn++) {
                if (cn == co) continue;
                auto d = applyUnit(u, cn);
                if (PEN == 0 && d.first > 1e-9) { improved = true; co = cn; } else applyUnit(u, co);
            }
        }
    }
    if (PEN == 0) { int r = richCount(col, nullptr); if (r > bestRich) { bestRich = r; best = col; } }
    if (bestRich < 0) { printf("q=%d seed=%llu: no feasible\n", q, seed); return 0; }
    ll I; int rich = richCount(best, &I);
    FILE *f = fopen(outf.c_str(), "w"); for (int l = 0; l < N; l++) fprintf(f, "%d\n", best[l]); fclose(f);
    int nr = 0, nb = 0; for (int l = 0; l < N; l++) { nr += best[l] == 1; nb += best[l] == 2; }
    printf("q=%d seed=%llu mode=%s theta=%d init=%s iters=%lld rich=%d rich/q=%.3f I_RB=%lld |R|=%d |B|=%d\n",
           q, seed, mode.c_str(), theta, init.c_str(), it, rich, (double)rich / q, I, nr, nb);
    return 0;
}
