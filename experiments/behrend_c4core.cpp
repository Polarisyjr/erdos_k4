// behrend_c4core.cpp -- exact quadrilateral (C4 of lines) tools for non-vertical lines in F_p^4.
// A line is given by slope sigma in F_p^3 and intercept beta in F_p^3: { (x, beta + x*sigma) : x in F_p }.
// Input (stdin):  p mode n   then n rows "s1 s2 s3 b1 b2 b3".
// mode = count  : print number of quadrilaterals (4 distinct lines, cyclically meeting in 4 distinct points)
//                 and the number of lines lying on at least one quadrilateral.
// mode = greedy : scan lines in the given order, keep a line iff it creates no quadrilateral with kept lines.
//                 prints kept count, then the kept indices on one line.
// Build: g++ -O2 -std=c++17 -o behrend_c4core behrend_c4core.cpp
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <string>
using namespace std;

static int p, n;
static vector<int> S;          // 6 ints per line
static vector<vector<int>> inc;  // point -> lines (only active lines)

static inline int pointIndex(int line, int x) {
    const int* s = &S[6 * line];
    int y1 = (s[3] + x * s[0]) % p, y2 = (s[4] + x * s[1]) % p, y3 = (s[5] + x * s[2]) % p;
    return x + p * (y1 + p * (y2 + p * y3));
}

int main() {
    char modebuf[32];
    if (scanf("%d %31s %d", &p, modebuf, &n) != 3) return 1;
    string mode(modebuf);
    S.resize(6 * (size_t)n);
    for (int i = 0; i < n; i++)
        for (int k = 0; k < 6; k++) {
            int v; if (scanf("%d", &v) != 1) return 1;
            S[6 * i + k] = ((v % p) + p) % p;
        }
    long long NP = 1LL * p * p * p * p;
    inc.assign(NP, {});
    vector<int> pts((size_t)n * p);
    for (int i = 0; i < n; i++)
        for (int x = 0; x < p; x++) pts[(size_t)i * p + x] = pointIndex(i, x);

    if (mode == "count") {
        for (int i = 0; i < n; i++)
            for (int x = 0; x < p; x++) inc[pts[(size_t)i * p + x]].push_back(i);
        long long total = 0;
        vector<char> onC4(n, 0);
        struct E { int l3, X, Y, l2; };
        vector<E> ent;
        for (int l1 = 0; l1 < n; l1++) {
            ent.clear();
            for (int x = 0; x < p; x++) {
                int X = pts[(size_t)l1 * p + x];
                for (int l2 : inc[X]) if (l2 != l1) {
                    for (int y = 0; y < p; y++) {
                        int Y = pts[(size_t)l2 * p + y];
                        if (Y == X) continue;
                        for (int l3 : inc[Y]) if (l3 != l2 && l3 > l1) ent.push_back({l3, X, Y, l2});
                    }
                }
            }
            sort(ent.begin(), ent.end(), [](const E& a, const E& b) {
                if (a.l3 != b.l3) return a.l3 < b.l3;
                if (a.X != b.X) return a.X < b.X;
                return a.Y < b.Y; });
            size_t i = 0;
            while (i < ent.size()) {
                size_t j = i;
                while (j < ent.size() && ent[j].l3 == ent[i].l3) j++;
                long long k = j - i;
                long long pairs = k * (k - 1) / 2;
                // subtract pairs sharing X
                for (size_t a = i; a < j;) { size_t b = a; while (b < j && ent[b].X == ent[a].X) b++; long long c = b - a; pairs -= c * (c - 1) / 2; a = b; }
                vector<int> ys; ys.reserve(k);
                for (size_t a = i; a < j; a++) ys.push_back(ent[a].Y);
                sort(ys.begin(), ys.end());
                for (size_t a = 0; a < ys.size();) { size_t b = a; while (b < ys.size() && ys[b] == ys[a]) b++; long long c = b - a; pairs -= c * (c - 1) / 2; a = b; }
                if (pairs > 0) {
                    total += pairs;
                    onC4[l1] = 1; onC4[ent[i].l3] = 1;
                    // mark middle lines of at least one valid pair
                    for (size_t a = i; a < j; a++)
                        for (size_t b = a + 1; b < j; b++)
                            if (ent[a].X != ent[b].X && ent[a].Y != ent[b].Y) { onC4[ent[a].l2] = 1; onC4[ent[b].l2] = 1; }
                }
                i = j;
            }
        }
        long long cnt = 0; for (int i = 0; i < n; i++) cnt += onC4[i];
        // each 4-cycle counted once per diagonal
        printf("quadrilaterals %lld lines_on_quadrilateral %lld\n", total / 2, cnt);
        return 0;
    }
    if (mode == "greedy") {
        vector<int> stamp(n, -1), head(n, -1);
        vector<int> ex, ey, nx;
        vector<int> kept;
        for (int c = 0; c < n; c++) {
            ex.clear(); ey.clear(); nx.clear();
            bool bad = false;
            for (int x = 0; x < p && !bad; x++) {
                int X = pts[(size_t)c * p + x];
                for (int l2 : inc[X]) {
                    for (int y = 0; y < p && !bad; y++) {
                        int Y = pts[(size_t)l2 * p + y];
                        if (Y == X) continue;
                        for (int l3 : inc[Y]) {
                            if (l3 == l2) continue;
                            if (stamp[l3] != c) { stamp[l3] = c; head[l3] = -1; }
                            bool dup = false;
                            for (int e = head[l3]; e != -1; e = nx[e]) {
                                if (ex[e] != X && ey[e] != Y) { bad = true; break; }
                                if (ex[e] == X && ey[e] == Y) dup = true;
                            }
                            if (bad) break;
                            if (!dup) { ex.push_back(X); ey.push_back(Y); nx.push_back(head[l3]); head[l3] = (int)ex.size() - 1; }
                        }
                    }
                    if (bad) break;
                }
            }
            if (!bad) {
                kept.push_back(c);
                for (int x = 0; x < p; x++) inc[pts[(size_t)c * p + x]].push_back(c);
            }
        }
        printf("%zu\n", kept.size());
        for (size_t i = 0; i < kept.size(); i++) printf("%d ", kept[i]);
        printf("\n");
        return 0;
    }
    fprintf(stderr, "unknown mode\n");
    return 1;
}
