// Probe 3D slice bottleneck from Route B v2 Sec 6:
// Can a C4-of-lines-free family F in F_p^3 with:
//   (1) No heavy star: deg(X) <= d_cap (e.g. 2*sqrt(p) or p)
//   (2) No heavy direction line: sum_{a in ell} m_a <= dir_line_cap (Route B v2 Result 1)
// achieve M_H ~ c * p^2 AND I_H ~ c' * p^3 AND skew_unique_pairs ~ c'' * p^4?
// Compile: g++ -O3 -std=c++17 probe_3d_dispersed.cpp -o probe_3d_dispersed

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

using namespace std;

struct Space3D {
    int p, n_pts, n_dirs, n_lines;
    vector<vector<int>> line_pts;
    vector<int> line_dir;
    vector<vector<int>> dir_vecs;
    vector<vector<int>> dir_lines_pg2; // all p^2+p+1 lines in PG(2,p), as list of dir ids
    vector<vector<int>> dir_to_pg2_lines; // [did] -> p+1 pg2 line ids

    void build(int p_) {
        p = p_;
        n_pts = p * p * p;
        for (int piv = 0; piv < 3; ++piv) {
            int tc = 1;
            for (int i = piv + 1; i < 3; ++i) tc *= p;
            for (int t = 0; t < tc; ++t) {
                vector<int> d(3, 0);
                d[piv] = 1;
                int tmp = t;
                for (int i = 2; i > piv; --i) {
                    d[i] = tmp % p;
                    tmp /= p;
                }
                dir_vecs.push_back(d);
            }
        }
        n_dirs = (int)dir_vecs.size(); // p^2 + p + 1

        // Dual lines in PG(2, p): normals are also dir_vecs!
        dir_lines_pg2.resize(n_dirs);
        dir_to_pg2_lines.resize(n_dirs);
        for (int lid = 0; lid < n_dirs; ++lid) {
            const auto& nvec = dir_vecs[lid];
            for (int did = 0; did < n_dirs; ++did) {
                const auto& d = dir_vecs[did];
                int dot = (nvec[0] * d[0] + nvec[1] * d[1] + nvec[2] * d[2]) % p;
                if (dot == 0) {
                    dir_lines_pg2[lid].push_back(did);
                    dir_to_pg2_lines[did].push_back(lid);
                }
            }
        }

        // Affine lines in F_p^3
        for (int did = 0; did < n_dirs; ++did) {
            const auto& d = dir_vecs[did];
            int piv = 0;
            while (d[piv] == 0) ++piv;
            for (int b1 = 0; b1 < p; ++b1) {
                for (int b2 = 0; b2 < p; ++b2) {
                    vector<int> base(3, 0);
                    int idx = 0;
                    for (int i = 0; i < 3; ++i) {
                        if (i == piv) continue;
                        base[i] = (idx == 0 ? b1 : b2);
                        ++idx;
                    }
                    vector<int> pts(p);
                    for (int t = 0; t < p; ++t) {
                        int x0 = (base[0] + t * d[0]) % p;
                        int x1 = (base[1] + t * d[1]) % p;
                        int x2 = (base[2] + t * d[2]) % p;
                        pts[t] = (x0 * p + x1) * p + x2;
                    }
                    line_pts.push_back(pts);
                    line_dir.push_back(did);
                }
            }
        }
        n_lines = (int)line_pts.size();
    }
};

struct Hit {
    int v, u, l1;
};

struct Solver {
    const Space3D& sp;
    int pt_cap, dir_cap, pg2_line_cap;
    vector<uint8_t> in_set;
    vector<int> chosen;
    vector<vector<int>> pt_adj;
    vector<int> dir_cnt;
    vector<int> pg2_line_cnt;

    vector<int> stamp_arr;
    vector<vector<Hit>> hits;
    int stamp = 1;

    Solver(const Space3D& s, int pcap, int dcap, int lcap)
        : sp(s), pt_cap(pcap), dir_cap(dcap), pg2_line_cap(lcap),
          in_set(s.n_lines, 0), pt_adj(s.n_pts), dir_cnt(s.n_dirs, 0),
          pg2_line_cnt(s.n_dirs, 0), stamp_arr(s.n_lines, 0), hits(s.n_lines) {}

    bool can_add(int cand) {
        if (in_set[cand]) return false;
        int did = sp.line_dir[cand];
        if (dir_cnt[did] >= dir_cap) return false;
        for (int pl : sp.dir_to_pg2_lines[did]) {
            if (pg2_line_cnt[pl] >= pg2_line_cap) return false;
        }
        for (int u : sp.line_pts[cand]) {
            if ((int)pt_adj[u].size() >= pt_cap) return false;
        }

        // Check C4 of lines
        ++stamp;
        vector<int> touched;
        for (int u : sp.line_pts[cand]) {
            for (int l1 : pt_adj[u]) {
                for (int v : sp.line_pts[l1]) {
                    if (v == u) continue;
                    for (int l2 : pt_adj[v]) {
                        if (l2 == l1) continue;
                        if (stamp_arr[l2] != stamp) {
                            stamp_arr[l2] = stamp;
                            hits[l2].clear();
                            touched.push_back(l2);
                        }
                        for (const auto& h : hits[l2]) {
                            if (h.v != v && h.u != u && h.l1 != l1) return false;
                        }
                        hits[l2].push_back({v, u, l1});
                    }
                }
            }
        }
        return true;
    }

    void add_line(int cand) {
        in_set[cand] = 1;
        chosen.push_back(cand);
        int did = sp.line_dir[cand];
        dir_cnt[did]++;
        for (int pl : sp.dir_to_pg2_lines[did]) pg2_line_cnt[pl]++;
        for (int u : sp.line_pts[cand]) pt_adj[u].push_back(cand);
    }

    void remove_idx(int idx) {
        int cand = chosen[idx];
        in_set[cand] = 0;
        chosen[idx] = chosen.back();
        chosen.pop_back();
        int did = sp.line_dir[cand];
        dir_cnt[did]--;
        for (int pl : sp.dir_to_pg2_lines[did]) pg2_line_cnt[pl]--;
        for (int u : sp.line_pts[cand]) {
            auto& vec = pt_adj[u];
            vec.erase(find(vec.begin(), vec.end(), cand));
        }
    }

    void run_ils(int iters, int seed) {
        mt19937 rng(seed);
        vector<int> order(sp.n_lines);
        iota(order.begin(), order.end(), 0);
        shuffle(order.begin(), order.end(), rng);
        for (int l : order) {
            if (can_add(l)) add_line(l);
        }

        // ILS to maximize intersecting pairs I_H (and lines M_H)
        auto calc_I = [&]() {
            long long I = 0;
            for (int u = 0; u < sp.n_pts; ++u) {
                long long d = pt_adj[u].size();
                I += d * (d - 1) / 2;
            }
            return I;
        };

        vector<int> best_chosen = chosen;
        long long best_I = calc_I();

        for (int it = 0; it < iters; ++it) {
            if (chosen.size() < 4) break;
            int k = 1 + (rng() % 3);
            vector<int> removed;
            for (int j = 0; j < k && !chosen.empty(); ++j) {
                int ridx = rng() % chosen.size();
                removed.push_back(chosen[ridx]);
                remove_idx(ridx);
            }
            // Try random additions (preferring lines that intersect existing lines!)
            for (int tries = 0; tries < 40; ++tries) {
                int cand;
                if (tries < 25 && !chosen.empty()) {
                    int base_l = chosen[rng() % chosen.size()];
                    int pt = sp.line_pts[base_l][rng() % sp.p];
                    // pick random direction and construct line? simpler: sample random line
                    cand = rng() % sp.n_lines;
                } else {
                    cand = rng() % sp.n_lines;
                }
                if (can_add(cand)) add_line(cand);
            }
            long long cur_I = calc_I();
            if (cur_I > best_I || (cur_I == best_I && chosen.size() >= best_chosen.size())) {
                best_I = cur_I;
                best_chosen = chosen;
            } else if (rng() % 10 != 0) {
                // revert
                while (!chosen.empty()) remove_idx((int)chosen.size() - 1);
                for (int l : best_chosen) add_line(l);
            }
        }
        while (!chosen.empty()) remove_idx((int)chosen.size() - 1);
        for (int l : best_chosen) add_line(l);
    }

    void report(const string& tag) {
        int p = sp.p;
        long long M = chosen.size();
        long long I = 0;
        int max_pt_deg = 0;
        for (int u = 0; u < sp.n_pts; ++u) {
            int d = (int)pt_adj[u].size();
            max_pt_deg = max(max_pt_deg, d);
            I += 1LL * d * (d - 1) / 2;
        }
        int max_pl = *max_element(pg2_line_cnt.begin(), pg2_line_cnt.end());

        // Compute skew pairs connected by a unique transversal in chosen!
        // Build adjacency list on chosen indices 0..M-1
        vector<int> id_in_chosen(sp.n_lines, -1);
        for (int i = 0; i < M; ++i) id_in_chosen[chosen[i]] = i;
        vector<vector<pair<int, int>>> adj(M);
        for (int u = 0; u < sp.n_pts; ++u) {
            const auto& v = pt_adj[u];
            for (size_t i = 0; i < v.size(); ++i) {
                for (size_t j = i + 1; j < v.size(); ++j) {
                    int a = id_in_chosen[v[i]], b = id_in_chosen[v[j]];
                    adj[a].push_back({b, u});
                    adj[b].push_back({a, u});
                }
            }
        }
        long long skew_unique = 0;
        vector<int> reach_cnt(M, 0);
        vector<uint8_t> intersects(M, 0);
        for (int i = 0; i < M; ++i) {
            int di = sp.line_dir[chosen[i]];
            vector<int> nbrs, cands;
            for (auto& e : adj[i]) {
                intersects[e.first] = 1;
                nbrs.push_back(e.first);
            }
            for (auto& e1 : adj[i]) {
                int m = e1.first, u1 = e1.second;
                for (auto& e2 : adj[m]) {
                    int n = e2.first, u2 = e2.second;
                    if (n == i || u1 == u2) continue;
                    if (reach_cnt[n] == 0) cands.push_back(n);
                    reach_cnt[n]++;
                }
            }
            for (int n : cands) {
                if (reach_cnt[n] == 1 && !intersects[n] && sp.line_dir[chosen[n]] != di) {
                    skew_unique++;
                }
                reach_cnt[n] = 0;
            }
            for (int nb : nbrs) intersects[nb] = 0;
        }

        double p2 = 1.0 * p * p;
        double p3 = p2 * p;
        double p4 = p2 * p2;
        cout << fixed << setprecision(3)
             << "F_" << p << "^3 [" << tag << "] "
             << "M=" << M << " (" << M / p2 << " p^2), "
             << "I=" << I << " (" << I / p3 << " p^3), "
             << "skew_uniq=" << skew_unique << " (" << skew_unique / p4 << " p^4), "
             << "max_pt=" << max_pt_deg << ", max_dirline=" << max_pl << "\n";
    }
};

int main(int argc, char** argv) {
    bool run_large = (argc > 1 && std::string(argv[1]) == "--large");
    std::vector<int> primes = run_large ? std::vector<int>{5, 7, 11, 13, 17, 19, 23}
                                        : std::vector<int>{5, 7, 11, 13};
    for (int p : primes) {
        Space3D sp;
        sp.build(p);
        // Mode A: 1 line per direction (dir_cap = 1), pt_cap = p
        {
            Solver sv(sp, p, 1, p + 1);
            sv.run_ils(p <= 7 ? 15000 : 8000, 101);
            sv.report("1-per-dir");
        }
        // Mode B: Dispersed (pt_cap = 4, dir_cap = p, pg2_line_cap = 2*p + 2)
        {
            Solver sv(sp, 4, p, 2 * p + 2);
            sv.run_ils(p <= 7 ? 15000 : 8000, 202);
            sv.report("pt<=4, dirline<=2p+2");
        }
        // Mode C: Unconstrained direction line (allows Sec 6 bilinear model! pt_cap = 4, dir_cap = p, pg2_line_cap = p^2+p)
        {
            Solver sv(sp, 4, p, p * p + p);
            sv.run_ils(p <= 7 ? 15000 : 8000, 303);
            sv.report("pt<=4, UNCONSTRAINED dirline");
        }
    }
    return 0;
}
