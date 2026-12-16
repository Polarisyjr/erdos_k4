// Fast local search & geometric diagnostics for C4-of-lines-free sets in F_p^d (d=3,4).
// Compile: g++ -O3 -std=c++17 search_c4free.cpp -o search_c4free
// Usage: ./search_c4free <p> <dim> <forbid_c3:0|1> <iters> <seed>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <unordered_map>
#include <vector>

using namespace std;

struct LineSpace {
    int p, dim, n_pts, n_lines, n_dirs;
    vector<vector<int>> line_pts;   // [lid] -> p point ids
    vector<int> line_dir;           // [lid] -> dir_id
    vector<vector<int>> dir_vecs;   // [did] -> normalized vector
    vector<vector<int>> line_base;  // [lid] -> canonical base point
    vector<vector<int>> pt_coords;  // [pid] -> coords

    int mod_inv(int a) const {
        int r = 1, b = a % p, e = p - 2;
        while (e) {
            if (e & 1) r = (r * b) % p;
            b = (b * b) % p;
            e >>= 1;
        }
        return r;
    }

    int pt_to_id(const vector<int>& c) const {
        int idx = 0;
        for (int x : c) idx = idx * p + x;
        return idx;
    }

    void build(int p_, int dim_) {
        p = p_;
        dim = dim_;
        n_pts = 1;
        for (int i = 0; i < dim; ++i) n_pts *= p;

        pt_coords.resize(n_pts, vector<int>(dim));
        for (int id = 0; id < n_pts; ++id) {
            int tmp = id;
            for (int i = dim - 1; i >= 0; --i) {
                pt_coords[id][i] = tmp % p;
                tmp /= p;
            }
        }

        // Enumerate directions
        for (int pivot = 0; pivot < dim; ++pivot) {
            int tail_cnt = 1;
            for (int i = pivot + 1; i < dim; ++i) tail_cnt *= p;
            for (int t = 0; t < tail_cnt; ++t) {
                vector<int> d(dim, 0);
                d[pivot] = 1;
                int tmp = t;
                for (int i = dim - 1; i > pivot; --i) {
                    d[i] = tmp % p;
                    tmp /= p;
                }
                dir_vecs.push_back(d);
            }
        }
        n_dirs = (int)dir_vecs.size();

        // Enumerate lines
        int base_cnt = 1;
        for (int i = 0; i < dim - 1; ++i) base_cnt *= p;

        for (int did = 0; did < n_dirs; ++did) {
            const auto& d = dir_vecs[did];
            int pivot = 0;
            while (d[pivot] == 0) ++pivot;
            for (int bc = 0; bc < base_cnt; ++bc) {
                vector<int> base(dim, 0);
                int tmp = bc;
                for (int i = dim - 1; i >= 0; --i) {
                    if (i == pivot) continue;
                    base[i] = tmp % p;
                    tmp /= p;
                }
                vector<int> pts(p);
                for (int t = 0; t < p; ++t) {
                    vector<int> c(dim);
                    for (int i = 0; i < dim; ++i) c[i] = (base[i] + t * d[i]) % p;
                    pts[t] = pt_to_id(c);
                }
                line_pts.push_back(pts);
                line_dir.push_back(did);
                line_base.push_back(base);
            }
        }
        n_lines = (int)line_pts.size();
    }
};

struct State {
    const LineSpace& sp;
    bool forbid_c3;
    vector<uint8_t> in_set;
    vector<int> chosen_list;
    vector<vector<int>> pt_adj; // active lines per point

    // Scratch buffers for fast C4/C3 checking
    vector<int> seen_pt_stamp;
    int stamp = 1;

    struct Hit {
        int p1, l1, p2;
    };
    vector<int> line_stamp;
    vector<vector<Hit>> line_hits;
    int lstamp = 1;

    State(const LineSpace& sp_, bool forbid_c3_)
        : sp(sp_), forbid_c3(forbid_c3_), in_set(sp_.n_lines, 0),
          pt_adj(sp_.n_pts), seen_pt_stamp(sp_.n_pts, 0),
          line_stamp(sp_.n_lines, 0), line_hits(sp_.n_lines) {}

    void clear() {
        fill(in_set.begin(), in_set.end(), 0);
        chosen_list.clear();
        for (auto& v : pt_adj) v.clear();
    }

    void add_line(int lid) {
        in_set[lid] = 1;
        chosen_list.push_back(lid);
        for (int pid : sp.line_pts[lid]) pt_adj[pid].push_back(lid);
    }

    void remove_line(int lid) {
        in_set[lid] = 0;
        auto it = find(chosen_list.begin(), chosen_list.end(), lid);
        if (it != chosen_list.end()) {
            *it = chosen_list.back();
            chosen_list.pop_back();
        }
        for (int pid : sp.line_pts[lid]) {
            auto& adj = pt_adj[pid];
            auto jt = find(adj.begin(), adj.end(), lid);
            if (jt != adj.end()) {
                *jt = adj.back();
                adj.pop_back();
            }
        }
    }

    bool creates_c3(int cand) {
        ++stamp;
        if (stamp == 0) {
            fill(seen_pt_stamp.begin(), seen_pt_stamp.end(), 0);
            stamp = 1;
        }
        const auto& pts = sp.line_pts[cand];
        for (int u : pts) {
            // Check first, then mark (since two chosen lines through u can't meet again)
            for (int l1 : pt_adj[u]) {
                for (int w : sp.line_pts[l1]) {
                    if (w == u) continue;
                    if (seen_pt_stamp[w] == stamp) return true;
                }
            }
            for (int l1 : pt_adj[u]) {
                for (int w : sp.line_pts[l1]) {
                    if (w != u) seen_pt_stamp[w] = stamp;
                }
            }
        }
        return false;
    }

    bool creates_c4(int cand) {
        ++lstamp;
        if (lstamp == 0) {
            fill(line_stamp.begin(), line_stamp.end(), 0);
            lstamp = 1;
        }
        const auto& pts = sp.line_pts[cand];
        for (int p1 : pts) {
            for (int l1 : pt_adj[p1]) {
                for (int p2 : sp.line_pts[l1]) {
                    if (p2 == p1) continue;
                    for (int l2 : pt_adj[p2]) {
                        if (l2 == l1) continue;
                        if (line_stamp[l2] != lstamp) {
                            line_stamp[l2] = lstamp;
                            line_hits[l2].clear();
                        } else {
                            for (const auto& h : line_hits[l2]) {
                                if (h.p1 != p1 && h.l1 != l1 && h.p2 != p2) {
                                    return true;
                                }
                            }
                        }
                        line_hits[l2].push_back({p1, l1, p2});
                    }
                }
            }
        }
        return false;
    }

    bool can_add(int cand) {
        if (in_set[cand]) return false;
        if (forbid_c3 && creates_c3(cand)) return false;
        if (creates_c4(cand)) return false;
        return true;
    }

    bool verify_all() {
        vector<int> saved = chosen_list;
        clear();
        for (int lid : saved) {
            if (!can_add(lid)) return false;
            add_line(lid);
        }
        return true;
    }
};

// Diagnostics on the best found line set
void diagnose(const LineSpace& sp, const vector<int>& fam, bool forbid_c3) {
    int M = (int)fam.size();
    int p = sp.p, d = sp.dim;
    double q = p;

    // Direction counts
    vector<int> dcnt(sp.n_dirs, 0);
    for (int lid : fam) dcnt[sp.line_dir[lid]]++;
    int D_used = 0, max_dir = 0;
    long long P_pairs = 0;
    for (int c : dcnt) {
        if (c > 0) D_used++;
        max_dir = max(max_dir, c);
        P_pairs += 1LL * c * (c - 1) / 2;
    }

    // Point degrees & intersecting pairs
    vector<int> pdeg(sp.n_pts, 0);
    for (int lid : fam)
        for (int pid : sp.line_pts[lid]) pdeg[pid]++;
    int max_pdeg = 0, zero_pts = 0;
    long long I_pairs = 0;
    for (int deg : pdeg) {
        max_pdeg = max(max_pdeg, deg);
        if (deg == 0) zero_pts++;
        I_pairs += 1LL * deg * (deg - 1) / 2;
    }

    // Count triangles
    long long T_cnt = 0;
    vector<vector<int>> pt_adj(sp.n_pts);
    for (int lid : fam)
        for (int pid : sp.line_pts[lid]) pt_adj[pid].push_back(lid);
    for (int i = 0; i < M; ++i) {
        int l1 = fam[i];
        // count triangles containing l1 as lowest index
        unordered_map<int, int> reach; // point -> count of lines > l1 from l1
        for (int u : sp.line_pts[l1]) {
            for (int l2 : pt_adj[u]) {
                if (l2 <= l1) continue;
                for (int w : sp.line_pts[l2]) {
                    if (w == u) continue;
                    T_cnt += reach[w];
                    reach[w]++;
                }
            }
        }
    }

    // Hyperplane / 2-plane statistics for d=3 (2-planes are hyperplanes!)
    // For any d, check lines contained in each affine hyperplane a.x = c
    int max_hyp = 0;
    int hyp_ge3 = 0;
    long long hyp_sum_sq = 0;
    for (int did = 0; did < sp.n_dirs; ++did) {
        const auto& a = sp.dir_vecs[did]; // normal vector
        vector<int> hcnt(p, 0);
        for (int lid : fam) {
            const auto& v = sp.dir_vecs[sp.line_dir[lid]];
            int dot_v = 0;
            for (int j = 0; j < d; ++j) dot_v += a[j] * v[j];
            if (dot_v % p == 0) {
                const auto& b = sp.line_base[lid];
                int dot_b = 0;
                for (int j = 0; j < d; ++j) dot_b += a[j] * b[j];
                hcnt[dot_b % p]++;
            }
        }
        for (int c = 0; c < p; ++c) {
            max_hyp = max(max_hyp, hcnt[c]);
            if (hcnt[c] >= 3) hyp_ge3++;
            hyp_sum_sq += 1LL * hcnt[c] * hcnt[c];
        }
    }

    cout << "=== F_" << p << "^" << d << (forbid_c3 ? " [no-C3,C4]" : " [no-C4]") << " ===\n";
    cout << "  M = " << M << " / " << sp.n_lines;
    if (d == 3) {
        cout << " | M/q^2 = " << fixed << setprecision(3) << M / (q * q)
             << " | M/q^(5/2) = " << M / pow(q, 2.5);
    } else {
        cout << " | M/q^4 = " << fixed << setprecision(3) << M / pow(q, 4)
             << " | M/q^(15/4) = " << M / pow(q, 3.75)
             << " | M/q^(7/2) = " << M / pow(q, 3.5);
    }
    cout << "\n";
    cout << "  Dirs used: " << D_used << "/" << sp.n_dirs
         << " (max/dir=" << max_dir << ", P=" << P_pairs << ")\n";
    cout << "  Points: avg_deg=" << setprecision(2) << (1.0 * M * p / sp.n_pts)
         << ", max_deg=" << max_pdeg << ", isolated=" << zero_pts << "/" << sp.n_pts
         << " | I=" << I_pairs << ", T=" << T_cnt << "\n";
    cout << "  Hyperplanes (" << (d == 3 ? "2-planes" : "3-spaces")
         << "): max_lines=" << max_hyp << ", count(>=3)=" << hyp_ge3
         << ", sum(m^2)=" << hyp_sum_sq << "\n";
}

int main(int argc, char** argv) {
    if (argc < 5) {
        cerr << "Usage: " << argv[0] << " <p> <dim> <forbid_c3:0|1> <ils_rounds> [seed]\n";
        return 1;
    }
    int p = atoi(argv[1]);
    int dim = atoi(argv[2]);
    bool forbid_c3 = atoi(argv[3]) != 0;
    int rounds = atoi(argv[4]);
    int seed = (argc >= 6) ? atoi(argv[5]) : 42;

    LineSpace sp;
    sp.build(p, dim);
    mt19937 rng(seed);

    State st(sp, forbid_c3);
    vector<int> order(sp.n_lines);
    iota(order.begin(), order.end(), 0);

    // Multi-start greedy initialization
    vector<int> best;
    int init_starts = min(20, max(5, rounds / 5));
    for (int s = 0; s < init_starts; ++s) {
        st.clear();
        shuffle(order.begin(), order.end(), rng);
        for (int lid : order) {
            if (st.can_add(lid)) st.add_line(lid);
        }
        if (st.chosen_list.size() > best.size()) best = st.chosen_list;
    }

    // Also try star-seeded initialization (all lines through origin)
    {
        st.clear();
        vector<int> star_first;
        vector<int> rest;
        for (int lid = 0; lid < sp.n_lines; ++lid) {
            bool has0 = false;
            for (int pid : sp.line_pts[lid]) if (pid == 0) has0 = true;
            if (has0) star_first.push_back(lid);
            else rest.push_back(lid);
        }
        shuffle(star_first.begin(), star_first.end(), rng);
        shuffle(rest.begin(), rest.end(), rng);
        for (int lid : star_first) if (st.can_add(lid)) st.add_line(lid);
        for (int lid : rest) if (st.can_add(lid)) st.add_line(lid);
        if (st.chosen_list.size() > best.size()) best = st.chosen_list;
    }

    // Iterated Local Search (ruin-and-recreate)
    st.clear();
    for (int lid : best) st.add_line(lid);

    for (int r = 0; r < rounds; ++r) {
        // Restore best occasionally or perturb current
        vector<int> backup = st.chosen_list;
        int cur_sz = (int)st.chosen_list.size();
        int k_rem = max(1, min(cur_sz / 4, 1 + (int)(rng() % max(2, cur_sz / 8))));
        for (int i = 0; i < k_rem && !st.chosen_list.empty(); ++i) {
            int idx = rng() % st.chosen_list.size();
            st.remove_line(st.chosen_list[idx]);
        }
        shuffle(order.begin(), order.end(), rng);
        for (int lid : order) {
            if (st.can_add(lid)) st.add_line(lid);
        }
        if (st.chosen_list.size() > best.size()) {
            best = st.chosen_list;
        } else if (st.chosen_list.size() + 2 < best.size() && (rng() % 3 != 0)) {
            // Revert to best
            st.clear();
            for (int lid : best) st.add_line(lid);
        }
    }

    st.clear();
    for (int lid : best) st.add_line(lid);
    if (!st.verify_all()) {
        cerr << "ERROR: verification failed!\n";
        return 2;
    }
    diagnose(sp, best, forbid_c3);
    return 0;
}
