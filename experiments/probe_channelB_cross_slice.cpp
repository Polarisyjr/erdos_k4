// Fast GF(q)^4 (including prime powers q = 2, 3, 4, 5, 7) C4-of-lines-free probe
// for Channel B cross-slice diagnostics.
// Safety: compile temporary binaries ONLY into scratch directory, never into repo!

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <unordered_map>
#include <vector>

using namespace std;

struct GF {
    int q;
    vector<vector<int>> add_tbl, sub_tbl, mul_tbl;
    vector<int> inv_tbl;

    void init(int q_) {
        q = q_;
        add_tbl.assign(q, vector<int>(q, 0));
        sub_tbl.assign(q, vector<int>(q, 0));
        mul_tbl.assign(q, vector<int>(q, 0));
        inv_tbl.assign(q, 0);

        if (q == 4) {
            // GF(4) = F_2[w] / (w^2 + w + 1), elements 0, 1, 2=w, 3=w+1
            for (int a = 0; a < 4; ++a) {
                for (int b = 0; b < 4; ++b) {
                    add_tbl[a][b] = a ^ b;
                    sub_tbl[a][b] = a ^ b;
                    int p = 0;
                    int x = a, y = b;
                    while (y) {
                        if (y & 1) p ^= x;
                        y >>= 1;
                        x <<= 1;
                        if (x & 4) x ^= 7; // x^2 + x + 1
                    }
                    mul_tbl[a][b] = p;
                }
            }
        } else {
            // Prime field F_p
            for (int a = 0; a < q; ++a) {
                for (int b = 0; b < q; ++b) {
                    add_tbl[a][b] = (a + b) % q;
                    sub_tbl[a][b] = (a - b + q) % q;
                    mul_tbl[a][b] = (a * b) % q;
                }
            }
        }
        for (int a = 1; a < q; ++a) {
            for (int b = 1; b < q; ++b) {
                if (mul_tbl[a][b] == 1) inv_tbl[a] = b;
            }
        }
    }

    inline int add(int a, int b) const { return add_tbl[a][b]; }
    inline int sub(int a, int b) const { return sub_tbl[a][b]; }
    inline int mul(int a, int b) const { return mul_tbl[a][b]; }
    inline int inv(int a) const { return inv_tbl[a]; }
    inline int neg(int a) const { return sub_tbl[0][a]; }
};

struct Space4D {
    GF F;
    int q, n_pts, n_dirs, n_lines, n_hyps;
    vector<vector<int>> pt_coords;
    vector<vector<int>> dir_vecs;
    vector<vector<int>> line_pts;
    vector<int> line_dir;
    vector<vector<int>> line_base;
    // Map canonical (base, dir) to lid
    unordered_map<uint64_t, int> line_lookup;

    int pt_to_id(const vector<int>& c) const {
        return ((c[0] * q + c[1]) * q + c[2]) * q + c[3];
    }

    uint64_t pack_bd(const vector<int>& b, int did) const {
        uint64_t k = did;
        for (int x : b) k = (k << 5) | (uint64_t)x;
        return k;
    }

    void build(int q_) {
        F.init(q_);
        q = q_;
        n_pts = q * q * q * q;
        pt_coords.assign(n_pts, vector<int>(4));
        for (int id = 0; id < n_pts; ++id) {
            int tmp = id;
            for (int i = 3; i >= 0; --i) {
                pt_coords[id][i] = tmp % q;
                tmp /= q;
            }
        }
        for (int pivot = 0; pivot < 4; ++pivot) {
            int tail = 1;
            for (int i = pivot + 1; i < 4; ++i) tail *= q;
            for (int t = 0; t < tail; ++t) {
                vector<int> d(4, 0);
                d[pivot] = 1;
                int tmp = t;
                for (int i = 3; i > pivot; --i) {
                    d[i] = tmp % q;
                    tmp /= q;
                }
                dir_vecs.push_back(d);
            }
        }
        n_dirs = (int)dir_vecs.size();
        n_hyps = n_dirs * q;

        int base_cnt = q * q * q;
        for (int did = 0; did < n_dirs; ++did) {
            const auto& d = dir_vecs[did];
            int pivot = 0;
            while (d[pivot] == 0) ++pivot;
            for (int bc = 0; bc < base_cnt; ++bc) {
                vector<int> base(4, 0);
                int tmp = bc;
                for (int i = 3; i >= 0; --i) {
                    if (i == pivot) continue;
                    base[i] = tmp % q;
                    tmp /= q;
                }
                vector<int> pts(q);
                for (int t = 0; t < q; ++t) {
                    vector<int> c(4);
                    for (int i = 0; i < 4; ++i) {
                        c[i] = F.add(base[i], F.mul(t, d[i]));
                    }
                    pts[t] = pt_to_id(c);
                }
                int lid = (int)line_pts.size();
                line_pts.push_back(pts);
                line_dir.push_back(did);
                line_base.push_back(base);
                line_lookup[pack_bd(base, did)] = lid;
            }
        }
        n_lines = (int)line_pts.size();
    }

    int find_line(const vector<int>& p0, const vector<int>& dir) const {
        int pivot = 0;
        while (pivot < 4 && dir[pivot] == 0) ++pivot;
        int inv_p = F.inv(dir[pivot]);
        vector<int> nd(4);
        for (int i = 0; i < 4; ++i) nd[i] = F.mul(dir[i], inv_p);
        // find did
        int did = -1;
        for (int id = 0; id < n_dirs; ++id) {
            if (dir_vecs[id] == nd) {
                did = id;
                break;
            }
        }
        int t = p0[pivot];
        vector<int> base(4);
        for (int i = 0; i < 4; ++i) {
            base[i] = F.sub(p0[i], F.mul(t, nd[i]));
        }
        auto it = line_lookup.find(pack_bd(base, did));
        return (it == line_lookup.end()) ? -1 : it->second;
    }
};

struct Searcher {
    const Space4D& sp;
    vector<uint8_t> in_set;
    vector<int> chosen;
    vector<vector<int>> pt_adj;

    struct Hit { int p1, l1, p2; };
    vector<int> lstamp;
    vector<vector<Hit>> lhits;
    int cur_stamp = 1;

    Searcher(const Space4D& sp_)
        : sp(sp_), in_set(sp_.n_lines, 0), pt_adj(sp_.n_pts),
          lstamp(sp_.n_lines, 0), lhits(sp_.n_lines) {}

    void clear() {
        fill(in_set.begin(), in_set.end(), 0);
        chosen.clear();
        for (auto& v : pt_adj) v.clear();
    }

    bool creates_c4(int cand) {
        if (in_set[cand]) return true;
        ++cur_stamp;
        const auto& pts = sp.line_pts[cand];
        for (int p1 : pts) {
            for (int l1 : pt_adj[p1]) {
                for (int p2 : sp.line_pts[l1]) {
                    if (p2 == p1) continue;
                    for (int l2 : pt_adj[p2]) {
                        if (l2 == l1) continue;
                        if (lstamp[l2] != cur_stamp) {
                            lstamp[l2] = cur_stamp;
                            lhits[l2].clear();
                        } else {
                            for (const auto& h : lhits[l2]) {
                                if (h.p1 != p1 && h.l1 != l1 && h.p2 != p2 &&
                                    h.p2 != p1 && p2 != h.p1) {
                                    return true;
                                }
                            }
                        }
                        lhits[l2].push_back({p1, l1, p2});
                    }
                }
            }
        }
        return false;
    }

    void add_line(int lid) {
        in_set[lid] = 1;
        chosen.push_back(lid);
        for (int pid : sp.line_pts[lid]) pt_adj[pid].push_back(lid);
    }

    void remove_line(int lid) {
        in_set[lid] = 0;
        auto it = find(chosen.begin(), chosen.end(), lid);
        if (it != chosen.end()) {
            *it = chosen.back();
            chosen.pop_back();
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

    bool verify_c4_free() {
        vector<int> copy = chosen;
        clear();
        for (int lid : copy) {
            if (creates_c4(lid)) return false;
            add_line(lid);
        }
        return true;
    }
};

// Build algebraic Sidon-v1 family (or char-2 multiplicative Sidon v1 family)
vector<int> build_sidon_v1(const Space4D& sp) {
    int q = sp.q;
    vector<int> A;
    bool mult_c = false;
    if (q == 2) {
        A = {1};
        mult_c = true;
    } else if (q == 3) {
        A = {0, 1, 2}; // size 3 -> 3 * 27 = 81 lines!
    } else if (q == 4) {
        // In GF(4), c(m) = m for m in {1, 2, 3}: c(a)+c(b) = a^b != 0 for a != b,
        // and < 4 distinct slopes so no 4-slope C4! Let's check!
        A = {1, 2, 3};
        mult_c = true;
    } else if (q == 5) {
        A = {0, 1, 2}; // size 3 -> 3 * 125 = 375 lines!
    } else if (q == 7) {
        A = {0, 1, 2, 4}; // difference set mod 7 -> 4 * 343 = 1372 lines!
    }
    vector<int> fam;
    for (int m : A) {
        int m2 = sp.F.mul(m, m);
        for (int b = 0; b < q; ++b) {
            int cm_b = mult_c ? sp.F.mul(m, b) : b;
            vector<int> dir = {1, m, m2, cm_b};
            for (int z0 = 0; z0 < q; ++z0) {
                for (int w0 = 0; w0 < q; ++w0) {
                    vector<int> p0 = {0, b, z0, w0};
                    int lid = sp.find_line(p0, dir);
                    fam.push_back(lid);
                }
            }
        }
    }
    return fam;
}

void report_family(const Space4D& sp, const string& label, const vector<int>& fam) {
    int q = sp.q;
    int M = (int)fam.size();
    double fq = (double)q;

    vector<int> pdeg(sp.n_pts, 0), dcnt(sp.n_dirs, 0);
    for (int lid : fam) {
        dcnt[sp.line_dir[lid]]++;
        for (int pid : sp.line_pts[lid]) pdeg[pid]++;
    }
    long long I = 0, P = 0;
    int max_pdeg = 0, dirs_used = 0, max_dir = 0;
    double mean_pdeg = (double)(M * q) / sp.n_pts;
    double var_pdeg = 0.0;
    for (int d : pdeg) {
        max_pdeg = max(max_pdeg, d);
        I += 1LL * d * (d - 1) / 2;
        var_pdeg += (d - mean_pdeg) * (d - mean_pdeg);
    }
    var_pdeg /= sp.n_pts;
    for (int c : dcnt) {
        if (c > 0) dirs_used++;
        max_dir = max(max_dir, c);
        P += 1LL * c * (c - 1) / 2;
    }

    // Slice statistics over all N = n_dirs * q affine 3-hyperplanes a.x = c
    double sum_delta1 = 0.0;
    int max_mH = 0;
    long long total_skew_uniq = 0;
    int good_slices_w2 = 0;

    // Build global adjacency map for unique transversal check
    // Wait: every transversal to skew (L, N) in H automatically lies in H!
    for (int did = 0; did < sp.n_dirs; ++did) {
        const auto& a = sp.dir_vecs[did];
        vector<vector<int>> h_lines(q);
        for (int lid : fam) {
            const auto& v = sp.dir_vecs[sp.line_dir[lid]];
            int dv = 0;
            for (int j = 0; j < 4; ++j) dv = sp.F.add(dv, sp.F.mul(a[j], v[j]));
            if (dv == 0) {
                const auto& b = sp.line_base[lid];
                int db = 0;
                for (int j = 0; j < 4; ++j) db = sp.F.add(db, sp.F.mul(a[j], b[j]));
                h_lines[db].push_back(lid);
            }
        }
        for (int c = 0; c < q; ++c) {
            const auto& Lset = h_lines[c];
            int mH = (int)Lset.size();
            max_mH = max(max_mH, mH);
            // Count I_H and unique skew 2-paths in H
            unordered_map<int, vector<int>> pt_in_H;
            for (int idx = 0; idx < mH; ++idx) {
                for (int pid : sp.line_pts[Lset[idx]]) {
                    pt_in_H[pid].push_back(idx);
                }
            }
            long long IH = 0;
            vector<vector<pair<int, int>>> adjH(mH); // (neighbor_idx, meet_pt)
            for (const auto& kv : pt_in_H) {
                int deg = (int)kv.second.size();
                IH += 1LL * deg * (deg - 1) / 2;
                for (int i = 0; i < deg; ++i) {
                    for (int j = 0; j < deg; ++j) {
                        if (i != j) adjH[kv.second[i]].push_back({kv.second[j], kv.first});
                    }
                }
            }
            sum_delta1 += (double)(mH * mH) / (fq * fq) - (2.0 * IH) / fq;

            // Skew unique 2-paths in H (only compute in detail for q <= 5 to stay instant)
            if (q <= 5 && mH > 0) {
                vector<int> cnt(mH, 0);
                vector<uint8_t> coplanar(mH, 0);
                long long w2_uniq_H = 0;
                for (int u = 0; u < mH; ++u) {
                    fill(cnt.begin(), cnt.end(), 0);
                    fill(coplanar.begin(), coplanar.end(), 0);
                    coplanar[u] = 1;
                    int du = sp.line_dir[Lset[u]];
                    for (int w = 0; w < mH; ++w) {
                        if (sp.line_dir[Lset[w]] == du) coplanar[w] = 1;
                    }
                    for (auto [v, p1] : adjH[u]) {
                        coplanar[v] = 1;
                        for (auto [w, p2] : adjH[v]) {
                            if (p2 != p1 && w != u) cnt[w]++;
                        }
                    }
                    for (int w = 0; w < mH; ++w) {
                        if (!coplanar[w] && cnt[w] == 1) w2_uniq_H++;
                    }
                }
                total_skew_uniq += w2_uniq_H;
                if (w2_uniq_H >= q * q) good_slices_w2++;
            }
        }
    }

    double formula_delta1 = -pow(fq, 4) * var_pdeg + (2.0 * P) / fq + (fq + 1.0 + 1.0 / fq) * M;

    cout << "[" << label << " | GF(" << q << ")^4]\n";
    cout << "  M = " << M
         << " | M/q^4 = " << fixed << setprecision(4) << M / pow(fq, 4)
         << " | M/q^3.75 = " << M / pow(fq, 3.75)
         << " | M/q^3.5 = " << M / pow(fq, 3.5) << "\n";
    cout << "  Dirs: " << dirs_used << "/" << sp.n_dirs << " (max_dir=" << max_dir << ", P=" << P << ")"
         << " | Pts: max_deg=" << max_pdeg << ", var=" << setprecision(3) << var_pdeg << ", I=" << I << "\n";
    cout << "  Slices: max_mH=" << max_mH
         << " | sum_H Delta_H(1)=" << setprecision(2) << sum_delta1
         << " (exact formula=" << formula_delta1 << ")";
    if (q <= 5) {
        cout << " | sum_H W2_skew_uniq=" << total_skew_uniq
             << " (slices >= q^2: " << good_slices_w2 << "/" << sp.n_hyps << ")";
    }
    cout << "\n";
}

int main() {
    for (int q : {2, 3, 4, 5, 7}) {
        Space4D sp;
        sp.build(q);
        mt19937 rng(42 + q);

        // 1. Algebraic Sidon-v1 construction + greedy completion
        vector<int> sidon = build_sidon_v1(sp);
        Searcher st(sp);
        bool sidon_ok = true;
        for (int lid : sidon) {
            if (st.creates_c4(lid)) {
                sidon_ok = false;
                break;
            }
            st.add_line(lid);
        }
        if (sidon_ok) {
            report_family(sp, "Algebraic Sidon-v1", st.chosen);
            // Greedy completion on top of Sidon-v1
            vector<int> order(sp.n_lines);
            iota(order.begin(), order.end(), 0);
            shuffle(order.begin(), order.end(), rng);
            for (int lid : order) {
                if (!st.creates_c4(lid)) st.add_line(lid);
            }
            if (!st.verify_c4_free()) {
                cerr << "Verification failed on Sidon+greedy!\n";
                return 1;
            }
            report_family(sp, "Sidon-v1 + Maximal Greedy", st.chosen);
        } else {
            cout << "[Algebraic Sidon-v1 HAS C4 at q=" << q << "!]\n";
        }

        // 2. Unbiased Random Greedy + ILS
        int starts = (q <= 4) ? 20 : (q == 5 ? 8 : 3);
        int rounds = (q <= 4) ? 150 : (q == 5 ? 40 : 8);
        vector<int> order(sp.n_lines);
        iota(order.begin(), order.end(), 0);
        vector<int> best;
        for (int s = 0; s < starts; ++s) {
            st.clear();
            shuffle(order.begin(), order.end(), rng);
            for (int lid : order) {
                if (!st.creates_c4(lid)) st.add_line(lid);
            }
            if (st.chosen.size() > best.size()) best = st.chosen;
        }
        st.clear();
        for (int lid : best) st.add_line(lid);
        for (int r = 0; r < rounds; ++r) {
            int cur_sz = (int)st.chosen.size();
            int krem = max(1, min(cur_sz / 5, 1 + (int)(rng() % max(2, cur_sz / 10))));
            for (int i = 0; i < krem && !st.chosen.empty(); ++i) {
                int idx = rng() % st.chosen.size();
                st.remove_line(st.chosen[idx]);
            }
            shuffle(order.begin(), order.end(), rng);
            for (int lid : order) {
                if (!st.creates_c4(lid)) st.add_line(lid);
            }
            if (st.chosen.size() > best.size()) {
                best = st.chosen;
            } else if (st.chosen.size() + 2 < best.size()) {
                st.clear();
                for (int lid : best) st.add_line(lid);
            }
        }
        st.clear();
        for (int lid : best) st.add_line(lid);
        if (!st.verify_c4_free()) {
            cerr << "Verification failed on ILS!\n";
            return 1;
        }
        report_family(sp, "Dispersed ILS Maximal", best);
        cout << "----------------------------------------------------------------------\n";
    }
    return 0;
}
