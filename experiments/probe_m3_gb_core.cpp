// Fast C++ spectral, trace, and Simulated Annealing probe for Hard Core 1:
// H_{m^3, g(b)} over F_p (p >= 5) with arbitrary bijection g in S_p.
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <random>
#include <string>
#include <vector>

using cd = std::complex<double>;

static int mod_pow(int a, int e, int p) {
    long long r = 1, b = ((a % p) + p) % p;
    while (e > 0) {
        if (e & 1) r = (r * b) % p;
        b = (b * b) % p;
        e >>= 1;
    }
    return (int)r;
}

struct Edge {
    int row;   // left vertex (b, m1, m2) in [0, p^2(p-1))
    int col;   // right vertex (v, yp, n1, n2) in [0, (p-1)p^2(p-1))
    int col_s; // sub right vertex (b1p, v, n1) if (b1p - b2p)%p == 1 else -1
    uint8_t dz;
    uint8_t dw;
};

struct GraphData {
    int p;
    int NL;
    int NR;
    int NR_sub;
    std::vector<Edge> edges;
    std::vector<Edge> sub_edges;
};

static void build_graph(int p, const std::vector<int>& g, GraphData& gd) {
    gd.p = p;
    gd.NL = p * p * (p - 1);
    gd.NR = (p - 1) * p * p * (p - 1);
    gd.NR_sub = p * (p - 1) * p;
    gd.edges.clear();
    gd.sub_edges.clear();
    gd.edges.reserve((size_t)p * p * p * p * p / 2);

    std::vector<int> invs(p, 0);
    for (int x = 1; x < p; ++x) invs[x] = mod_pow(x, p - 2, p);
    int inv3 = invs[3];

    // Precompute pair index (m1, m2) -> [0, p(p-1))
    std::vector<int> pair_idx(p * p, -1);
    int cnt = 0;
    for (int m1 = 0; m1 < p; ++m1) {
        for (int m2 = 0; m2 < p; ++m2) {
            if (m1 != m2) pair_idx[m1 * p + m2] = cnt++;
        }
    }
    int P2 = p * (p - 1);

    for (int b = 0; b < p; ++b) {
        int gb = g[b];
        for (int b1p = 0; b1p < p; ++b1p) {
            if (b1p == b) continue;
            int h1 = (b - b1p + p) % p;
            int gb1 = g[b1p];
            for (int b2p = 0; b2p < p; ++b2p) {
                if (b2p == b || b2p == b1p) continue;
                int h2 = (b - b2p + p) % p;
                int gb2 = g[b2p];
                int gamma12 = ((gb1 - gb + p) % p) * invs[(gb2 - gb + p) % p] % p;
                int inv_gm1 = invs[(gamma12 - 1 + p) % p];
                bool is_sub = (((b1p - b2p + p) % p) == 1);

                for (int tm1 = 1; tm1 < p; ++tm1) {
                    int gm_h2_tm1 = (gamma12 * h2 % p) * tm1 % p;
                    int h2_tm1 = (h2 * tm1) % p;
                    int h1_tm1 = (h1 * tm1) % p;
                    int term1_L = h1_tm1; // used below

                    for (int tm2 = 1; tm2 < p; ++tm2) {
                        if (tm1 == tm2) continue;
                        int h1_tm2 = (h1 * tm2) % p;
                        int num_v = (gm_h2_tm1 - h1_tm2 + p) % p;
                        if (num_v == 0) continue;
                        if (h1_tm2 == h2_tm1) continue;
                        int h2_tm2 = (h2 * tm2) % p;
                        int denom_L0 = (h1_tm1 - h2_tm2 + p) % p;
                        if (denom_L0 == 0) continue;

                        int v = (long long)num_v * inv_gm1 % p * invs[(tm1 * tm2) % p] % p;
                        int inv_v = invs[v];
                        int p2_L = h2_tm2 * ((v * tm2 + h2) % p) % p;
                        int p1_L = term1_L * ((v * tm1 + h1) % p) % p;
                        int num_L = (p2_L - p1_L + p) % p;
                        int L = (long long)num_L * inv3 % p * inv_v % p * invs[denom_L0] % p;

                        int m1 = (L + tm1) % p;
                        int m2 = (L + tm2) % p;
                        int tn1 = (h1 * inv_v) % p;
                        int tn2 = (h2 * inv_v) % p;
                        int n1 = (L + tn1) % p;
                        int n2 = (L + tn2) % p;
                        int yp = (b + v * L) % p;

                        long long L3 = (long long)L * L % p * L % p;
                        long long subz = (3LL * L % p * tm1 % p * tn1 % p + (long long)tm1 * tn1 % p * ((tm1 + tn1) % p)) % p;
                        int dz = (int)((long long)v * ((L3 - subz + p) % p) % p);
                        int num_dw = ((gb * tn1 - gb1 * tm1) % p + p) % p;
                        int dw = (int)((long long)v * num_dw % p * invs[(tn1 - tm1 + p) % p] % p);

                        int row = b * P2 + pair_idx[m1 * p + m2];
                        int col = ((v - 1) * p + yp) * P2 + pair_idx[n1 * p + n2];
                        int col_s = is_sub ? ((b1p * (p - 1) + (v - 1)) * p + n1) : -1;
                        Edge e{row, col, col_s, (uint8_t)dz, (uint8_t)dw};
                        gd.edges.push_back(e);
                        if (is_sub) gd.sub_edges.push_back(e);
                    }
                }
            }
        }
    }
}

// Compute top singular value (and optionally second singular value for real T0)
// via Golub-Kahan bidiagonalization (Lanczos) or orthogonalized power iteration!
static void top_two_sv_T0(int NL, int NR, const std::vector<Edge>& edges, bool use_sub, double& s1, double& s2, int iters = 45) {
    std::mt19937_64 rng(12345);
    std::normal_distribution<double> nd(0.0, 1.0);
    std::vector<double> u1(NL), u2(NL), v1(NR), v2(NR);
    for (int i = 0; i < NL; ++i) { u1[i] = 1.0 + 0.05 * nd(rng); u2[i] = nd(rng); }
    auto norm_vec = [](std::vector<double>& x) {
        double s = 0;
        for (double val : x) s += val * val;
        s = std::sqrt(s);
        if (s > 1e-15) for (double& val : x) val /= s;
        return s;
    };
    auto ortho = [](const std::vector<double>& a, std::vector<double>& b) {
        double dot = 0;
        for (size_t i = 0; i < a.size(); ++i) dot += a[i] * b[i];
        for (size_t i = 0; i < a.size(); ++i) b[i] -= dot * a[i];
    };
    norm_vec(u1);
    ortho(u1, u2);
    norm_vec(u2);

    for (int it = 0; it < iters; ++it) {
        std::fill(v1.begin(), v1.end(), 0.0);
        std::fill(v2.begin(), v2.end(), 0.0);
        for (const auto& e : edges) {
            int c = use_sub ? e.col_s : e.col;
            v1[c] += u1[e.row];
            v2[c] += u2[e.row];
        }
        std::fill(u1.begin(), u1.end(), 0.0);
        std::fill(u2.begin(), u2.end(), 0.0);
        for (const auto& e : edges) {
            int c = use_sub ? e.col_s : e.col;
            u1[e.row] += v1[c];
            u2[e.row] += v2[c];
        }
        // Rayleigh-Ritz on 2D subspace span{u1, u2} for fast exact convergence!
        double n1 = norm_vec(u1);
        ortho(u1, u2);
        double n2 = norm_vec(u2);
        (void)n1; (void)n2;
    }
    // One final apply to get exact 2x2 Rayleigh-Ritz singular values
    std::fill(v1.begin(), v1.end(), 0.0);
    std::fill(v2.begin(), v2.end(), 0.0);
    for (const auto& e : edges) {
        int c = use_sub ? e.col_s : e.col;
        v1[c] += u1[e.row];
        v2[c] += u2[e.row];
    }
    double a11 = 0, a12 = 0, a22 = 0;
    for (int j = 0; j < NR; ++j) {
        a11 += v1[j] * v1[j];
        a12 += v1[j] * v2[j];
        a22 += v2[j] * v2[j];
    }
    double tr = a11 + a22;
    double disc = std::sqrt(std::max(0.0, (a11 - a22) * (a11 - a22) + 4.0 * a12 * a12));
    s1 = std::sqrt(std::max(0.0, 0.5 * (tr + disc)));
    s2 = std::sqrt(std::max(0.0, 0.5 * (tr - disc)));
}

static double top_sv_Txi(int p, int NL, int NR, const std::vector<Edge>& edges, bool use_sub, int xz, int xw, const std::vector<cd>& omegas, int iters = 35) {
    std::mt19937_64 rng(67890 + xz * 101 + xw);
    std::normal_distribution<double> nd(0.0, 1.0);
    // Use 2-vector block power iteration so close top singular values never stall!
    std::vector<cd> u1(NL), u2(NL), v1(NR), v2(NR);
    for (int i = 0; i < NL; ++i) {
        u1[i] = cd(nd(rng), nd(rng));
        u2[i] = cd(nd(rng), nd(rng));
    }
    auto norm_vec = [](std::vector<cd>& x) {
        double s = 0;
        for (const cd& val : x) s += std::norm(val);
        s = std::sqrt(s);
        if (s > 1e-15) for (cd& val : x) val /= s;
        return s;
    };
    auto ortho = [](const std::vector<cd>& a, std::vector<cd>& b) {
        cd dot(0.0, 0.0);
        for (size_t i = 0; i < a.size(); ++i) dot += std::conj(a[i]) * b[i];
        for (size_t i = 0; i < a.size(); ++i) b[i] -= dot * a[i];
    };
    norm_vec(u1);
    ortho(u1, u2);
    norm_vec(u2);

    // Precompute edge phase index
    std::vector<cd> eph(edges.size());
    for (size_t idx = 0; idx < edges.size(); ++idx) {
        int ph_idx = (xz * edges[idx].dz + xw * edges[idx].dw) % p;
        eph[idx] = omegas[ph_idx];
    }

    for (int it = 0; it < iters; ++it) {
        std::fill(v1.begin(), v1.end(), cd(0, 0));
        std::fill(v2.begin(), v2.end(), cd(0, 0));
        for (size_t idx = 0; idx < edges.size(); ++idx) {
            const auto& e = edges[idx];
            int c = use_sub ? e.col_s : e.col;
            cd cj = std::conj(eph[idx]);
            v1[c] += cj * u1[e.row];
            v2[c] += cj * u2[e.row];
        }
        std::fill(u1.begin(), u1.end(), cd(0, 0));
        std::fill(u2.begin(), u2.end(), cd(0, 0));
        for (size_t idx = 0; idx < edges.size(); ++idx) {
            const auto& e = edges[idx];
            int c = use_sub ? e.col_s : e.col;
            cd ph = eph[idx];
            u1[e.row] += ph * v1[c];
            u2[e.row] += ph * v2[c];
        }
        norm_vec(u1);
        ortho(u1, u2);
        norm_vec(u2);
    }
    std::fill(v1.begin(), v1.end(), cd(0, 0));
    std::fill(v2.begin(), v2.end(), cd(0, 0));
    for (size_t idx = 0; idx < edges.size(); ++idx) {
        const auto& e = edges[idx];
        int c = use_sub ? e.col_s : e.col;
        cd cj = std::conj(eph[idx]);
        v1[c] += cj * u1[e.row];
        v2[c] += cj * u2[e.row];
    }
    double a11 = 0, a22 = 0;
    cd a12(0, 0);
    for (int j = 0; j < NR; ++j) {
        a11 += std::norm(v1[j]);
        a22 += std::norm(v2[j]);
        a12 += std::conj(v1[j]) * v2[j];
    }
    double tr = a11 + a22;
    double disc = std::sqrt(std::max(0.0, (a11 - a22) * (a11 - a22) + 4.0 * std::norm(a12)));
    return std::sqrt(std::max(0.0, 0.5 * (tr + disc)));
}

static double compute_max_xi(int p, const GraphData& gd, bool use_sub, int& best_xz, int& best_xw, int iters = 35) {
    std::vector<cd> omegas(p);
    for (int k = 0; k < p; ++k) {
        double ang = 2.0 * M_PI * k / p;
        omegas[k] = cd(std::cos(ang), std::sin(ang));
    }
    const auto& ed = use_sub ? gd.sub_edges : gd.edges;
    int NR = use_sub ? gd.NR_sub : gd.NR;
    double mx = 0.0;
    best_xz = 0; best_xw = 1;
    for (int ray = -1; ray < p; ++ray) {
        int xz = (ray == -1) ? 0 : 1;
        int xw = (ray == -1) ? 1 : ray;
        double sv = top_sv_Txi(p, gd.NL, NR, ed, use_sub, xz, xw, omegas, iters);
        if (sv > mx) {
            mx = sv;
            best_xz = xz;
            best_xw = xw;
        }
    }
    return mx;
}

// Compute exact Kikuchi / hollow 4th moment ||O_xi^2 - diag(O_xi^2)||_F and ||O_xi||_op upper bound for p <= 13!
static double hollow_fourth_moment_bound(int p, const GraphData& gd, int xz, int xw) {
    int NL = gd.NL;
    std::vector<cd> omegas(p);
    for (int k = 0; k < p; ++k) {
        double ang = 2.0 * M_PI * k / p;
        omegas[k] = cd(std::cos(ang), std::sin(ang));
    }
    // Group edges by right vertex col
    std::vector<std::vector<std::pair<int, cd>>> cols(gd.NR);
    std::vector<double> dL(NL, 0.0);
    for (const auto& e : gd.edges) {
        int ph_idx = (xz * e.dz + xw * e.dw) % p;
        cols[e.col].push_back({e.row, omegas[ph_idx]});
        dL[e.row] += 1.0;
    }
    // Build O_xi = T_xi T_xi^* - diag
    std::vector<cd> O((size_t)NL * NL, cd(0, 0));
    for (int c = 0; c < gd.NR; ++c) {
        const auto& vec = cols[c];
        size_t sz = vec.size();
        for (size_t i = 0; i < sz; ++i) {
            int ri = vec[i].first;
            cd pi = vec[i].second;
            for (size_t j = 0; j < sz; ++j) {
                if (i == j) continue;
                int rj = vec[j].first;
                if (ri != rj) {
                    O[(size_t)ri * NL + rj] += pi * std::conj(vec[j].second);
                }
            }
        }
    }
    // Compute O^2 = D2 + R_xi
    double max_D = *std::max_element(dL.begin(), dL.end());
    double max_D2 = 0.0;
    double frob_R2 = 0.0;
    for (int i = 0; i < NL; ++i) {
        double d2_i = 0.0;
        for (int k = 0; k < NL; ++k) d2_i += std::norm(O[(size_t)i * NL + k]);
        if (d2_i > max_D2) max_D2 = d2_i;
    }
    // Compute off-diagonal of O^2 in blocks
    for (int i = 0; i < NL; ++i) {
        for (int j = i + 1; j < NL; ++j) {
            cd s(0, 0);
            const cd* row_i = &O[(size_t)i * NL];
            const cd* row_j = &O[(size_t)j * NL];
            // O is Hermitian so O_{k, j} = conj(O_{j, k})
            for (int k = 0; k < NL; ++k) {
                s += row_i[k] * std::conj(row_j[k]);
            }
            frob_R2 += 2.0 * std::norm(s);
        }
    }
    // ||T_xi||_op^2 <= max_D + sqrt(max_D2 + sqrt(frob_R2))
    double bound_O2 = max_D2 + std::sqrt(frob_R2);
    double bound_T = std::sqrt(max_D + std::sqrt(bound_O2));
    return bound_T;
}

static std::vector<std::pair<std::string, std::vector<int>>> make_bijections(int p) {
    std::vector<std::pair<std::string, std::vector<int>>> res;
    std::vector<int> id(p);
    std::iota(id.begin(), id.end(), 0);
    res.push_back({"id", id});

    std::vector<int> inv(p, 0);
    for (int b = 1; b < p; ++b) inv[b] = mod_pow(b, p - 2, p);
    res.push_back({"inv", inv});

    int exp_k = ((p - 1) % 3 != 0) ? 3 : (((p - 1) % 5 != 0) ? 5 : 7);
    if (std::gcd(exp_k, p - 1) == 1) {
        std::vector<int> pk(p);
        for (int b = 0; b < p; ++b) pk[b] = mod_pow(b, exp_k, p);
        res.push_back({"b^" + std::to_string(exp_k), pk});
    }

    // Discrete log
    int prim = 2;
    for (int cand = 2; cand < p; ++cand) {
        int cur = 1, ord = 0;
        for (int k = 1; k < p; ++k) {
            cur = (cur * cand) % p;
            if (cur == 1) { ord = k; break; }
        }
        if (ord == p - 1) { prim = cand; break; }
    }
    std::vector<int> dlog(p, 0);
    for (int k = 1; k < p; ++k) dlog[mod_pow(prim, k, p)] = k % p;
    res.push_back({"dlog", dlog});

    // Piecewise flip top half
    std::vector<int> pw(p);
    int half = p / 2;
    for (int i = 0; i < half; ++i) pw[i] = i;
    for (int i = half; i < p; ++i) pw[i] = p - 1 - (i - half);
    res.push_back({"piecewise", pw});

    // Quadratic-residue split permutation (maps QRs to 1..(p-1)/2, NRs to (p+1)/2..p-1)
    std::vector<int> qr(p, 0), is_qr(p, 0);
    for (int x = 1; x < p; ++x) is_qr[(x * x) % p] = 1;
    int c1 = 1, c2 = (p + 1) / 2;
    for (int b = 1; b < p; ++b) qr[b] = is_qr[b] ? (c1++) : (c2++);
    res.push_back({"qr_split", qr});

    std::mt19937 rng(42 + p);
    std::vector<int> r1 = id, r2 = id;
    std::shuffle(r1.begin(), r1.end(), rng);
    std::shuffle(r2.begin(), r2.end(), rng);
    res.push_back({"rand1", r1});
    res.push_back({"rand2", r2});
    return res;
}

static void run_simulated_annealing(int p, int steps) {
    std::mt19937 rng(999 + p);
    std::vector<int> g(p);
    std::iota(g.begin(), g.end(), 0);
    std::shuffle(g.begin(), g.end(), rng);

    GraphData gd;
    auto eval_g = [&](const std::vector<int>& perm, double& s1_0, double& s2_0, double& max_xi) {
        build_graph(p, perm, gd);
        top_two_sv_T0(gd.NL, gd.NR, gd.edges, false, s1_0, s2_0, 28);
        int bx, bw;
        max_xi = compute_max_xi(p, gd, false, bx, bw, 22);
    };

    // SA 1: Maximize max_xi / s1_0 (and raw max_xi)
    double s1_0, s2_0, cur_xi;
    eval_g(g, s1_0, s2_0, cur_xi);
    double cur_obj = cur_xi / s1_0;
    double best_ratio_xi = cur_obj, best_raw_xi = cur_xi, best_s1_at_xi = s1_0;
    std::vector<int> best_g_xi = g;

    for (int st = 0; st < steps; ++st) {
        double T = 0.03 * std::pow(0.05, (double)st / steps);
        int i = rng() % p, j = rng() % p;
        if (i == j) continue;
        std::swap(g[i], g[j]);
        double ns1, ns2, nxi;
        eval_g(g, ns1, ns2, nxi);
        double nobj = nxi / ns1;
        if (nobj > best_ratio_xi) {
            best_ratio_xi = nobj;
            best_raw_xi = nxi;
            best_s1_at_xi = ns1;
            best_g_xi = g;
        }
        if (nobj >= cur_obj || std::generate_canonical<double, 32>(rng) < std::exp((nobj - cur_obj) / T)) {
            cur_obj = nobj;
        } else {
            std::swap(g[i], g[j]);
        }
    }

    // Re-evaluate best_g_xi with high-precision 50-iter Lanczos
    build_graph(p, best_g_xi, gd);
    double hs1, hs2;
    top_two_sv_T0(gd.NL, gd.NR, gd.edges, false, hs1, hs2, 55);
    int bx, bw;
    double hxi = compute_max_xi(p, gd, false, bx, bw, 45);

    // SA 2: Maximize s2(T0) / s1(T0)
    std::iota(g.begin(), g.end(), 0);
    std::shuffle(g.begin(), g.end(), rng);
    eval_g(g, s1_0, s2_0, cur_xi);
    cur_obj = s2_0 / s1_0;
    std::vector<int> best_g_s2 = g;
    double best_ratio_s2 = cur_obj;
    for (int st = 0; st < steps; ++st) {
        double T = 0.03 * std::pow(0.05, (double)st / steps);
        int i = rng() % p, j = rng() % p;
        if (i == j) continue;
        std::swap(g[i], g[j]);
        build_graph(p, g, gd);
        double ns1, ns2;
        top_two_sv_T0(gd.NL, gd.NR, gd.edges, false, ns1, ns2, 28);
        double nobj = ns2 / ns1;
        if (nobj > best_ratio_s2) {
            best_ratio_s2 = nobj;
            best_g_s2 = g;
        }
        if (nobj >= cur_obj || std::generate_canonical<double, 32>(rng) < std::exp((nobj - cur_obj) / T)) {
            cur_obj = nobj;
        } else {
            std::swap(g[i], g[j]);
        }
    }
    build_graph(p, best_g_s2, gd);
    double hs1_2, hs2_2;
    top_two_sv_T0(gd.NL, gd.NR, gd.edges, false, hs1_2, hs2_2, 55);
    int bx2, bw2;
    double hxi_2 = compute_max_xi(p, gd, false, bx2, bw2, 45);

    std::printf("  [SA p=%2d, %d steps] Worst max_xi/s1: s1=%.2f, s2=%.2f, max_xi=%.2f@(%d,%d), ratio=%.4f | g=[",
                p, steps, hs1, hs2, hxi, bx, bw, hxi / hs1);
    for (int i = 0; i < p; ++i) std::printf("%d%s", best_g_xi[i], i + 1 == p ? "]\n" : ",");
    std::printf("  [SA p=%2d, %d steps] Worst  s2/s1   : s1=%.2f, s2=%.2f, max_xi=%.2f@(%d,%d), ratio=%.4f | g=[",
                p, steps, hs1_2, hs2_2, hxi_2, bx2, bw2, hs2_2 / hs1_2);
    for (int i = 0; i < p; ++i) std::printf("%d%s", best_g_s2[i], i + 1 == p ? "]\n" : ",");
    std::fflush(stdout);
}

int main() {
    std::vector<int> primes = {5, 7, 11, 13, 17, 19, 23};
    GraphData gd;
    for (int p : primes) {
        std::printf("============================================================================================================================\n");
        auto bijs = make_bijections(p);
        for (const auto& kv : bijs) {
            build_graph(p, kv.second, gd);
            double s1 = 0, s2 = 0, s1_sub = 0, s2_sub = 0;
            top_two_sv_T0(gd.NL, gd.NR, gd.edges, false, s1, s2, 50);
            int bx = 0, bw = 0, bxs = 0, bws = 0;
            double max_xi = compute_max_xi(p, gd, false, bx, bw, 40);

            top_two_sv_T0(gd.NL, gd.NR_sub, gd.sub_edges, true, s1_sub, s2_sub, 50);
            double max_xi_sub = compute_max_xi(p, gd, true, bxs, bws, 40);

            double kik_bd = -1.0;
            if (p <= 11 && (kv.first == "id" || kv.first == "inv" || kv.first == "rand1")) {
                kik_bd = hollow_fourth_moment_bound(p, gd, bx, bw);
            }

            std::printf(
                "p=%2d | g=%-9s | #E=%7zu | FULL: s1=%6.2f (p^1.5=%6.1f) s2=%6.2f (s2/s1=%.3f) max_xi=%6.2f@(%d,%d) (xi/s1=%.3f)%s | "
                "SUB: s1=%5.2f s2=%5.2f xi=%5.2f\n",
                p, kv.first.c_str(), gd.edges.size(),
                s1, std::pow(p, 1.5), s2, s2 / s1, max_xi, bx, bw, max_xi / s1,
                (kik_bd > 0 ? (" [Kik4=" + std::to_string(kik_bd).substr(0, 5) + "]").c_str() : ""),
                s1_sub, s2_sub, max_xi_sub
            );
            std::fflush(stdout);
        }
        if (p == 7) run_simulated_annealing(p, 600);
        if (p == 11) run_simulated_annealing(p, 400);
        if (p == 13) run_simulated_annealing(p, 150);
    }
    return 0;
}
