# Erdős Girth Conjecture ($k = 4$) & Conlon's Conjecture

## 当前主线 · Conlon 猜想 1

[主线步骤与核心缺口](notes/conlon_main_path.md) · [研究索引与勘误](notes/conlon_audit.md) · [原文第 3 页](https://arxiv.org/pdf/2011.11064#page=3) · [18 个验证脚本的输出](notes/checks/2026-12-16.txt)

**一般问题仍未解决。** 目标是所有素数幂上 $M_4(q)=o(q^4)$。四条不同线须交于四个互异有限点，允许三角形。[第二轮五项进展与完整归约](notes/conlon_round2.md) · [本轮核验输出](notes/checks/2026-12-16-round2.txt)

[原图上的单片负二次型](proofs/conlon_single_slice_spectrum.md)。对一般反例，正比例三维片各自有一个零均值向量，在完整简单图上的 Rayleigh 商至多 $-c_\delta q^2$。允许对片内点度偏差作相对二范数 $O(q^{-1/100})$ 的调整。

[平行切片上的负二次型](proofs/conlon_parallel_slice_spectrum.md)。一般反例要求正比例的平行片对都有同一组末线产生的零均值负二次型。本稿 §7 的单片版本另有条件，见上方的加强稿。

[固定简单图上的切片负相关](proofs/conlon_simple_slice_graph.md)。可固定三组方向互斥的线和一张稠密简单图。正比例三维片的诱导子图都须在另两组的点度偏差之间产生 $\Omega_\delta(q^5)$ 的负相关。固定图版本见 §8，仍未排除这种相关。

[三维切片检测终点重合](proofs/conlon_slice_covariance.md)。若有正密度反例，去掉过大的平行类后，至少常数比例的三维片各有 $\Omega_\delta(q^5)$ 的平方和亏损。尚未排除这种亏损。

[一般反例的径向投影](proofs/conlon_radial_closure.md)。对正比例起点，任取足够多个非零倍率，其中两个不同倍率之比会给出大量红蓝路径匹配。四条边的方向已限制在三维。仍缺倍率恰为 $1$ 的匹配。

[一般反例的终点投影](proofs/conlon_endpoint_projection.md)。每个起点可以独立选终点的三维线性投影。存在一个染色使所有这些方案都产生 $\Omega_\delta(q^9)$ 个正反向投影匹配。尚缺原空间的精确闭合。

[素域上排除任意横截折点超平面](proofs/conlon_semilinear_centers.md) · [扩域中的切片](proofs/conlon_semilinear_slices.md)。新候选证明把一般域上的横截超平面集中归约到非平凡域自同构。素域上尚需处理其他类型的集中和折点分散。

[任意折点超平面的必要条件](proofs/conlon_arbitrary_center_hyperplanes.md)。若每个端点差方向任取一个超平面就能覆盖正比例好点记录，则其中经过同一射影点的一批仍能覆盖正比例。公共点可能在无穷远处。

[折点超平面与任意偏移](proofs/conlon_transverse_centers.md) · [秩二的相交图](proofs/conlon_bilinear_rank_two.md)。若每个端点差方向 $v$ 用 $B(v,P)=b(v)$ 选折点，$B$ 固定且非交替，$B(v,\cdot)\ne0$，则无论如何选偏移，至多覆盖 $O_C(q^{7-1/128})$ 条好点记录。这里的方向是路径端点差，原线方向的任意偏移问题仍未解决。

[谱方法的反向检验](proofs/conlon_spectral_obstruction.md) · [四维 Fourier 绝对三次和](proofs/conlon_full_fourier_tail.md)。全族平行线对数为 $O(q^6)$，完整 Fourier 基下至少需要 $\Omega(q^6)$ 个负相关矩阵元，含重复项。一个有 $\asymp q^8$ 个四边形的显式例子也能通过三次和检验。在保留真实大谱而替换三步路径矩阵时，逐线负相关同样可以成立。后续需利用真实路径的生成条件。

[一般线族的方向分块](proofs/conlon_direction_blocks.md) · [同一个谱余项对各条原线的限制](proofs/conlon_linewise_residual.md) · [分块核验](notes/checks/2026-12-16-direction-blocks.txt) · [逐线核验](notes/checks/2026-12-16-linewise-residual.txt)。修订的三步路径要求四点互异，允许非相邻点处在同一时刻。固定 $\eta>0$ 后，同一个带符号余项必须在除 $\eta q^4$ 条例外线外每条线的任意 $\eta$ 比例点集上产生负二次型。任取至少 $2\eta q^4$ 条线并独立选点，都需要 $\Omega_\eta(q^2)$ 个投影方向贡献负相关。选整线时还需要 $\Omega_\eta(q^4)$ 个有序方向对。仍缺排除此类负相关的证明。

[一般四维线族的秩一频率](proofs/conlon_rank_one_closing.md) · [闭合线的谱分解](proofs/conlon_closing_residual.md) · [小域核验](notes/checks/2026-12-16-rank-one-closing.txt)。候选证明给出全部秩一频率的合计负贡献为 $o(1)$ 的单侧界。另对扣除大特征值项后的带符号余项，正密度反例要求至少 $\Omega_\delta(q^4)$ 个秩二频率产生负相关。

[new 稿件的复核与取舍](notes/conlon_new_routes.md) · [固定斜率差与对合混合](proofs/conlon_c2_v1_pairs.md)。对 C2 v1 横向平移模型及其特征二迹零推广，候选证明给出任意删线的 $O(q^{47/12})$。与 C2 v3 所处的仿射图表不同。

[三条线的闭合参数与大 Fourier 系数](proofs/conlon_closing_spectrum.md) · [含三角形退化的核验](notes/checks/2026-12-16-closing-spectrum.txt)。若有正密度反例，则频率系数按 $q^{-4}$ 归一化后，所有绝对值至少 $q^{-1/4}$ 的非零项合计至多贡献 $O_\delta(q^{-1/4})$。缺口在余下小项的联合抵消。

[一般四维线族的完整加性能量](proofs/conlon_chart_energy.md) · [小域检查](notes/checks/2026-12-16-chart-energy.txt)。随机第一坐标下，候选证明给出 $O(q^{10})$ 的平均能量，无须预删线。若有正密度反例，则多数坐标中参数差集必须占六维空间的正比例。

[任意方向的随机坐标方差](proofs/conlon_chart_variance.md) · [核验记录](notes/checks/2026-12-16-chart-variance.txt)。删去 $O(q^{4-1/20})$ 条线后，按坐标平均的相交差能量为 $O(q^8)$，该稿单独使用时仍有对角项。

[任意法向量的共同点逆定理](proofs/conlon_a1_common_point.md) · [有限域核验](notes/checks/2026-12-16-a1-common-point.txt)。每方向缺线 $O(q)$ 时，一批指定超平面必须经过同一个射影点。§8 另给出只依赖缺线较多的标签直线数的定量版。

[光滑面的小保留率与 Fourier 能量](proofs/conlon_tangent_sparse_fourier.md)。对固定正保留率，候选证明排除每方向能由少数频率逼近的模型，仍需处理频率分散的情形。

[第五轮结果和核查记录](notes/conlon_round5.md) · [光滑二次面的四次迹与四方向计数](proofs/conlon_tangent_fourth_trace.md)。任意偏移下，保留率至少 $40.1\%$ 的光滑切向方向数为 $O(q^{2-1/128})$。[非交替双线性型与线性偏移](proofs/conlon_bilinear_linear_offset.md)结合[秩二补充](proofs/conlon_bilinear_rank_two.md)对所有秩给出任意删线的 $O(q^{31/8})$。

[第三轮四项进展与剩余问题](notes/conlon_round3.md) · [第三轮验证输出](notes/checks/2026-12-16-round3.txt)

[第四轮总览与剩余缺口](notes/conlon_round4.md) · [第四轮验证输出](notes/checks/2026-12-16-round4.txt)

第四轮给出[特征二锥加权四次式](proofs/conlon_cone_quartic.md)的任意删线上界、[秩 4 交替型](proofs/conlon_a1_round4.md)的高保留率上界，以及[跨片分量判别](proofs/conlon_b_round4.md)和[逐片最优覆盖率](proofs/conlon_discrete_round4.md)两项归约。

[从有向全点对最大流借鉴的证明方法](notes/conlon_apmf_transfer.md) · [跨片选线的实秩下界](proofs/conlon_shared_labels.md) · [小域验证](notes/checks/2026-12-16-shared-labels.txt)

结合平面集中与有限中心的证明稿，仍需处理逐方向超平面和切片同时分散两类反例。下列新结果均待外部复核。

| 问题 | 当前结果 |
|---|---|
| [四行计数](proofs/conlon_cone_quadratic.md)与[两行障碍](proofs/conlon_a2_pair_barrier.md) | 二次锥上 $b=F(a,k)$ 总次数至多 2 的宿主在任意特征下至多 $(4q-3)q^2$ 条。两行检查本身允许正密度。 |
| [法向量逆定理](proofs/conlon_a1_round3.md)与[加性行](proofs/conlon_a2_round3.md) | 三方向比例集中强迫双线性结构。特征二锥上两类加性偏移得 $O_d(q^{31/8})$。 |
| [跨片曲面归约](proofs/conlon_b1_round3.md)与[重方向三阶矩](proofs/conlon_b2_round3.md) | 固定次数下排除一般点或一般平面至多一线的曲面。B2 分支可排除全部次数至多 5 的纯二维模型。 |
| [局部平面集中](proofs/conlon_plane_review.md) | 复核 Astra v10，提出 $O(q^{49/10})$ 的标记总数界。 |
| [大线束逆计数](proofs/conlon_heavy_progress.md)与[有限中心](proofs/conlon_centers.md) | $o(q^3)$ 个有限中心只能覆盖 $o(q^4)$ 条线。典型片删去少量线后最大有限点度可降至 $O(q^{49/50})$。 |
| [少平行对单片反例](proofs/conlon_sparse_progress.md)与[跨片排除](proofs/conlon_klein_slices.md) | 两个铺展可给出方向互异、点度至多 2 的反例。任意逐片 Plücker 三维线性截面的总重合量有候选幂次改进。 |
| [特征二逐行估计](proofs/conlon_cone_rows.md)与[一般偏移检验](proofs/conlon_tangent_cover.md) | 特征二锥上 $b=U(a)+V(a)\sqrt{k}+Ck$ 得到 $O(q^{15/4})$。任意偏移仅得必要条件及分组充分条件。 |
| [基本上界和三维切片](proofs/conlon_path_bounds.md) | $M_4(q)\le q^4+3q^3+O(q^2)$。修正线端点碰撞后得到 $M_3(q)=\Theta(q^2)$。 |
| [Astra B3 的局部目标能否成立？](proofs/conlon_b3_local.md) | 不能。显式三维族同时满足 B2 两条局部性质。逐线可达数已修正。 |
| [跨切片排除扭三次曲线模型](proofs/conlon_b3_many_slices.md) | 候选证明给出 $\sum_H r_{\rm proj}(H)\ll q^{6-\epsilon}$。允许每片分别选择射影像、任意删线，所有特征。尚缺三维逆定理。 |
| [任意偏移的二次曲面模型](proofs/conlon_tangent_dense.md) | 候选证明排除每方向保留率超过 $1/\sqrt2+\eta$ 的正密度构造。小保留率仍未排除。 |
| [还需要哪些四维信息？](proofs/conlon_slice_reduction.md) | §6 的单片小 $o$ 提议已有反例。分散分支在正比例切片上可将所用交点度压至 $O(\sqrt q)$，再区分大平行类与少平行对。 |

## 原项目说明与实验目录

以下为原项目记录。旧文档里的 Complete、verified、CLOSED 等状态以[本轮逐稿审查](notes/conlon_audit.md)为准。

Workspace for theoretical investigation and computational experiments on two tightly linked open problems in extremal graph theory and finite geometry.

## Problems

### 1. Erdős's Girth Conjecture ($k = 4$)
**Conjecture (Erdős, 1964):** For every integer $k \ge 1$ and sufficiently large $n$, there exists an $n$-vertex graph of girth at least $2k + 1$ (no cycle of length $\le 2k$) with $\Omega(n^{1 + 1/k})$ edges.

- **Known exact cases:** $k \in \{1, 2, 3, 5\}$ (using projective planes, generalized quadrangles, and generalized hexagons; girth $4, 6, 8, 12$ in the bipartite setting).
- **First open case ($k = 4$):** Girth $\ge 9$ (or bipartite girth $\ge 10$, avoiding $C_4, C_6, C_8$), asking for $\Omega(n^{5/4})$ edges.
- **Current bounds:**
  - Upper bound: $O(n^{5/4})$ (Moore bound / Bondy–Simonovits).
  - Best lower bound: $\Omega(n^{6/5})$ (already achieved by generalized hexagons of girth $12$, and matched at $k=4$ by Lazebnik–Ustimenko–Woldar).
  - Even the weaker problem $\operatorname{ex}(n, C_8) = \Omega(n^{5/4})$ remains open.

### 2. Conlon's Conjecture (Conlon, 2021)
From D. Conlon, *"Extremal numbers of cycles revisited"* (Amer. Math. Monthly 2021, [arXiv:2011.11064](https://arxiv.org/abs/2011.11064)):

**Conjecture 1 (Conlon):** The maximum number of affine lines in $\mathbb{F}_q^4$ containing no $C_4$ of lines — i.e., four distinct lines $\ell_1, \ell_2, \ell_3, \ell_4$ such that $\ell_i \cap \ell_{i+1} = \{p_i\}$ with $p_1, p_2, p_3, p_4$ distinct (indices mod 4) — is $o(q^4)$.

**Connection to $k=4$:**
- The bipartite point-line incidence graph $G(\mathbb{F}_q^4, \mathcal{L})$ has $q^4 + |\mathcal{L}|$ vertices and $q|\mathcal{L}|$ edges.
- It is automatically $C_4$-free; a $C_3$ of lines is a $C_6$ in $G$, and a $C_4$ of lines is a $C_8$ in $G$.
- Finding $|\mathcal{L}| = \Omega(q^4)$ with no $C_4$ of lines would give $\operatorname{ex}(n, C_8) = \Omega(n^{5/4})$; avoiding both $C_3$ and $C_4$ of lines would resolve Erdős's girth conjecture for $k=4$.
- Conversely, proving Conlon's Conjecture 1 rules out $\mathbb{F}_q^4$ point-line incidence constructions and supports the suspicion that $\operatorname{ex}(n, C_8) = o(n^{5/4})$.

## Directory Structure

- `notes/problem_landscape.md` — Mathematical background, why Wenger's construction fails at $k=4$, planar/3-space structure of $C_4$ of lines, and candidate proof / search directions.
- `notes/routeA_v6_o_q4_plan.md` — Strategic blueprint for the main $o(q^4)$ attack.
- `experiments/` — Computational & algebraic verification toolkit:
  - `lines_fq4.py`, `search_c4free.cpp` — Python & C++ `-O3` iterated local search and geometric diagnostics for $\mathbb{F}_q^3, \mathbb{F}_q^4$.
  - `verify_f3_theorem.py` — Verifies Small Target $\mathbb{F}_q^3$ pairwise disjointness & $\mathbb{F}_q^4$ Sidon-v1 construction.
  - `verify_conlon_v1.py`, `v6_fourier_probe.py`, `verify_conlon_v6.py` — Verifies v1 transfer identities, full-rank quadric Fourier bounds, Monster A, and v6 skew-corner Fourier formulas.
  - `test_curved_monsters.py`, `verify_conlon_v7.py` — Sparse $O(M q d^2)$ $C_4$ classifier on curved Monster A deformations, plus 612/612 verification of v7 Plücker linear congruences and $\mathrm{PGL}_5(\mathbb{F}_q)$ projective invariance.
  - `verify_conlon_B_v1.py`, `verify_conlon_B_v2.py` — Independent verification of Route B v1 & v2 variance identities, projection loss bounds, and 3D slice walk taxonomies.
  - `probe_3d_dispersed.cpp`, `verify_twisted_cubic_and_pgl4_barriers.py` — C++ `-O3` 3D slice scaling probe ($p \le 23$) and exact verification of $\mathrm{PGL}_4(\mathbb{F}_q)$ bilinear exclusion & the Twisted Cubic 3D barrier $\mathcal{T}_q$ (including extension field $\mathbb{F}_9^3$).
  - `verify_region2_and_region4_advances.py` — Exhaustive verification of Region II omnidirectional surface bounds ($B=1$), 3D secant-slope identity, 3D slice $\mathbb{F}_q^+$-gain-graph reduction, and Region IV cross-parallelism, 6D Mean-Zero Radon-Slice Boolean idempotence, and exact 3D dual point-line skew-walk identities.
  - `verify_nonlinear_b2_and_cubic_hosts.py` — Complete verification of additive Frobenius hosts ($\mathrm{GF}(4)$), nonlinear-intercept quadratic host $\mathcal{H}_{m^2, b^2}$ ($\kappa$-conservation, closed-form shifts, genus-0 conic, Hermitian spectrum), universal quadratic secant law, and cubic host $\mathcal{H}_{m^3, b}$ ($v$-slice Gauss cancellation, elliptic correspondence $A_0$, and all-prime exact Bareiss resultant/minor GCD certificates).
  - `verify_route1_and_route2_advances.py` — Complete verification of Route 1 Klein-quadric factorization on $\mathcal{T}_q$, exact 3D planar multiplicity & Klein-cone Fourier excess identities ($\mathbb{F}_5^3$), and Route 2 degree-free $O(q^{15/4})$ Kloosterman mixing for $\mathcal{H}_{m^2, g(b)}$ over $\mathrm{GF}(16)$ with random lookup table $g$, planar-collision $C_4$ transfers ($\mathbb{F}_7^4$), and unitary $\mathbb{F}_q^2$-gain block decomposition ($\mathbb{F}_5^4$).
  - `verify_degree_free_quadratic_arbitrary_hosts.py` — Complete prime & extension-field verification ($\mathbb{F}_5, \mathbb{F}_7, \mathbb{F}_{11}, \mathbb{F}_9, \mathbb{F}_8, \mathbb{F}_{16}$) of all-characteristic degree-free $O(q^{31/8})$ bounds for $\mathcal{H}_{\alpha m^2+\beta m+\gamma, g(b)}$ (arbitrary unknown $g : \mathbb{F}_q \to \mathbb{F}_q$) and char-2 $\mathcal{H}_{g(m), \alpha b^2+\beta b+\gamma}$ (arbitrary unknown slope kernel $g$).
  - `verify_route1_dispersed_and_4d_rescue.py` — Complete verification of the Half-Star $+$ Half-Regular-Spread 3D counterexample $\mathcal{L}_{\mathrm{HS}}$, Corrádi sublinear slice midpoint-degree cap & Baer subplane $\mathrm{PG}(2,\sqrt{q})$ barrier, degree-free $O(q^{8/5})/O(q^{5/3})$ bound on separable 3D congruences $\mathcal{L}_{f,g}(\Omega)$, full $\mathrm{PGL}_4(\mathbb{F}_q)$ exclusion of $\mathcal{T}_q$, `Hit1` over $\mathbb{F}_{25}$ ($C_4 = 31{,}125$), $M_2(\mathbb{F}_q)$ idempotent/cubic-Fourier law, and exact planar-clique $\operatorname{Tr}(A_H^4)$ formula.
  - `verify_route2_arbitrary_fg_and_bivariate.py` — Complete verification of all-characteristic bivariate $\mathcal{H}_{A_1(m)+g_1(b), A_2(m)+g_2(b)}$ spectral bounds ($\mathbb{F}_{16}, \mathbb{F}_9, \mathbb{F}_{27}, \mathbb{F}_{25}$), universal $g$-independent Family I ($E_+(\Gamma_f) - (2q^2-q)$) & Family II classification (incl. Dembowski–Ostrom on $\mathbb{F}_{27}$ & Coulter–Matthews $m^{14}$ on $\mathbb{F}_{243}$), Half-Domain $(\frac{1}{2}-o(1))p^4$ barrier on $\mathcal{H}_{m^3,g(b)}$, sharp $D \le q$ level-set cap, $\mathbb{F}_{p^2}$ subfield barrier, and bivariate $G_{b_1,b_2}$ unitary decomposition & single-pair $(\frac{1}{36}-o(1))p^4$ interval barrier.
- `proofs/` — Self-contained proof drafts, reductions, and theorems (see [proofs/README.md](proofs/README.md) for the complete Route A v1–v10, Route B v1–v2+, Region II/IV, & Small Targets index).
