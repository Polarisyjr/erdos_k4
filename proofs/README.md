# Proofs & Lemmas

## 当前阅读入口

一般四维线族的后续证明稿，尚待独立复核。

- [二次锥上六个方向对的联合计数](conlon_cone_six_pairs.md)在特征二将任意偏移的高保留率门槛降到 $2/3$。在奇特征下，需要高度平均后的共同非零频率质量趋零。仍未覆盖小保留率。
- [二次锥的相交算子和方差](conlon_cone_mixing.md)在所有特征下把两行碰撞压至 $O_\eta(q^5)$，得到各类均值零空间的 $O_\eta(q^{15/8})$ 谱界。§6 给出逐对相关的均方主项。[核查脚本](../experiments/verify_cone_mixing.py)检验坐标、迹、方差投影和六对不等式。
- [全部素数幂的光滑二次面切超平面上界](conlon_smooth_tangent_all_fields.md)给出 $o(q^4)$ 的候选证明，允许任意偏移与删线。新增[平面内大记录](conlon_tangent_plane_records.md)处理特征二的极线退化，[平方阶子域模型](conlon_square_subgeometry.md)用三次分对处理分裂面。尚未覆盖一般宿主。
- [逐片任选圆锥曲线的切线平移](conlon_free_tangent_slices.md)将正比例覆盖归约到同一个二次锥上任意偏移的情形，依赖上述光滑面证明。
- [反射增长与方向集中](conlon_reflection_growth.md)给出任意素数幂下的反射平均界。[素域及部分扩域的光滑切超平面上界](conlon_prime_tangent.md)给出更强的 $O(q^{4-c})$ 候选证明，§8 覆盖奇特征非平方阶域以及奇特征椭圆面。
- [跨三维截面的曲面与相交对](conlon_slice_surface_transfer.md)给出逐片任选曲面时的相交对主项下界。§5 的完整相交图负特征空间估计无需曲面假设，§6 说明与一般猜想的缺口。
- [容器与极值问题的逻辑关系](../notes/conlon_container_scope.md)说明与猜想等价的过饱和量级和当前的缺口。
- [截面外预测](conlon_external_slices.md)允许逐线删去所指定截面的内部样本。§3 给出一般线族加权相交矩阵的上界。
- [无标记稀抽样覆盖](conlon_thin_closure.md)将所需样本数降到 $O_\eta(q^{8/3}(\log q)^{1/3})$，并给出同一筛选规则的独立抽样下限。
- [有限中心预测](conlon_center_prediction.md)用不超过上述规模的样本，在样本没用过的中心上各列出 $O_\eta(q)$ 条候选线。若各中心独立选取，允许同一中心内任意相关，则边际保留率 $o(1)$ 的宿主以高概率满足 $M=o(q^4)$。

- [闭合四边形的例外线和小样本覆盖](conlon_closure_containers.md)独立于扩域方法。固定 $\eta>0$，由 $O_\eta(q^3\log q)$ 条带标记样本线恢复一个大小 $O_\eta(q^4)$ 的集合，覆盖除至多 $\eta q^4$ 条外的原线。
- [四元多项式反集中](conlon_secant_four_coordinates.md)用两次随机投影排除任意低次超曲面上的正比例聚集。
- [有向边差的二阶矩](conlon_secant_edge_differences.md)和[全部编号的加性能量](conlon_secant_full_energy.md)分别给出 $O(q^6)$ 和 $O(q^8)$。
- [两步路的稠密记录](conlon_secant_paths.md)给出没有重复端点差的一大批真实路径。
- [秩一矩阵和的相对计数](conlon_secant_formal_sums.md)推出大多数保留路径有正比例的形式分解。
- [方向差谱](conlon_secant_star_spectrum.md)和[固定两端的候选横截线](conlon_secant_real_connectors.md)给出另一条推导。对 $\gg q^8$ 个已有路径的端点对，各有 $\gg q^2$ 条环境直线能同时实现两段活跃差。仍缺原族选中其中一条的证明。

- [一般线族的精确平面计数](conlon_exact_plane_loss.md)。次项从 $3q^3$ 降至 $\tfrac52 q^3$，另给出大线束不能饱和的估计。主项未改进。
- [二次扩域上的保方向割线](conlon_extension_secants.md)。一般正密度反例给出稠密单射，割线图必须避开相邻异色四环。§5 的存在性尚未证明。

- [P2 自审及 P3 路线](../notes/conlon_p2_review_and_p3.md)。大特征长稿的关键推导与小特征缺口。
- [扩域 LS2 反例与同一折点的相容性](conlon_ls2_frobenius_and_turns.md)。构造满独立集，再利用不同入射线读同一张星表排除这种模板在整体占正比例。
- [加权三方向插值](conlon_weighted_star_agreement.md)。证明 11a 的稳健刚性 (R)，并保留任意真实子族的权重。
- [奇特征的 $a^{p^j+1}$ 加横向项](conlon_frobenius_plus_one.md)。补充候选证明，纯幂情形仍缺。

- [固定次数且特征大于次数的斜率场](conlon_bounded_degree_large_characteristic.md)。候选定理，待独立审查。对 $p>D$，总次数至多 $D$ 的全部斜率场满足 $M\ll_D q^{4-1/20}$。§7 另含部分小特征，§8 列出复核重点。

- [特征大于三的全部三次场](conlon_cubic_walks.md)。证明稿，待独立复核。用四步和五步路的常数域检验，得到一般三次 $M\ll q^{4-1/20}$、二元三次 $M\ll q^{4-1/12}$。§6 给出复核入口。

- [一般端点的路数与全二次场](conlon_generic_walk_quadratics.md)。P1 及所有总次数至多二的斜率场。证明稿给出奇特征 $O(q^{4-1/12})$、特征二 $O(q^{4-1/20})$，绕过八阶迹的非支配分量，待独立复核。
- [单片归约与高次子类](conlon_one_slice_high_degree.md)。使用 C 的引理 T。对某个允许方向恰为二次且横向 $e$ 导数不恒为零时得到同样的线数指数。§5 说明一般高次星的部分进展及缺口。
- [C 复核和半密度反例](conlon_c_review_half.md)。单层 LS 在所有奇数域上失败。LS2 的扩域反例见上方新稿。

- [A、B 复核及奇特征全二次场候选证明](conlon_ab_review_odd_quadratics.md)。新增 §5 的二步球面论证和 §6 的删点修正，目标为所有奇特征、总次数至多二的 $M(\mathcal F_\alpha)\ll q^{4-1/32}$。新增部分待独立复核。

- [第十二轮 · 二次斜率场与三步路](conlon_quadratic_slice_test.md)。对奇特征 $Aa^2+Bab+Cb^2+He+La+Mb+N$ 给出 $O(q^{4-1/24})$ 的候选证明。核心例子是 $a^2+e$，见 §§4–7。一般斜率场仍未解决。
- [第十二轮 · 一般线族的计数](conlon_packing_containers.md)。无四边形族总数的候选上界 $2^{O(q^4)}$，以及随机候选线和随机斜率表下的幂次节省。一般极值问题仍未解决。

- [原图上的单片负二次型](conlon_single_slice_spectrum.md)。对一般反例，正比例三维片各自有一个零均值向量，在完整简单图上的 Rayleigh 商至多 $-c_\delta q^2$。允许对片内点度偏差作相对二范数 $O(q^{-1/100})$ 的调整。

- [平行切片上的负二次型](conlon_parallel_slice_spectrum.md)。一般反例要求正比例的平行片对都有同一组末线产生的零均值负二次型。本稿 §7 的单片版本另有条件，见上方的加强稿。

- [固定简单图上的切片负相关](conlon_simple_slice_graph.md)。可固定三组方向互斥的线和一张稠密简单图。正比例三维片的诱导子图都须在另两组的点度偏差之间产生 $\Omega_\delta(q^5)$ 的负相关。固定图版本见 §8，仍未排除这种相关。

- [三维切片检测终点重合](conlon_slice_covariance.md)。若有正密度反例，去掉过大的平行类后，至少常数比例的三维片各有 $\Omega_\delta(q^5)$ 的平方和亏损。尚未排除这种亏损。

- [一般反例的径向投影](conlon_radial_closure.md)。对正比例起点，任取足够多个非零倍率，其中两个不同倍率之比会给出大量红蓝路径匹配。四条边的方向已限制在三维。仍缺倍率恰为 $1$ 的匹配。

- [一般反例的终点投影](conlon_endpoint_projection.md)。每个起点可以独立选终点的三维线性投影。存在一个染色使所有这些方案都产生 $\Omega_\delta(q^9)$ 个正反向投影匹配。尚缺原空间的精确闭合。

- [素域上排除任意横截折点超平面](conlon_semilinear_centers.md) · [扩域中的切片](conlon_semilinear_slices.md)。新候选证明把一般域上的横截超平面集中归约到非平凡域自同构。素域上尚需处理其他类型的集中和折点分散。

- [任意折点超平面的必要条件](conlon_arbitrary_center_hyperplanes.md)。若每个端点差方向任取一个超平面就能覆盖正比例好点记录，则其中经过同一射影点的一批仍能覆盖正比例。公共点可能在无穷远处。

- [折点超平面与任意偏移](conlon_transverse_centers.md) · [秩二的相交图](conlon_bilinear_rank_two.md)。若每个端点差方向 $v$ 用 $B(v,P)=b(v)$ 选折点，$B$ 固定且非交替，$B(v,\cdot)\ne0$，则无论如何选偏移，至多覆盖 $O_C(q^{7-1/128})$ 条好点记录。这里的方向是路径端点差，原线方向的任意偏移问题仍未解决。

- [谱方法的反向检验](conlon_spectral_obstruction.md) · [四维 Fourier 绝对三次和](conlon_full_fourier_tail.md)。全族平行线对数为 $O(q^6)$，完整 Fourier 基下至少需要 $\Omega(q^6)$ 个负相关矩阵元，含重复项。一个有 $\asymp q^8$ 个四边形的显式例子也能通过三次和检验。在保留真实大谱而替换三步路径矩阵时，逐线负相关同样可以成立。后续需利用真实路径的生成条件。

- [方向分块与投影方差](conlon_direction_blocks.md) · [逐条原线上的谱限制](conlon_linewise_residual.md)。后者允许先固定余项，再选正比例子族及各线上的稠密点集。

- [排除秩一频率的联合负贡献](conlon_rank_one_closing.md)对原闭合分布给出单侧界。[谱分解后的频率数量下界](conlon_closing_residual.md)针对带符号的余项。

- [C2 v1 的任意删线界](conlon_c2_v1_pairs.md)用斜率差分组及三次对合乘积。[新稿的适用范围](../notes/conlon_new_routes.md)。

- [三条线的闭合参数](conlon_closing_spectrum.md)使用完整能量和固定端点差界，单独扣除三角形造成的退化。

- [完整加性能量](conlon_chart_energy.md)通过异面线对的位移和二维商空间，绕过早期能量传递中的对角项。

- [随机坐标与相交差方差](conlon_chart_variance.md)不假设反例属于任何特定宿主。

- [任意法向量的共同点逆定理](conlon_a1_common_point.md)。§2 是任意单射的投影引理，§8 给出共同点数与坏直线数的关系。

- [小保留率的频率分散定理](conlon_tangent_sparse_fourier.md)使用[双反射](conlon_tangent_reflections.md)和[四次迹](conlon_tangent_fourth_trace.md)，继续[跨记录负谱问题](conlon_tangent_records.md)。

- [第五轮进展与核查](../notes/conlon_round5.md)。光滑面先读[双反射](conlon_tangent_reflections.md)，再读[四次迹稿 §7](conlon_tangent_fourth_trace.md)。另有[满秩双线性型](conlon_bilinear_full_rank.md)、[三维交换群与线性偏移](conlon_bilinear_linear_offset.md)、[小保留率的矩阵判据](conlon_bilinear_conflict.md)。

- [跨片选线的实秩与核范数下界](conlon_shared_labels.md)引入与 Plücker 次数不同的限制。[方法来源和未解决部分](../notes/conlon_apmf_transfer.md)。

- [第四轮进展和证明依赖](../notes/conlon_round4.md)。独立阅读可从[特征二锥加权四次式](conlon_cone_quartic.md)开始。其余三稿分别处理[秩 4 交替型](conlon_a1_round4.md)、[跨片分量判别](conlon_b_round4.md)和[最优覆盖率](conlon_discrete_round4.md)。

- [第三轮四条路线](../notes/conlon_round3.md)给出第三轮适用范围。可先读[二次锥四行计数](conlon_cone_quadratic.md)，再读[有界次数模型跨片归约](conlon_b1_round3.md)。

- [第二轮五项进展](../notes/conlon_round2.md)汇总新稿、证明依赖、两类待排模型及小域测试。原切片稿 §6 的问题已由[双铺展反例](conlon_sparse_progress.md)否定。[跨片稿](conlon_klein_slices.md)处理了此类反例在四维中的重合量。

- [逐稿审查、来源和勘误](../notes/conlon_audit.md)标明 Astra 主线、Gemini 的 Plücker 汇总及其他补充稿的适用范围。
- [四维大 O 与三维上界](conlon_path_bounds.md)给出对旧 IV.3(2) 的修正。
- [原版 B3 的局部反例](conlon_b3_local.md)给出准确的逐线计数和跨片二次曲面归约。
- [四维正密度切片归约](conlon_slice_reduction.md)列出局部集中、平行类和跨片相容性三个待查环节。
- [二次斜率与双任意截距函数](conlon_quadratic_two_offsets.md)扩展 Gemini 的定理 2.2。
- [跨片模型重合量上界](conlon_b3_many_slices.md)给出任意逐片射影变换下的候选幂次改进。
- [任意偏移的切超平面模型](conlon_tangent_dense.md)给出高保留率方向数的候选上界。

## 旧版归档

下列 Status 和作者标签来自旧索引，保留作版本对照。请勿据此将有限实验当作一般定理的证明。

Working directory for formal proof drafts, reductions, and barrier analyses for Erdős's girth conjecture ($k=4$) and Conlon's Conjecture 1.

## Route A Archive (Conlon's Conjecture 1)

| Version | File | Main Result / Contribution | Status |
| :--- | :--- | :--- | :--- |
| **v1** | [routeA_v1_standard_host.md](../proofs/routeA_v1_standard_host.md) | Two-layer spectral mixing on standard host $(x, b+mx, z_0+m^2x, w_0+bx)$: $O(q^{15/4})$ (odd char), $O(q^{7/2})$ (char 2); plus early direction/symplectic/Sidon notes | Draft (host-specific) |
| **v2** | [routeA_v2_mb_host.md](../proofs/routeA_v2_mb_host.md) | Abelian group Fourier + Weil / Artin–Schreier double cover on $(x, b+mx, z_0+m^2x, w_0+mbx)$: $O(q^{31/8})$ for all char; unifies $(1,m,m^2,(\alpha m+\beta)b+h(m))$ | Draft (host-specific) |
| **v3** | [routeA_v3_latin_reduction.md](../proofs/routeA_v3_latin_reduction.md) | **General reduction** (no host assumption): Plane Lemma, exact 2-path collision formula ($I \le q^6, M \le 2q^4$), heavy-direction pruning, and equivalence $M(q) = o(q^4) \iff N(q) = o(q^4)$ for partial Latin squares in $V^3$ | Draft (general) |
| **v4** | [routeA_v4_diffset_barriers.md](../proofs/routeA_v4_diffset_barriers.md) | Unconditional additive energy $\mathcal{E}(S) \le 6q^{11}$, difference expansion $|S-S| \ge M^4/(6q^{11})$, coset bound $O(q^{7/2})$, plus barrier showing multiplicity/energy bounds alone do not suffice | Draft (general + barrier) |
| **v5** | [routeA_v5_multicoord_obstruction.md](../proofs/routeA_v5_multicoord_obstruction.md) | Sharp single-coordinate barrier (density $\ge 1/3$ partial Latin square with zero repeated-time $C_4$s in $x$, yet $\Theta(q^8)$ 4-distinct-time $C_4$s); exact equivalence to simultaneous star-structure across $9q+1$ linear time functionals | Draft (barrier + reformulation) |
| **v6 (User)** | [routeA_v6_cross_coord_second_moment.md](../proofs/routeA_v6_cross_coord_second_moment.md) | Projective $\mathrm{PG}(3,q)$ second-moment visibility bound: if $F \ge c q^8$ and $B \le C q^{11}$, all but $O(q)$ linear time kernels see $\Omega(\mu)$ quadrilaterals (matching $\Omega(q)$ invisible kernels on v5 interval slopes) | Audited + archived |
| **v7 (User)** | [routeA_v7_projection_kernel_bounds.md](../proofs/routeA_v7_projection_kernel_bounds.md) | Projection-image bounds ($N_D$): Three-Kernel Loomis–Whitney bound $M \ll q^{7/2} + q^2\sum\sqrt{N_i} + q^{3/2}(N_1N_2N_3)^{1/4}$ (rules out 3 independent kernels $< c_\delta q^{10/3}$); Single-Kernel bound; Two-Kernel equivalence to arbitrary-function host $\mathcal{H}_{F,G}$; unconditional $\sum b_D^2 = O(q^{11})$ | Audited + archived |
| **v8 (User)** | [routeA_v8_plane_concentration_low_degree.md](../proofs/routeA_v8_plane_concentration_low_degree.md) | Small average projection loss $\Delta = o(q^{7/2}) \implies$ flag concentration $X \in L \subset \Pi_X \subset H_L$; hyperplane extraction with injective $\Pi_X, H_L$; **PDE + char-$p$ Frobenius proof** ruling out ALL degree-$o(q)$ rational 2-plane fields $A(X)=P(X)/Q(X)$ at positive density | Audited + archived |
| **v9 (User)** | [routeA_v9_prime_field_arbitrary_plane.md](../proofs/routeA_v9_prime_field_arbitrary_plane.md) | **Prime-field Flag Graph Theorem** ($O(p^{24/5})$) & unconditional Plane Concentration bound $\sum_X |\{L: X\in L\subset\Pi_X\}| \ll p^{5-1/80}$ with NO degree assumption on $\Pi_X$ | Audited + archived |
| **v10 (User)** | [routeA_v10_general_plane_concentration.md](../proofs/routeA_v10_general_plane_concentration.md) | **General Prime-Power Flag Graph Theorem ($O(q^{4.99})$) & Plane Concentration Bound ($O(q^{5-1/1600})$):** Completely eliminates Region III (all local 2-plane concentrations, zero degree assumption, all $q=p^k$) via 3-point Frobenius homography extraction ($[h]^a = M_X[w], t^b = N_L(s)$) and $ab \le q$ / $ab > q$ polynomial elimination | Audited + archived |
| **Small Targets** | [small_target_f3_bound.md](../proofs/small_target_f3_bound.md) | **New self-contained proof in $\mathbb{F}_q^3$:** $M_3(q) \le (2^{3/4}+o(1))q^{9/4}$ (no $C_4$), $M_3^{\mathrm{g10}}(q) \le 2.618 q^2$ (no $C_3,C_4$), explicit lower bound $2q^2+q$ (star + regular spread), plus $\mathbb{F}_q^4$ Sidon-v1 lower bound $(1-o(1))q^{7/2}$ and small-$q$ diagnostics | Complete + verified |
| **v6 (New)** | [routeA_v6_twin_barriers_and_skew_corners.md](../proofs/routeA_v6_twin_barriers_and_skew_corners.md) | **Main $o(q^4)$ Engine & Twin-Barrier Theorem:** Universal zero-degeneracy trace identity ($\Lambda_{\mathrm{total}}(S)=0$), Monster A full linear Latin square ($\Lambda_{\mathrm{distinct}}\equiv 0$, killed by $\|\widehat{1_S}\|_{\ell^4}^4 \le 6q^{-7}$) vs Monster B quadratic v5 ($\Lambda_{\mathrm{rep}}\equiv 0$), exact skew-corner Fourier decomposition $F_1, F_2$ removing $K^6$ diagonal sparsity | Complete + verified |
| **v7 (New)** | [routeA_v7_plucker_and_projective_hosts.md](../proofs/routeA_v7_plucker_and_projective_hosts.md) | **Plücker Congruences, Full $\mathrm{PGL}_5(\mathbb{F}_q)$ Projective Invariance & Algebraic Dichotomy:** Sharp $(1+o(1))q^{7/2}$ bound for ALL Plücker linear congruences $\mathrm{Gr}(2,5)\cap H_1 \cap H_2$ in ALL characteristics (verified 612/612); log-free $O(q^{15/4}) / O(q^{7/2}) / O(q^{31/8})$ for ALL $\mathrm{PGL}_5(\mathbb{F}_q)$ projective images of v1 & v2 unified hosts; birational vs non-birational 2-path dichotomy for 4D varieties + curved Monster A verification | Complete + verified |

## Route B Archive (Dispersed Directions, Projection Loss & Cross-Center Coupling)

| Version | File | Main Result / Contribution | Status |
| :--- | :--- | :--- | :--- |
| **B v1 (User)** | [routeB_v1_dispersed_projection_loss.md](../proofs/routeB_v1_dispersed_projection_loss.md) | **Projection Loss & Fiber 2-Path Endpoints under Dispersed Directions (B):** Under (B) (automatic from Route A v10), proves unconditional lower bounds $\Delta_P = M - N_P \gg q^{4-\alpha}$ and $\gg q^3$ fibers each with $\gg q^2$ unique 2-path endpoint pairs for: (i) all $q=p^k$ finite centers ($\alpha=1/2$, $O(q^3)$ exceptions) + positive fraction of directions; (ii) prime fields $q=p$ directions ($\alpha=3/7$, $\Delta_D \gg p^{25/7}$, $O(p^{20/7})$ exceptions, via Stevens–de Zeeuw); (iii) all $q=p^k$ under hyperplane-dispersed strengthened (B) ($\alpha=1/3$, $\Delta_D \gg q^{11/3}$, $O(q^{8/3})$ exceptions) | Audited + archived |
| **B v2 (User)** | [routeB_v2_cross_projection_and_3d_slices.md](../proofs/routeB_v2_cross_projection_and_3d_slices.md) | **Cross-Projection Line Coincidences & 3D Slice Direction/Path Restrictions:** (1) Unconditionally (no v10 needed), for all $q(q^3+q^2+q+1)$ affine 3-hyperplanes $H$ except $O(q^{4-1/40})$, every direction line $\ell \subset \mathrm{PG}(3,q)$ covers $< q^{2-1/40}$ lines in $H$ (via char-$p$ polynomial rich-line bound $r \ll sB/t^2$); (2) Under (B) (automatic from v10), extracts $\mathcal{S} \subset \mathcal{L}$ ($|\mathcal{S}| \gg q^4$) such that almost every 3-slice $H$ has $\gg q^2$ lines $L \in \mathcal{S}_H$ each reaching $\gg q^2$ skew lines $N \in \mathcal{S}_H$ via a **globally unique** transversal in $\mathcal{L}$, ruling out bilinear dual-ruling 3D models $(a,t,at+b) \cup (s,c,\lambda cs+d)$ across slices | Audited + archived |
| **B v2+ (New)** | [routeB_v2_audit_and_twisted_cubic_barrier.md](../proofs/routeB_v2_audit_and_twisted_cubic_barrier.md) | **Full $\mathrm{PGL}_4$ Exclusion, Twisted Cubic 3D Barrier $\mathcal{T}_q$, & Route B v3 Dichotomy:** (1) Closes B v2 §6's $\mathrm{PGL}_4(\mathbb{F}_q)$ projective loophole for $\mathcal{B}_q$ via $\mathbb{F}_q^+$ Fourier positivity + Vinh ($\ge \epsilon_1^2\epsilon_2^2 q^4 - O(q^{7/2})$ finite $C_4$'s); (2) Resolves B v2 §6's open 3D question **in the negative** via the explicit **Twisted Cubic Osculating-Tangent family** $\mathcal{T}_q = \{(x,ax+b,a^2x+2ab-a^3)\}$ ($q^2$ lines, girth $\ge 10$, $C_3=C_4=0$, $\deg \le 3$, $m_\Pi=2$, $q(q-1)^2(q-2)$ unique-transversal skew pairs, $\le 2q$ lines per direction line); (3) Proves log-free 4D parallel-energy dichotomy splitting Route B v3 into Regime I ($O(q^2)$ 2D direction surface, obstructed by 2D Householder rotations) vs Regime II ($P_H = o(q^3)$, eliminating $\mathcal{T}_q$ and ALL bounded-degree direction curves) | Complete + verified |
| **A+B Synth (New)** | [routeAB_region2_and_region4_synthesis.md](../proofs/routeAB_region2_and_region4_synthesis.md) | **Region II ($\mathcal{H}_{F,G}$) & Region IV Dual-Line Advances:** (II.1) Omnidirectional surface bound $M \le \tau q^4 + C_0(q^{7/2}+q^3\Pi_{\min}^{1/2}+q^{7/2}\Pi_{\min}^{1/4})$ killing all conical/dependent/sub-quadratic $(F,G)$ with zero degree assumption + strict-injectivity extraction ($B=1$); (II.2) Exact 3D secant-slope identity $\frac{1}{t}\vec{\Delta} = \frac{\vec{A}_u(s)-\vec{A}_v(r)}{s-r}$ & Bézout degree $\ge 2$ theorem; (II.3) 3D slice reduction of arbitrary $\mathcal{H}_{F,G}$ to 1D abelian $\mathbb{F}_q^+$-gain graphs $d_2-d_1=\Phi_F(P_1,P_2)$ (eliminating $G(m,b)$ and $\mathcal{T}_q$'s $-1$ reflection); (IV.1) Exact Fourier-to-position cross-parallelism positivity identity $\mathcal{P}_2^{\mathrm{full}} \ge 0$; (IV.2) Exact 6D Mean-Zero Rank-1 Radon-Slice formula & approximate Boolean convolution idempotence of $F_{\mathrm{all}}$; (IV.3) Exact 3D dual point-line skew-walk identity & $C_4$-free cancellation of $P_H$ | Complete + verified |
| **Region II $b^2$ & $m^3$ (New)** | [routeA_region2_nonlinear_b2_and_cubic_hosts.md](../proofs/routeA_region2_nonlinear_b2_and_cubic_hosts.md) | **Nonlinear-Intercept Quadratic Hosts ($\mathcal{H}_{m^2, b^2}$) & Cubic Hosts ($\mathcal{H}_{m^3, b}$):** (1) Sharp $M \le q^{7/2} + \frac{1}{2}q^3$ bound for ALL additive/Frobenius two-kernel hosts in char $p$ (closing $\mathcal{H}_{m^2,b^2}, \mathcal{H}_{b^2+\beta m^2,b}$ in char 2 and $\mathcal{H}_{m^3,b}$ in char 3); (2) Complete $O(q^{31/8})$ proof for $\mathcal{H}_{m^2, b^2}$ and its 7-parameter $\mathrm{AGL}_4$ family in all odd char via conserved wedge invariant $\kappa = \frac{2y-u(m_1+m_2)}{m_2-m_1}$ + 1D Weil on genus-0 common-neighbor conic, plus universal quadratic secant law & conserved invariants on $\mathcal{H}_{mb,b}, \mathcal{H}_{b^2+\beta m^2,b}$; (3) **First unconditional polynomial saving $M = O(q^{47/12})$ on a cubic two-kernel host $\mathcal{H}_{m^3, b}$** (all odd $q = p^k$) via universal $v$-slice Gauss cancellation $\|M_\chi\|_{\mathrm{op}} = O_D(q^{7/4})$ ($\chi \ne 0$, arbitrary $\deg f = D$) + 1D Hasse–Weil on 3-walk curve $\mathcal{X}_{P,\tilde{P}}$ certified geometrically irreducible for all $p \ge 5$ by exact integer minor & resultant GCDs | Complete + verified |
| **Routes 1 & 2 Gates (New)** | [route1_and_route2_degree_free_and_klein_advances.md](../proofs/route1_and_route2_degree_free_and_klein_advances.md) | **Route 1 (3D Dispersed Klein-Quadric Gate) & Route 2 (Degree-Free $\mathcal{H}_{F,G}$ Gate):** (B.0) Sharp $P_H=0, I_H=\Theta(q^3)$ star obstruction; (B.1) **Klein-Quadric / Del Pezzo Impossibility Theorem (all char $p \ge 2$, incl. Frobenius congruences):** proves no polynomial $P_H=0$ congruence with $W_2^{\mathrm{skew}}>0$ can have unique transversals ($\Delta_{\mathrm{eff}} \ge 2$); (B.2) Exact 3D Klein-cone Fourier excess & planar multiplicity identities; (A.1) **First 100% degree-free bound $O(q^{15/4})$ for $\mathcal{H}_{\alpha m^2+\beta m+\gamma, g(b)}$ over $\mathbb{F}_{2^r}$ with arbitrary unknown function $g$**; (A.2) Rónyai–Szőnyi planar-function rigidity on $\mathcal{H}_{f(m),g(b)}$; (A.3) Unitary $\mathbb{F}_q^2$-gain block diagonalization & unconditional $O(q^{13/4})$ level-set cap for arbitrary $\mathcal{H}_{F,G}$ | Complete + verified |
| **Route 1 Rescue & Separable (New)** | [route1_3d_counterexample_4d_rescue_and_separable_bounds.md](../proofs/route1_3d_counterexample_4d_rescue_and_separable_bounds.md) | **Half-Star/Spread 3D Counterexample, Unconditional 4D Sublinear-Degree Rescue, & Separable Bounds:** (1.1) Explicit Half-Star $+$ Half-Regular-Spread family $\mathcal{L}_{\mathrm{HS}}$ ($P_H=0, C_4=0, W_2^{\mathrm{skew}}\asymp q^5, W_2^{\mathrm{skew,uniq}}\asymp q^4$) disproving unrestricted 3D Gate B + Baer subplane $\sqrt{q}+1$ barrier; (1.2) **Unconditional 4D Cross-Slice Rescue** via Route A v10 + Corrádi projective-plane bound proving sublinear midpoint degree $d_{\mathcal{S}_H}(X) = O_\delta(q^{1-1/3200}) = o(q)$ ($O_\delta(p^{1-1/160})$ prime $p$) alongside $d_{L,H} \asymp_\delta q$ on $(1-o(1))q^4$ slices; (1.3) **Complete all-char degree-free $O(q^{8/5})/O(q^{5/3})$ bound ($W_2^{\mathrm{skew}}=O(q^{10/3})=o(q^4)$) for separable 3D congruences $\mathcal{L}_{f,g}(\Omega)$**; (1.4–1.5) Full $\mathrm{PGL}_4(\mathbb{F}_q)$ exclusion of $\mathcal{T}_q$, sharp $\Delta \ge 4$ Klein minimal degree, & $\mathbb{F}_{25}$ resolution of `Hit1`; (1.6–1.7) $M_2(\mathbb{F}_q)$ idempotent/cubic-Fourier law, universal $\operatorname{Tr}(A_H^4)$ planar-clique identity, & Rudnev/dual-flag obstructions | Complete + verified |
| **Route 2 All-Char & Bivariate (New)** | [route2_all_char_quadratic_partner_and_arbitrary_bivariate_hosts.md](../proofs/route2_all_char_quadratic_partner_and_arbitrary_bivariate_hosts.md) | **Complete All-Char $\mathcal{H}_{\alpha m^2+\beta m+\gamma, g(b)}$ Solution, Additive-Slope Bivariate Hosts, & Arbitrary $(f,g)$ Classification:** (2.1) Sharp $|E_{y_g}| \le 5q^3$ level-set cap & $|E| \le 5|\operatorname{Im}(g)|q^3$ for arbitrary $\mathcal{H}_{f(m),g(b)}$; (2.2) **Complete all-char degree-free $O(q^{31/8})$ ($p \ge 3$) / $O(q^{15/4})$ ($p=2$) solution of $\mathcal{H}_{\alpha m^2+\beta m+\gamma, g(b)}$ and its 7-parameter $\mathrm{AGL}_4$ orbit** for arbitrary unknown $g : \mathbb{F}_q \to \mathbb{F}_q$; (2.3) Char-2 $O(q^{31/8})$ bound for $\mathcal{H}_{g(m), \alpha b^2+\beta b+\gamma}$ (arbitrary $g$); (2.4) **All-char $O(p^{d/2}q^{15/4})$ bound for bivariate $\mathcal{H}_{A_1(m)+g_1(b), A_2(m)+g_2(b)}$** (additive Frobenius $A_j$ + two simultaneous arbitrary unknown $g_1,g_2$) & oblique/reciprocal $\mathrm{AGL}_4$ orbits; (2.5–2.6) Exhaustive $g$-independent Family I ($E_+(\Gamma_f)-(2q^2-q)$) & Family II classification (covering all DO & Coulter–Matthews planar polynomials) + $(\frac{1}{2}-o(1))p^4$ Half-Domain Barrier on $\mathcal{H}_{m^3,g(b)}$; (2.7–2.9) Bivariate $G_{b_1,b_2}$ zero-degeneracy equivalence, Block-Schur bounds, & $\mathbb{F}_{p^2}$ subfield / single-pair interval barriers | Complete + verified |
