# Conlon's Conjecture 1 ($M_4(q) = o(q^4)$) — 全局战局总表与双线成果对齐地图（校准修订版）

**更新日期：** 2026-12-16（已按双线交叉审读意见及第六轮 [conlon_round6_three_constraints.md](conlon_round6_three_constraints.md) 全面校准）  
**证据等级约定：**
- **已独立复核**：经独立逐行手工核对（目前仅 `v8–v10`，见 [v10_audit.md](../notes/v10_audit.md)）；
- **候选证明（待独立复核）**：已有完整数学推导与小域脚本核验，尚未经第三方逐行手工复核；
- **数值观察**：仅在小域（$q \le 37$）验证，不作为渐近定理依据。

---

## 一、全局总判（Executive Binary Status）

| 核心维度 | 当前精确状态 | 关键定量坐标 / 依据 |
| :--- | :---: | :--- |
| **原猜想一般结论**（所有素数幂 $q \to \infty$ 上 $M_4(q) = o(q^4)$） | **OPEN（未解决）** | 无条件上界仍为 $M_4(q) \le q^4 + 3q^3 + O(q^2)$（[conlon_path_bounds.md](conlon_path_bounds.md)）。 |
| **渐近下界与小域无 $C_4$ 已知值** | **渐近最佳 $\Omega(q^{7/2})$**<br>（Behrend 型 $q^{4-o(1)}$ 仍在探测） | 渐近下界：Sidon-抛物接触族给出 $(1 - o(1))q^{7/2}$（如平方域 $q = p^2$ 或素域 Sidon 集，见 [small_target_f3_bound.md](small_target_f3_bound.md)、[conlon_round6_three_constraints.md](conlon_round6_three_constraints.md) §3.4）。<br>小域精确值与搜索下界：**$M_4(2) = \operatorname{ex}(16, C_4) = 33$**（$\mathbb{F}_2^4$ 仿射线等价于 $K_{16}$ 的边，Clapham–Flockhart–Sheehan 1989；此前红队局部搜索仅到 `31`）；$q \in \{3,4,5,7,8,9,11\}$ 已知显式/搜索无 $C_4$ 下界为 `96, 272, 425, 1470, 2120, 3078, 8228`（[redteam_falsification_probe_and_char2_extremals.md](redteam_falsification_probe_and_char2_extremals.md)）。 |
| **小域 $M \ge q^4$ 零 $C_4$ 现象分类** | **仅 $q \in \{2, 3, 4\}$ 达到 $\ge q^4$，$q \ge 5$ 代数样板全线崩溃** | $q = 2$：$M_4(2) = 33 > 2^4 = 16$（$\mathbb{F}_2^4$ 共有 $120$ 条仿射线）；$q = 3$：接触二次型 $\mathcal{F}_{m^2+c^2} \subset \mathcal{K}_3$（`81 = 3^4`）与光滑椭圆二次面双曲偏移 $\mathcal{L}_{Q^-, a^2+ab}$（`81 = 3^4`）；$q = 4$：特征 2 接触型 $\mathcal{F}_{mb} \subset \mathcal{K}_4$（`256 = 4^4`）。三类代数模型在 $q \ge 5$ 时均爆炸出 $\Theta(q^8)$ 个 $C_4$。 |
| **全空间局部平面集中基石（Route A v10）** | **已独立逐行复核** | $\sum_X \max_{\Pi \ni X} d_\Pi(X) \ll q^{5 - 1/1600}$（[routeA_v10_general_plane_concentration.md](routeA_v10_general_plane_concentration.md)，经 [v10_audit.md](../notes/v10_audit.md) 逐行复核未发现实质缺口；[conlon_plane_review.md](conlon_plane_review.md) 的 $O(q^{49/10})$ 以 $M_3(q) = O(q^2)$ 为条件）。 |

---

## 二、表一：全局归约底座（对 $\mathbb{F}_q^4$ 任意无 $C_4$ 线族成立，零宿主假设）

| 编号 | 模块名称 | 定量结论 | 证据等级 | 代表文件 |
| :---: | :--- | :--- | :---: | :--- |
| **F1** | **基础折线碰撞与三维/二维界** | $2(q-1)^2 I - 6(q-2) T \le q^4(q^4-1) \implies M_4(q) \le q^4 + 3q^3 + O(q^2)$；三维 $2q^2 + q \le M_3(q) \le (2.47117 + o(1))q^2$；平面 $M_2(q) = q + 2$。 | 候选证明（局部已核） | [conlon_path_bounds.md](conlon_path_bounds.md), [redteam_falsification_probe_and_char2_extremals.md](redteam_falsification_probe_and_char2_extremals.md) |
| **F2** | **局部平面集中消除（v10）与有限中心界** | 零次数假设旗图界 $O(q^{4.99}) \implies \sum_X \max_{\Pi \ni X} d_\Pi(X) \ll q^{5 - 1/1600} = o(q^5)$；任意 $o(q^3)$ 个有限中心至多承载 $o(q^4)$ 条线。 | **v10 已独立复核**；中心界为候选证明 | [routeA_v10_general_plane_concentration.md](routeA_v10_general_plane_concentration.md), [v10_audit.md](../notes/v10_audit.md), [conlon_centers.md](conlon_centers.md), [conlon_heavy_progress.md](conlon_heavy_progress.md) |
| **F3** | **四维到三维 $C_4$ 局域化与异面三线链恒等剖分** | 每个几何 $C_4$ 唯一落在某个三维超平面 $H$ 内；全体三维切片满足 $\sum_H N_{3,U}^{\mathrm{skew}}(\mathcal{L}_H) = N_{3,U}^{\mathrm{skew}}(\mathcal{L}) \ge \frac{1}{4}\delta^4 q^8$，将一般族二分至分散三维切片 vs. 富平行类二维平面片。 | 候选证明（待独立复核） | [conlon_slice_reduction.md](conlon_slice_reduction.md), [route_newtool_tomography_and_sheets.md](route_newtool_tomography_and_sheets.md) |
| **F4** | **四维反 Spread 单色碰撞律、统一平面剪枝与非代数一步跨片扩张** | $\alpha(G_{\mathrm{line}}(\mathcal{L})) \le q^3$，任意 $r$-染色有 $\sum_{j=1}^r I(\mathcal{L}_j) \ge \frac{M(qM - r q^4)}{2 r q^3}$；统一删去 $u_1(\Pi) \ge T_0$ 或非星心 $s_\Pi \ge T_0$ 坏平面交对；零代数曲面假设下核心片一步命中 $\lvert\mathcal{H}_1(H_0)\rvert \ge c_4(\delta) q^4$ 个切片。 | 候选证明（新稿待独立复核） | [route_newtool_cross_slice_plucker_and_antispread.md](route_newtool_cross_slice_plucker_and_antispread.md) |
| **F5** | **整线 `{0,1}` 逐点整数 Fourier 律与三维穿刺扇体积上界** | 4D Fourier 模由片内整数度 $d_{\mathcal{F},\pi}(P)(d_{\mathcal{F},\pi}(P)-1) \ge 0$ 控制（$d_{\mathcal{F}} \le c_0 q$ 时 $\ge -2 c_0 q^2$）；片外单点穿刺铰链数满足 $(q-1)N(X,H) - (q-2)\tau_\triangle(X,H) \le q^3$。 | 候选证明（新稿待独立复核） | [main_path_01_wholeline_laws_and_single_slice_barrier.md](main_path_01_wholeline_laws_and_single_slice_barrier.md) |
| **F6** | **`2+2` 二染色充分归约（C1–C3 等价合并）** | 固定红蓝染色下，真直线无 `RBRB`（交替 `C1^alt`）且无 `RRBB`（成对 `C1^pair`）的最大红蓝相交对数记为 $\iota^{2+2}(q)$；有 $\iota^{2+2}(q) \ge (1-o(1))\frac{M_4(q)^2}{4 q^2}$，故 $\iota^{2+2}(q) = o(q^6) \implies M_4(q) = o(q^4)$（充分条件，未必必要）。 | 候选证明（待独立复核） | [conlon_round6_three_constraints.md](conlon_round6_three_constraints.md) (Prop 1.3) |

---

## 三、表二：特定几何宿主、跨片代数模型与条件分支的候选证明版图

> **口径说明：** 下表全部条目均为**候选证明（待独立复核）**。仅当同一宿主内存在已证匹配下界时才标注下界；无匹配下界者仅列上界。第 10 项为折点记录条件分支，不直接是无条件线数宿主。

| 序号 | 研究对象（前 9 项允许在宿主内任意删线） | 适用域 | 候选上界（及已知宿主内下界） | 核心证明文件 |
| :---: | :--- | :---: | :--- | :--- |
| **1** | **Plücker 双线性线汇** $\mathrm{Gr}(2,5) \cap H_1 \cap H_2$ | 全特征 $p \ge 2$ | 上界 $(1 + o(1))q^{7/2}$（无一般匹配下界构造） | [routeA_v7_plucker_and_projective_hosts.md](routeA_v7_plucker_and_projective_hosts.md) |
| **2** | **非交替双线性型 + 线性偏移** $u^\top(A X + b) = 0$（全秩 $1..4$） | 全特征 $p \ge 2$ | 上界 $O(q^{31/8})$（秩 $\le 2$ 上界 $q^{7/2} + \frac{3}{2}q^3$） | [conlon_bilinear_linear_offset.md](conlon_bilinear_linear_offset.md), [conlon_bilinear_rank_two.md](conlon_bilinear_rank_two.md), [routeB_alternating_contact_and_pole_rigidity.md](routeB_alternating_contact_and_pole_rigidity.md) |
| **3** | **半线性超平面关联宿主 $G_\sigma$** $\sigma(u)^\top(A X + b) = 0$（固定 $[K:F] = r \ge 2$） | 全特征 $p \ge 2$ | 上界 $O_r(q^{3 + 23/24}) = o_r(q^4)$（含较重代数几何步骤，待专门核实） | [route_contact_complex_arbitrary_alpha_and_gsigma.md](route_contact_complex_arbitrary_alpha_and_gsigma.md) |
| **4** | **特征 2 任意未知函数接触族** $\mathcal{H}_{f(m), \alpha b + \gamma} \cong \mathcal{F}_{f(m)}$（$f$ 任意查找表） | 特征 $2$ ($q = 2^r$) | 上界 $q^{7/2} + \frac{1}{2}q^3$（偶指数 $q = 4^s$ 上 Sidon 子族达 $\Omega(q^{7/2})$） | [port1_contact_arbitrary_alpha_and_char2_closures.md](port1_contact_arbitrary_alpha_and_char2_closures.md) (Thm 2.1) |
| **5** | **特征 2 任意 $f$ + 任意 $d \ge 2$ 多项式或 Nyberg 求逆 $g(b) = b^{q-2}$** | 特征 $2$ ($q = 2^r$) | 上界 $O(d^{1/4} q^{31/8})$ 及 $3 q^{31/8}$ | [port1_contact_arbitrary_alpha_and_char2_closures.md](port1_contact_arbitrary_alpha_and_char2_closures.md) (Thm 2.3–2.4) |
| **6** | **全特征二次斜率 + 双任意未知截距** $(m^2 + g_1(b), g_2(b))$ | 全特征 $p \ge 2$ | 上界 $O(q^{31/8})$（单 $g$ 特征 2 上界 $O(q^{15/4})$；$\mathcal{F}_{m^2}$ 有 $\Omega(q^{7/2})$ Sidon 下界） | [route2_all_char_quadratic_partner_and_arbitrary_bivariate_hosts.md](route2_all_char_quadratic_partner_and_arbitrary_bivariate_hosts.md), [conlon_quadratic_two_offsets.md](conlon_quadratic_two_offsets.md) |
| **7** | **奇特征双核与有理接触宿主** $\mathcal{H}_{m^2,b^2}$, $\mathcal{H}_{m^3,b}$, 莫比乌斯有理 $f$, $c$-仿射接触, C2 v1 | 奇特征 / 全特征 | 上界分别为 $O(q^{31/8})$, $O(q^{47/12})$, $O(q^{7/2})$, $(1+o(1))q^{7/2}$ | [routeA_region2_nonlinear_b2_and_cubic_hosts.md](routeA_region2_nonlinear_b2_and_cubic_hosts.md), [conlon_c2_v1_pairs.md](conlon_c2_v1_pairs.md), [route_contact_balpha_spectrum_and_poly_closure.md](route_contact_balpha_spectrum_and_poly_closure.md) |
| **8** | **跨三维切片代数逃逸模型重合界**（逐片射影 $\mathcal{T}_q$、逐片 Plücker $\mathrm{PG}(3,q)$、固定次数曲面） | 全特征 $p \ge 2$ | 跨片总重合 $\ll q^{6 - \epsilon}$（典型片重合 $o(q^2)$） | [conlon_b3_many_slices.md](conlon_b3_many_slices.md), [conlon_klein_slices.md](conlon_klein_slices.md), [conlon_b1_round3.md](conlon_b1_round3.md), [conlon_b_round4.md](conlon_b_round4.md) |
| **9** | **逐方向切超平面高保留率与特殊锥**（光滑二次面保留率 $\ge 40.1\%$、秩 4 交替高保留、特征 2 锥二次/加性/四次式） | 对应特征 | 高保留方向数 $O(q^{2 - 1/128})$；锥子族上界 $O(q^{15/4}) \sim O(q^{31/8})$ | [conlon_tangent_fourth_trace.md](conlon_tangent_fourth_trace.md), [conlon_tangent_dense.md](conlon_tangent_dense.md), [conlon_a1_round4.md](conlon_a1_round4.md), [conlon_cone_quartic.md](conlon_cone_quartic.md) |
| **10** | **【条件折点记录分支】素域任意横截折点超平面**（每端点差方向 $v$ 选横截 $H_v$） | 素域 $q = p$ | 捕获好点折线记录数 $o_C(q^7)$（控制的是折点记录而非无条件线数，见主线 §6） | [conlon_semilinear_centers.md](conlon_semilinear_centers.md), [conlon_projective_agreement.md](conlon_projective_agreement.md), [conlon_affine_agreement.md](conlon_affine_agreement.md) |

---

## 四、表三：已确认的 9 大证明禁区（显式反例屏障墙）

任何后续证明方案若退化到以下松弛或只使用其中一半约束，都会直接撞上已构造出的显式反例：

| 禁区 | 被否定的证明路线 | 显式反例 / 精确机制 | 必须遵守的硬公理 | 文档依据 |
| :---: | :--- | :--- | :--- | :--- |
| **B1** | **多项式法 / Slice-Rank / 零点维数法** | 分裂二次超曲面 $x_1 x_2 + x_3 x_4 = 0$ 与 $d = 4$ Fermat 超曲面均含 $\Theta(q^4)$ 条整线。 | 仅控点集低次超曲面或单张量 Slice-Rank 无效。 | [route_oneshot_polynomial_method.md](route_oneshot_polynomial_method.md) |
| **B2** | **Gowers $U^s$ / 点态 Fourier / 固定四时刻线性 CS** | 直纹三次面真直线并 $P_{\mathrm{skew}}$ 满足 $\|f\|_{U^s} = o(1)$；固定四时刻参数共享为完备 3-超图 $K_4^{(3)}$。 | 点集伪随机无效；不能固定四时刻做线性 Cauchy–Schwarz。 | [route_oneshot_gowers_u3_and_pointwise_fourier.md](route_oneshot_gowers_u3_and_pointwise_fourier.md), [port1_contact_arbitrary_alpha_and_char2_closures.md](port1_contact_arbitrary_alpha_and_char2_closures.md) |
| **B3** | **DRC / 共线有向图局部邻域矩** | $\delta = \Theta(1)$ 下共线协方差仅 $O(1/q)$ 次主导，与围长 $\ge 10$ 抽象稠密二部图不可分。 | 抽象二部图局部矩感知不到仿射共线刚性。 | [route_oneshot_drc_collinear.md](route_oneshot_drc_collinear.md) |
| **B4** | **线空间 SDP / 高阶 Schatten 矩 / 实矩阵谱松弛** | 线空间对偶证书 $\mathcal{R}(\Omega) < 1$；实循环幻影与替代路径矩阵含 $\Theta(q^8)$ 四环仍过三次谱检验。 | 绝不能放弃 `{0,1}` 真整线生成条件。 | [routeB_bottleneck3_higher_moment_wholeline.md](routeB_bottleneck3_higher_moment_wholeline.md), [conlon_spectral_obstruction.md](conlon_spectral_obstruction.md) |
| **B5** | **固定染色下仅用半个 `C1`（仅禁交替 `RBRB` 或仅禁成对 `RRBB`）** | 三个**真 `{0,1}` 直线**构造（$I_{RB} \asymp q^6$）：<br>• **A1**（Monster A 线性区间染色）与 **A2**（`v5` 斜率区间染色）：严格无交替 `RBRB`（满足主线 (2)、$F = A_R A_B$，A2 兼满足未染色 `C3_x` 与 `v4` 能量界），含 $\Theta(q^8)$ 个 `RRBB`；<br>• **A3**（Wenger 矩曲线方向染色）：严格无成对 `RRBB`（$W_R \circ W_B = 0$ 且全坐标满足未染色 `C3`），含 $\Theta(q^8)$ 个 `RBRB`。 | 1. 主线 §§7–9 仅靠交替条件无法闭合；<br>2. 真实分解 $F = A_R A_B$ + 逐点正交仍不够（修正 `oneshot §9` 诊断）；<br>3. 任何染色证明必须**同时**实质使用 `C1^alt` 与 `C1^pair`（或单色无 $C_4$）。 | [conlon_round6_three_constraints.md](conlon_round6_three_constraints.md) (Thm A1–A3), [routeB_round3_deadcornerB_line_union_and_sigma4.md](routeB_round3_deadcornerB_line_union_and_sigma4.md) |
| **B6** | **主线 §12 纯 `{0,1}` 真直线在“单片 / 单平行叶状族”上直接闭合** | 在单片 $H_0 = \{t=0\}$ 上，真 `{0,1}` 整线族 $\mathcal{F}_{m^2}$（及全向分散 $\text{Half-}E_\Gamma$ 配零平行斜铺展 $\mathcal{T}_{H_0}$）**同时满足跨组 `C1^alt` 与 `C1^pair`**（片内 $G\rvert_{H_0} \in \{0,1\}$、零跨组 $C_4$、$C_4(\mathcal{T}_{H_0}) = 0$），仍给出 $B_{H_0} b_{H_0} = \mathbf{0}$ 与 $-\frac{1}{4}q^5$ 负二次型。 | 四时刻 $C_4$ 与单片至多交 1 点而完全隐形；主线 §12 即便用满 `2+2`，也**必须跨 $\ge c q^3$ 个非平行超平面法向联合耦合**。 | [main_path_01_wholeline_laws_and_single_slice_barrier.md](main_path_01_wholeline_laws_and_single_slice_barrier.md) (Thm 3) |
| **B7** | **孤立三维单片局部分散直接推 $I_H = o(q^3)$** | $\mathbb{F}_q^3$ 中三类真直线逃逸：① 扭三次曲线 $\mathcal{T}_q$（$B_q = q$）；② 双铺展 $\mathcal{M}_{\mathrm{2spread}}$（$B_q = \Delta_{\mathrm{pt}} = 2$）；③ 范数相位构造（$I \ge q^3/512, d_{\min} \ge q/1024$，其左右两侧 Plücker 张成维数经核实均为 $\dim_{\mathbb{F}_q} W = 4$，即各自落在单个 $\mathrm{PG}(3,q) \subset \mathrm{PG}(5,q)$ 内）。 | 孤立三维不加跨片继承的 Plücker $\mathbb{P}^3$-分散性必有反例；且小常数系数 $1/1024$ 警示小域高阈值数值不能替代渐近证明。 | [conlon_b3_local.md](conlon_b3_local.md), [conlon_sparse_progress.md](conlon_sparse_progress.md), [Conlon_Route_B_v3.md](../new/Conlon_Route_B_v3.md) |
| **B8** | **正特征切场唯一积分曲线与未扣三角形路径平方合并式** | 特征 $p$ 下 $c = c_0 + \lambda(a-a_0)^p$ 处处切于 $\ker dc$；$\mathbb{F}_{11}^3$ 半星+半铺展打破未逐顶点扣三角形的旧 $\sum N(L)^2$ 合并式。 | 必须显式处理不可分 $p$ 次幂并逐三角形顶点计费。 | [conlon_audit.md](../notes/conlon_audit.md) |
| **B9** | **仅用“局部单片交图是二部图”推全局 $\chi \ge \delta q$ 矛盾** | $q = 4$ 的 $\mathcal{F}_{mb}$（$M = 256, \chi = 4$）在全部 $192$ 个一般三维切片上均为 $2 C_6$（二部图）。 | $q \ge 5$ 必须结合奇圈和乐或 Klein 秩 4 跃迁，不能仅靠局部二部性。 | [route_newtool_cross_slice_plucker_and_antispread.md](route_newtool_cross_slice_plucker_and_antispread.md) |

---

## 五、表四：当前最前沿的未解公开问题与战略分支（严禁跳步对齐版）

> **关键逻辑边界说明：** 下方各分支之间的未证桥梁已全部显式标出——特别是**不能**把“靶点 I + 特定二次面靶点 II-Model”直接等同于原猜想（中间仍缺一般低保留率超平面/二维平行片向单一双线性型及光滑二次面的两步归约）。

| 战略路线 | 具体前沿问题 | 当前已掌握的进展与边界 | 尚未解决的核心缺口 / 风险 |
| :--- | :--- | :--- | :--- |
| **路线 1：`2+2` 二染色问题**<br>（[conlon_round6_three_constraints.md](conlon_round6_three_constraints.md)） | **问题 $\iota^{2+2}(q) = o(q^6)$？**<br>在真直线二染色族（同时禁 `RBRB` 与 `RRBB`，允许单色与 `3+1`）中控制 $I_{RB}$；**首站试金石**：`v5` 宿主 $\mathcal{F}_{m^2}$ 在**任意非斜率染色**下是否仍有 $I_{RB} = o(q^6)$？ | • $\iota^{2+2}(q) = o(q^6)$ **无条件推出原猜想**；<br>• 已证 Monster A、$\mathbb{F}_{q^3}$ 宿主 $I_{RB} \le \frac{1}{2}q^4(q-1)$（精确可达），Wenger 宿主 $\le (q-1)q^4$，`v5` 斜率染色 $\le q^5$。 | • **双向判据**：若在 `v5` 一般染色（或其他跨宿主组合）中造出 $I_{RB} \asymp q^6$，则所有只看固定染色 `2+2` 的路线彻底判死，必须改用**单色无 $C_4$** 或**随机染色平均**；若证出 $o(q^6)$，则首次打通 `C1^alt + C1^pair` 耦合。 |
| **路线 2：主线 §12 多方向切片谱耦合**<br>（[conlon_main_path.md](../notes/conlon_main_path.md) §12 + **B5/B6**） | 对整体无 $C_4$（**必须显式用上首线组内部无 $C_4$ 及两半 `C1`**）的真 `{0,1}` 整线族，排除在跨越 $\ge c_\delta q^3$ 个非平行法向 $[\xi]$ 的切片上同时出现 $f_H^\top G\rvert_H f_H \le -c_\delta q^5$。 | • **B5** 证明了不加单色/成对无 $C_4$ 会被 `A2` 击穿；<br>• **B6** 证明了即便加满 `2+2`，单片 $H_0$ 仍不矛盾，只有跨横截法向 $[\xi] \perp (X_3 - X_1)$ 才能把隐形的四时刻 $C_4$ 暴露为片内对角碰撞 $W \ge 2$。 | • 尚未建立跨 $\ge c_\delta q^3$ 个非平行超平面法向的联合谱/矩阵耦合不等式；<br>• 先用 `A1–A3` 逐一筛查主线 §§10–12 现有辅助引理是否只用了半个 `C1`。 |
| **路线 3：四维切片二分 — 分支 A（分散三维片）**<br>（[conlon_round2.md](../notes/conlon_round2.md) §2B） | **三维 Plücker-$\mathbb{P}^3$-分散问题（旧靶点 I）**：$\mathbb{F}_q^3$ 中 $\lvert\mathcal{M}\rvert \le 3q^2, C_4 = 0, B_q = o(q), \Delta_{\mathrm{pt}} = o(q)$ 且 $\max_{R \cong \mathrm{PG}(3,q)} \lvert\mathcal{M} \cap R\rvert = o(q^2)$，是否有 $I_{\mathrm{aff}}(\mathcal{M}) = o(q^3)$？ | • 已知全部三维稠密反例（$\mathcal{T}_q$, $\mathcal{M}_{\mathrm{2spread}}$, `Route_B_v3` 范数相位族）均不满足上述条件（后两者 $\dim W = 4$ 落在 $\mathrm{PG}(3,q)$ 内）；<br>• Klein 秩 4 跃迁定理已证双侧 $\mathbb{P}^3$-分散迫使双线性耦合秩 $\ge 4$。 | • **纯三维命题本身可能为假**（例如在小常数密度 $10^{-3}$ 下存在高次或非代数三维构造，小域 $q \le 17$ 数值无法排除）；若纯三维为假，则必须在无代数曲面假设下继续动用四维跨片相容性。 |
| **路线 3：四维切片二分 — 分支 B（富平行类 / 逐方向超平面）**<br>（[conlon_round2.md](../notes/conlon_round2.md) §2A） | 处理 $\Theta(q^3)$ 张二维平行片族 / 低保留率 $\delta \in (0, 0.401)$ 逐方向超平面；其中光滑椭圆二次面 $Q^-(3,q) + k(a,b)$ 为**特定样板问题（旧靶点 II-Model）**。 | • 光滑面保留率 $\ge 40.1\%$ 已证，满片线-圆截面和乐冲突已证，小保留率已排除稀疏 Fourier 逼近；<br>• 极高保留率（缺线 $O(q)$）有共同点逆定理 [conlon_a1_common_point.md](conlon_a1_common_point.md)。 | • **缺三步**（单独做完 $Q^-(3,q)$ 不推出分支 B）：① 小保留率下“任意法向 $\implies$ 同一双线性型”卡在比例分散；② 一般双线性型到特定二次面的归约；③ 特定二次面小保留率下的四方向联合估计。 |
| **专项试金石：Behrend 幂次测试 & 奇特征接触族 $\mathcal{F}_{f(m)}$** | 1. Behrend 凸集构造能否在 $\mathbb{F}_q^4$ 给出 $q^{4 - o(1)}$？<br>2. 奇特征任意查找表 $f : \mathbb{F}_q \to \mathbb{F}_q$ 是否有 $M_4(\mathcal{F}_{f(m)}) = o(q^4)$？ | • 特征 2 的 $\mathcal{F}_{f(m)}$ 已有 $q^{7/2} + \frac{1}{2}q^3$ 候选证明；奇特征 $\mathcal{F}_{f(m)}$ 已封死 $\xi_3 \ne 0$ 全部块，仅余 $q^2 - 1$ 个平面守恒实对称块 $N_{\omega,\xi_2,\eta}$。 | • 若 Behrend 造出 $q^{4 - o(1)}$，则一切以幂次节省 $O(q^{4-\eta})$ 为目标的工具均不可行；<br>• $\mathcal{F}_{f(m)}$ 仅是特殊接触宿主，适合检验新工具但不能直接覆盖一般线族。 |
