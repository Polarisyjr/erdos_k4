# v10 平面集中定理的独立复核

2026-12-16 · 对象是 [v10](../proofs/routeA_v10_general_plane_concentration.md) 和它的加强稿 [plane_review](../proofs/conlon_plane_review.md)，前置稿是 [v8](../proofs/routeA_v8_plane_concentration_low_degree.md) 和 [v9](../proofs/routeA_v9_prime_field_arbitrary_plane.md)。本次由一人手工逐行阅读，另写了[小域脚本](../experiments/verify_conlon_v10.py)，[输出](checks/2026-12-16-v10.txt)。脚本只核对局部的代数和计数步骤，不验证任何渐近结论。没有动原稿。下文"已核对"指逐式读过且推得出，"未能核对"指没有逐式检查。

## 总判定

| 结论 | 判定 |
|---|---|
| v10 旗图定理，边数 $O(q^{4.99})$ | 已核对，没有发现实质错误。若干处写得过简，下文列出补法，补法都不改变指数。 |
| v10 平面集中，$\sum_X\max_{\Pi\ni X}d_\Pi(X)\ll q^{5-1/1600}$ | 已核对。§6 的计数和指数运算都推得出。 |
| 定性 $o(q^5)$ | 随上一条成立。 |
| plane_review 的 $q^{49/10}$ | 旗图部分（允许超平面重复、按指数分组）已核对，没有发现错误。**提取一步实质依赖** $M_3(q)=O(q^2)$，见 [conlon_path_bounds](../proofs/conlon_path_bounds.md) §3–4。该稿本次只粗读，结构合理，但未逐式核对。所以 $49/10$ 是以它为条件的结论。不用这一条也能成立的是 v10 的 $1/1600$。 |

一人复核仍可能漏掉东西。审计表 [conlon_audit](conlon_audit.md) 中 A10 一栏的"待独立复核"可以改为"一次独立复核，未发现缺口"。本稿没有修改审计表。

## 逐节

### v8

- **§1 平面引理。** 已核对。四条无三线射影共点的线总能排成四边形：平行关系是等价关系，每类至多两条，所以平行对构成匹配，放在对边即可。三角形的情形逐一验证过。脚本 A1 对 $q\le5$ 穷举了所有"无三线共点"的四线组，$q=7$ 抽样；A2 对 $q=3$ 穷举了全部无四边形线集，对 $q=4,5$ 用贪心极大族。
- **§1 路径计数。** 已核对。路径数为 $2(q-1)^2I$，碰撞数恰为 $6(q-2)T$，$\sum d_X^2=qM+2I$，由此 $I\ll q^{2n-2}$，$M_n\ll q^{(3n-4)/2}$。脚本 B 在 $\mathbb F_3^3,\mathbb F_4^3,\mathbb F_5^3,\mathbb F_3^4$ 的贪心族上验证这些等式都精确成立。
- **§2 损失不等式。** 推导已核对。局部引理（$B_X=o(d^{3/2})$ 推出一条射影直线含 $d-o(\sqrt d)$ 个方向）未能核对。v10 不依赖本节。
- **§3** 是 v10 §6 的定性版本，已核对。**§4 低次数** 未能核对，v10 不依赖它。

### v9

§2、§3 与 v10 §2、§4（$b=1$）基本相同，结论随之成立。§4 素域的 Hessian 论证只粗读：秩分类推得出，Hessian 对称那一步和"$u'v=uv'$"那一步未逐式核对。v10 的引理已经覆盖素域（$p>d$ 时 $R=1$，第 3 节直接给出 $a=1$），所以 v9 §4 不在依赖链上。v9 §5 与 v10 §6 只差指数，后者已核对。

### v10 §1–2

- 参数、删点规则、对偶后局部配对互换：已核对。两侧顶点至多 $2q^4$，因为 $X$ 和 $H$ 都要求单射。
- 图表参数化 $B(s)=B+sh\ell(w)$、$z(t)=z+t(0,v)^t$：已核对。脚本 D 在 $q=3,4,5,7,8,9$ 上枚举 $H$ 内所有过 $L$ 的平面，结果正好是这 $q$ 个图平面加一个竖直平面。

### v10 §3 配对引理

- **情形一**（三个函数都有好表示）：已核对。$f$ 的极点、零点和取 1 的点各只有一个，都是 $K$-有理点；化成 $f=\lambda^e$ 后，$T^e-1$ 只有一个根，所以 $e$ 是 $p$ 幂。脚本 F2 在 $q\le27$ 上穷举验证 $\kappa(T-\alpha)^e-1=\kappa(T-\beta)^e$ 只在 $e$ 为 $p$ 幂时有解。
- **情形二**（插值）：已核对。可补写三点。
  1. "$F$ 不仅依赖 $U$"那一步的平面是 $\{U':z\cdot U'=z\cdot U\}$，不同的 $z$ 给出不同的线性因子。每个 $z$ 至多对应 $q^2$ 个左点，所以不同法向数 $\gg q^{1.99}/\log^2q>d$。
  2. $r\le\deg F\le d$，所以 $r\le R$。
  3. 删点后每个左点剩下超过 $19/20$ 的原方向，表示式最多再丢 5 个例外方向（$u=0,1,\infty$，$h_1=0$，$J=0$），所以匹配比例超过 $9/10$，与假设矛盾。

  式 (4) 的 Taylor 系数和 Frobenius 可加性由脚本 H 随机核对。
- **两侧同时处理：** 已核对。要点是对偶后幂次落在点参数 $t$ 上。脚本 E 在 $q=8,9,16$ 上构造 $t^b=N(s)$，对偶并任取图表后，验证 $[h']^b=M[w']$ 成立。当 $b\ne q/b$ 时，换成 $[h']^{q/b}$ 一定失败，说明幂次确实不在另一侧。换图表后类型不变；$t=\widetilde N(s^{q/b})$ 也成立。

### v10 §4（$ab\le q$）

- **$b=1$：** 已核对。这一支完全不用 $a$，也不用 $ab\le q$，节标题可以写得更准确，但不是错误。
- **$a,b>1$ 时的坏分量：** 已核对。$P(v)v\equiv0$ 推出 $P=D_*w$；两个叉积中至少有一个是恒等式，两种都不可能（映射次数分别是 $a\deg$ 对 $1$，$\le b-1$ 对 $q/a$）。脚本 F1 验证核空间维数。脚本 G 在 $q=8,9,16$ 上穷举 $\deg D_*=b-1$：最大吻合方向数正好等于 $\min(a(b-1)+1,\,b-1+q/a)$，说明这个界是紧的，论证只在方向数超过它时使用。
- **插值与梯度：** 已核对。$F_T\equiv0$ 后 $P_X(tv)=O(t^{pb})$，$t^b$ 项给出 $g_yC_v=0$，最后取 $p$ 次根。
- **量级说明：** $D_X+bD=o(m)$ 的余量只有 $q^{-0.005}$，且需要 $q^{0.01}>(1+\log_2q)^2$，也就是 $\log_2q>2234$（脚本 I4）。这对 $\ll$ 型结论无妨，但 v10 实际上只是渐近陈述。

### v10 §5（$ab>q$）

已核对。三步依次是：由左关系得 $r\ge a\ge pn>n+1$；由此得 $\ell(w')g=O(s^{r-1})$；再由 $t=\widetilde N_L(s^n)$ 得到 $g_0(0)=0$。清分母后的次数是 $d+n<2d$。

### v10 §6

已核对。

- $\sum n_H^2$ 恒等式和 $\sum_H\binom{s_{LH}}2=\binom{d_L}2$ 由脚本 C 验证。
- 局部估计 (2) 推得出：辅助图中的四环来自四条不同的线，即四边形。
- 所需阈值都成立：$\delta^3q^3\gg q^{5/2}$，$\eta^{-4}=o(\delta q)$（即 $\delta^{25}q\to\infty$），最后 $\delta^{16}q^5\ll q^{4.99}$ 给出 $\delta\ll q^{-1/1600}$（脚本 I1）。
- 措辞可改：重组数实际至多 $2/\eta$（当 $q\gg\eta^{-2}$），原文写 $O(\eta^{-2})$ 偏松，结论不变。

§7 提到的脚本原先不存在。本次新写的 verify_conlon_v10.py 是另起的局部核对，不是原脚本。

### plane_review

- **§1 提取：** 在 $M_3=O(q^2)$ 下已核对。由此得到 $\max k_H\ll q/\delta$，(3) 的界 $\ll\sqrt{c_0}\,\delta^2q^6$，以及 $t_H\ll\delta^{-3}\le q^{3/10}$。重组的 Cauchy 估计需要 $T^2\gg q$，在 $\delta q^{1/10}\to\infty$ 下成立。删去同一 $H$ 内线对的交点后，左侧局部配对恢复单射。
- **§2 配对引理：** 左点重复（重数 $\le q^{3/10}$）时，法向数 $\gg q^{1.6}>d$，已核对。$\sum W(a,b)\ll q^{9/10}$ 已核对（脚本 I2 数值也有界）。
- **§3：** 用梯度论证代替"左点数 $>D_Xq^3$"的计数，这样左点重复不影响插值。已核对。次数账目由脚本 I3 检查，在 $p\le7$、$k<80$ 的范围内无违例。
- **§4：** 法向数 $\gg q^{1.5}>d$，已核对。
- **对 $M_3$ 的依赖：** 只用 v8 的 $M_3\ll q^{5/2}$ 时，$\max k_H$ 只有 $q^{3/2}/\delta$，重复数可达约 $q^{3/4}\delta^{-3}$，§4 的法向计数（需要 $\gg d$）就不成立了。我没有找到不依赖 $M_3=O(q^2)$ 的中间指数。

## 下游所需强度

下表只看各稿引用的是哪种强度，各稿自身的论证没有核对。

| 稿件 | 所需强度 | 影响 |
|---|---|---|
| [slice_reduction](../proofs/conlon_slice_reduction.md)、[b1_round3](../proofs/conlon_b1_round3.md)、[shared_labels](../proofs/conlon_shared_labels.md)、[apmf_transfer](conlon_apmf_transfer.md)、[routeB_v1](../proofs/routeB_v1_dispersed_projection_loss.md) 的 (B) | 定性 $o(q^5)$ | v10 足够 |
| [deadcornerB](../proofs/routeB_round3_deadcornerB_line_union_and_sigma4.md) Thm3、[routeB_4d_closing](../proofs/routeB_4d_closing_self_consistency.md) Thm3 | 写作 $q^{8-1/1600}$、$q^{7-1/1600}$。deadcornerB 原文自己写成 $=o(q^8)$；4d_closing 的后续用法没有查 | v10 足够；若后续只用小 $o$，定性即够 |
| [route1_3d…](../proofs/route1_3d_counterexample_4d_rescue_and_separable_bounds.md) 定理 1.2 | 用 Markov 得到逐平面 $O(q^{1-1/1600})$；"次线性"本身只需定性 | v10 足够 |
| [b_round4](../proofs/conlon_b_round4.md)、[klein_slices](../proofs/conlon_klein_slices.md)、[round4](conlon_round4.md) | 密度为 $q^{4-o(1)}$ 时需要某个固定幂次节省；固定密度时定性即可 | v10 的 $1/1600$ 足够 |
| [centers](../proofs/conlon_centers.md) §3、[b2_round3](../proofs/conlon_b2_round3.md) §6、[round3](conlon_round3.md) | 具体幂次：v10 给 $\alpha=1/8000$，加强稿给 $\alpha=1/50$，片内点度 $q^{9/10}$ | 取 $1/50$ 和 $q^{9/10}$ 时依赖 $M_3=O(q^2)$ |
| [endpoint_projection](../proofs/conlon_endpoint_projection.md)、[transverse_centers](../proofs/conlon_transverse_centers.md)、[radial_closure](../proofs/conlon_radial_closure.md)、[chart_variance](../proofs/conlon_chart_variance.md)、[alternating_contact](../proofs/routeB_alternating_contact_and_pole_rigidity.md)、[newtool_tomography](../proofs/route_newtool_tomography_and_sheets.md)、[bottleneck2](../proofs/routeB_bottleneck2_nonlinear_poles_and_b2_frames.md) | $q^{49/10}$ 及由它导出的 $q^{39/10}$、$q^{69/10}$ | 以 $M_3=O(q^2)$ 为条件。若只用 v10，对应位置换成 $5-1/1600$ 型指数；各稿是否仍够用未逐一核对 |
| [routeAB synthesis](../proofs/routeAB_region2_and_region4_synthesis.md) 第 40、55 行 | 断言"$(1-o(1))q^2$ 个基点"上逐点 $q^{1-1/3200}$ | 全空间的求和界经 Markov 只给出正比例点，不能直接给出某个三维片内的 $(1-o(1))$ 比例。**需另查，疑似量词误用** |

声称绕开 v10 的有：b2_round3 §1–5、b1_round3 第 119 行（重方向）、b_round4 §5 与第 92 行、a1_common_point、b3_many_slices、tangent_cover、cone_rows、bilinear_linear_offset。这些未核对。v10 成立时它们只是备用路线。

## 未能核对

1. 旗图定理和平面集中都是渐近陈述，脚本只覆盖局部步骤，本复核是单人手工阅读，没有形式化。
2. v8 §2 局部引理与 §4，v9 §4 Hessian 步。
3. [conlon_path_bounds](../proofs/conlon_path_bounds.md) 的 $M_3\le(2.47+o(1))q^2$（只粗读），plane_review 的 $49/10$ 以它为条件。
4. 局部估计 (2) 中概率常数的具体数值（逻辑已核对）。
5. 下游各稿自身的论证，以及新颖性。
