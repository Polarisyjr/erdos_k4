# Conlon 猜想 1 · 2026-12-16 至 12-17 状态汇总

目标仍为 $M_4(q)=o(q^4)$。**一般情形未证明。** 本笔记汇总这两天第六至第十一轮的结果，标明哪些经过独立复核、哪些已被推翻、还剩哪些缺口。之前约 100 份稿件的通读结论见[研究索引](conlon_audit.md)和[主线](conlon_main_path.md)。

## 1. 当前的证明框架

1. **染色归约。** 对无四边形线族随机二染色。只要对一切"无两红两蓝四边形"的染色族证明
   $$I_{RB}^{(K_0)}=\sum_{X:\ d_R(X)+d_B(X)\le K_0q} d_R(X)\,d_B(X)=o(q^6),$$
   猜想即成立（[第七轮 §9](../proofs/conlon_round7_random_side.md)）。两红两蓝包括交替型 RBRB 与成对型 RRBB。
2. **参数空间分档。** 非竖直线写成 $P=(\sigma,\beta)\in K^6$。按三倍集比 $K=|S-S+S|/|S|$ 分三档：
   - 强结构 $K=o(q)$；
   - 中间档 $K\asymp q$，已知的难宿主都在这里；
   - 随机档 $K\asymp q^2$。
3. **中间档的主战场是接触超平面** $\mathcal K_q=\{L(a,b,c,d,e)=(x,ax+b,cx+d,bx+e)\}$，共 $q^5$ 条线。它由 $q^2$ 份三维 Wenger 拷贝组成，每点属于 $q$ 份。它的子族是斜率场 $\mathcal F_\alpha=\{L(a,b,\alpha(a,b,e),d,e)\}$。

## 2. 已经过独立复核的结果

复核依据为 [v10 审核](v10_audit.md)和[第十轮审稿](../proofs/conlon_round10c_referee.md)。两份审核都自写暴力检验，不复用作者脚本。

| 结果 | 内容 | 文件 |
|---|---|---|
| v10 平面集中 | $\sum_X\max_\Pi d_\Pi(X)\ll q^{5-1/1600}$；加强稿的 $q^{49/10}$ 以 $M_3=O(q^2)$ 为条件 | [v10](../proofs/routeA_v10_general_plane_concentration.md) |
| 结构档 | 定理 2.1：$|S|\le |E_t(S)|+q^3|S-S+S|/|S|$。Behrend 型构造在此失效，幂次节省未被堵死 | [Behrend 探测](../proofs/conlon_behrend_probe.md) |
| 一对端点至多一条混色路径 | 在**无三角形**族中，无两红两蓝四边形推出每对端点至多一条混色两步路径。有三角形时不成立，AG(2,3) 中有反例 | [第八轮 §2](../proofs/conlon_round8_wenger3d_test.md) |
| v5 宿主 | 任意两红两蓝染色 $I_{RB}<q^{11/2}$，用 Weil 估计。第七轮另有只用 RRBB 的独立证明 $(2\varphi+o(1))q^{11/2}$ | [v5](../proofs/round6_v5_general_2plus2_power_saving.md) |
| $\mathcal K_q$ 同一拷贝内部 | 富点数 $\le 12q/\varepsilon^3$，$M_\varepsilon(q)=\Theta_\varepsilon(q^3)$，同拷贝部分为 $o(q^6)$ | [9a](../proofs/conlon_round9a_rich_points.md) |
| 斜率场定理 C、D | 定理 D 的归约本身正确，但它依赖的局部引理已被推翻，见 §3 | [9b](../proofs/conlon_round9b_slope_fields.md) |

## 3. 已被推翻或修正的说法

- **全局染色目标不成立（10b，最重要）。** 点度截断版 $\iota^{2+2}_{K_0}(q)=o(q^6)$ 是假的，所以 §1 第 1 条作为一般策略失效。
  - 反例 $K_C$：在 $\mathcal K_q$ 上取红线 $\{c=0,\ a\ne0\}$、蓝线 $\{a=0,\ c\in C\}$，其中 $C\cap(-C)=\varnothing$。它既无两红两蓝四边形，也无 3+1 四边形，最大点度小于 $1.5q$，$I_{RB}=\tfrac12q^4(q-1)^2$。
  - 依据：[10b](../proofs/conlon_round10b_cross_copy.md)。$q=5,7$ 另行暴力核对，得 $I_{RB}=5000$、$43218$，只有 RRRR 与 BBBB 四边形。
  - 由此可见单色信息必不可少。命题 9.1 只能在单个宿主内使用：若 $\iota^{2+2}(H)=o(q^6)$，则 $M_4(H)=o(q^4)$。

- **未截断的 $\iota^{2+2}=o(q^6)$ 不成立。**
  - 红线取剖分 $H_0$ 的 $q^2$ 条平行线，蓝线取全部横截线，得 $I_{RB}=q^6$。
  - 只限线数或相交数也不够：过同一点的全部线一半红一半蓝，仍有约 $q^6/4$。
  - 正确的修正是只统计 $d_R+d_B\le K_0q$ 的点。
- **只用一半条件不够。** 第六轮的 A1、A2 只避交替型，A3 只避成对型，都是真实直线族，含约 $q^8$ 个四边形。$\mathcal K_q$ 上的 A4 有截断且无 RRBB，$I_{RB}=q^5(q-1)$。所以 $\mathcal K_q$ 必须用交替型条件。
- **9b 的局部引理 $LL(q)=o(q^3)$ 不成立。**
  - 实际 $LL(q)=q(q-1)^2$。$\alpha_0=-ab+b^3/e$ 在原点的所有提升点上没有四边形（[10a](../proofs/conlon_round10a_local_lemma.md)；$q=7$ 另行暴力核对为 0，普通点为 490）。
  - 因此任何逐基点、对标签一致的方法都对一般 $\alpha$ 无效。
  - 9b 中"约 $6(q-1)^2$"的数值是退火未收敛。
- **"三维已无条件证出"只对平行叠层成立。** $\mathcal K_q$ 的每份拷贝需要的是 $M_\varepsilon=o(q^4)$。这一步后来由 9a 证出。
- **"靶点 I+II ⇒ 猜想"没有证明。** 见 route_master 稿：从任意法向量到二次面切向，缺少逆定理。
- **红队 $M_4(2)=31$ 有误。** 实际 $\mathrm{ex}(16,C_4)=33$。

## 4. 剩余缺口

| 缺口 | 状态 |
|---|---|
| 一般斜率场 $\mathcal F_\alpha$ | 需证耦合量 $CL(\alpha)=q^{-4}\sum_{X_0}\alpha(G_{X_0})=o(q^3)$，必须利用所有基点共用同一个 $\alpha$。齐性的 $\alpha_Q=b^2-ae$ 已得 $\tfrac32q^4(q-1)$。第十一轮在做 |
| $\mathcal K_q$ 跨拷贝部分 | 相交密度约 $1/q^2$，谱主项落回临界量级，需要交替型条件挣回一个 $q$。第十轮 10b 在做 |
| $\mathcal K_q\to\mathcal F_\alpha$ 的单色归约 | **已复核成立**（[11c](../proofs/conlon_round11c_reduction_audit.md)）：$\max_\alpha M_4(\mathcal F_\alpha)\le M_4(\mathcal K_q)\le\max_\alpha M_4(\mathcal F_\alpha)+q^{7/2}+3q^3$。原文情形 II 的证明有误，改用最大重数点的修补后成立。染色版不适用 |
| 随机档 | 点图处于 Moore 量级，任何"范数小"的假设都给不出所需的方差下界，必须用几何 |
| 一般线族 | 以上都针对 $\mathcal K_q$。一般线族没有投影到 Wenger 层面的结构，缺"传递群加闭合图"的替代品，也缺把各档拼接起来的逆定理 |

## 5. 数值迹象

本节均为小域数值，不作证据。所有宿主、所有染色的搜索都只到 $q^5$ 量级，没有接近 $q^6$ 的迹象，随机 $\alpha$ 的拟合指数约为 3.7。注意：$q\ge9$ 时退火会严重低估独立数，10a 的校准显示 $q=17$ 时只找到真值的 49%。

## 6. 文件索引

- 第六轮：[三约束](../proofs/conlon_round6_three_constraints.md)
- 第七轮：[随机侧](../proofs/conlon_round7_random_side.md)、[v5 两红两蓝](../proofs/round6_v5_general_2plus2_power_saving.md)、[红队 7](../proofs/redteam_round7_iota22_constructions_and_bounds.md)
- 第八轮：[Wenger 检验](../proofs/conlon_round8_wenger3d_test.md)、[接触超平面（Gemini）](../proofs/route_round8_contact_k5_and_wf_2plus2.md)、[红队 8b](../proofs/redteam_round8b_three_var_alpha_and_k5_probe.md)、[路线 1（Gemini，未复核）](../proofs/round7_route1_3d_2plus2_and_5d_contact.md)
- 第九轮：[9a 富点](../proofs/conlon_round9a_rich_points.md)、[9b 斜率场](../proofs/conlon_round9b_slope_fields.md)
- 第十轮：[10a 局部引理](../proofs/conlon_round10a_local_lemma.md)、[10b 跨拷贝](../proofs/conlon_round10b_cross_copy.md)、[10c 审稿](../proofs/conlon_round10c_referee.md)
- Gemini 其他稿件均未经独立复核：route_newtool_*、quadric_caseA_*、main_path_01_*、route_master_global_status_map.md。其中四行 LP 极限 $p^*=0.40025\ldots$ 的根和四次子集逃逸已单独核对。
