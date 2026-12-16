# 折点在各个端点差方向上能有多集中？

2026-12-16 · 候选证明，待独立复核。接续[主线 §3–5](../notes/conlon_main_path.md)。单方向的反向平移例子把所有折点放在一个大小为 $q^3$ 的集合中。这里允许每个方向任意挑自己的 $q^3$ 个点，给出能捕获正比例记录的充要条件。结论对所有特征成立。

## 1. 量与结论

固定 $C$，只在点度 $d_P\le Cq$ 的好点处取折点。写 $D_P\subset \mathrm{PG}(3,q)$ 为过 $P$ 的原线方向集。令
$$
 h_P=\max_{\pi}|D_P\cap\pi|,\qquad
 \varepsilon=q^{-5}\sum_{P\text{ 好}}h_P,
$$
其中 $\pi$ 是射影平面，即向量维数三的方向空间。$h_P$ 是一个过 $P$ 的仿射三维超平面能容纳的过点线数。这个局部量与[每点指定二维平面](conlon_plane_review.md)中的量不同。

对射影点 $v$，令 $k_P(v)$ 计 $D_P$ 中有序异向对 $(a,b)$，要求 $v$ 在方向直线 $ab$ 上且不等于 $a,b$。这些正是忽略颜色后[主线](../notes/conlon_main_path.md)的记录。令
$$
 \kappa=q^{-7}\max_{(E_v)}\sum_v\sum_{P\in E_v,\ P\text{ 好}} k_P(v),
 \qquad |E_v|\le q^3.
$$
各集合无须是子空间。则
$$
 \boxed{\quad c_1\varepsilon^4-O_C(1/q^2)\le\kappa\ll_C \varepsilon^{1/3}.\quad} \tag{1}
$$
最大值改为同时选择一种红蓝染色并只计红转蓝记录时，两边至多损失常数因子。固定最优的点集后，独立染色取期望即给出下界的四分之一。上界对任何预先指定的染色均成立。还可把 $|E_v|\le q^3$ 换成总预算 $\sum_v|E_v|\le O(q^6)$，上界只改变常数。

在假想反例中，取 $C$ 充分大，好点可提供 $\gg_\delta q^7$ 条记录。事实上由[高点尾界](conlon_b2_round3.md)得坏点上的关联总数 $O(q^{9/2})$，在好点上用 Cauchy，再乘 $q-1$ 即可。把[主线 §3](../notes/conlon_main_path.md)的路径也限制在这些折点上，反向不交与碰撞上界仍成立。因而沿子列有如下两种可能。

* 若 $\varepsilon=o(1)$，则任何上述选点方案至多命中 $o(q^7)$ 条记录。对每个固定 $B$，除 $o(q^3)$ 个方向外，各自最优的 $Bq^3$ 个折点只能贡献 $o(q^4)$ 条。于是正比例稠密方向各需要 $\omega(q^3)$ 个折点来支持固定正比例的记录。
* 若 $\varepsilon\gg 1$，则 $\gg q^4$ 个点各有一个三维超平面容纳 $\gg q$ 条过点线，反过来确能集中正比例记录。还需研究这些超平面如何沿同一条线变化。

## 2. 上界

固定好点 $P$，省略下标。对射影直线 $j$ 写 $r_j=|D\cap j|$。总有 $\sum_j r_j(r_j-1)=d(d-1)$。给定 $T\ge1$，把 $r_j>T$ 作为大束。

**大束。** 由[三维点集的富线界](conlon_heavy_progress.md) §2，$r_j\ge t\ge2$ 的直线数至多
$$
 d/t+d^2 h/[t^2(t-1)^2].
$$
将 $t$ 按倍增区间取到 $h$，得到
$$
 \sum_{r_j>T}r_j(r_j-1)\ll d h+d^2 h/T^2.
$$
每个方向对贡献 $q-1$ 个 $v$。对好点求和，大束的总贡献为 $O_C(\varepsilon q^7(1+q/T^2))$。

**小束。** 令 $k_P^{\le T}$ 仅计余下的方向对。同一条 $j$ 的平方项至多 $(q+1)T^2 d^2$。两条不同直线只有相交时才有交叉贡献，且只在交点出现一次。对固定 $j$，过它的射影平面 $\pi$ 将 $D\setminus j$ 分割成大小为 $s_\pi$ 的集合。与 $j$ 相交而不同于 $j$ 的所有方向直线上的有序方向对总数为
$$
 \sum_{\pi\supset j}\big(s_\pi(s_\pi-1)+2 r_j s_\pi\big)
 \le 2 h d .
$$
确实在 $\pi$ 中任何两点的连线都与 $j$ 相交，且 $r_j+s_\pi\le h$。所以
$$
 \sum_{P\text{ 好},v}(k_P^{\le T}(v))^2
 \le\sum_{P\text{ 好}}\big((q+1)T^2d_P^2+2h_Pd_P^3\big)
 \ll_C q^8(T^2/q+\varepsilon).
$$
用预算 $O(q^6)$ 和 Cauchy 得
$$
 \kappa\ll_C\varepsilon(1+q/T^2)+T/\sqrt q+\sqrt\varepsilon.
$$
若 $0<\varepsilon\le1$，取 $T=\sqrt q\,\varepsilon^{1/3}$。当此值小于 1 时取 $T=1$，小束无方向对，其贡献为零，大束界仍为 $O_C(\varepsilon^{1/3})$。$\varepsilon=0$ 或 $\varepsilon>1$ 时直接用 $d_P\le Cq$ 即可。

## 3. 反向

给每个好点指定达到 $h_P$ 的射影平面 $\pi_P$。在方向 $v$ 上先保留所有满足 $v\in\pi_P$ 的好点。每个点被保留 $q^2+q+1$ 次，故总预算 $O(q^6)$，贡献至少
$$
 (q-1)\sum_{P\text{ 好}}h_P(h_P-1)
 \ge (q-1)(\varepsilon^2 q^6-\varepsilon q^5).
$$
为使每个方向的预算均不超过 $q^3$，需控制各方向保留点数。下面直接用每个 $v$ 的记录上界和加权平均将预算均衡化。

设方向 $v$ 暂选了 $n_v$ 个点，贡献记为 $t_v$，$l_v=\max(1,n_v/q^3)$。只留贡献最大的至多 $q^3$ 个点，仍得至少 $t_v/l_v$。由[固定方向折线界](conlon_chart_variance.md) §2 有 $t_v\ll q^4$，且 $\sum_v l_v\ll q^3$。于是
$$
 \left(\sum_v t_v\right)^2
 \le\left(\sum_v t_v/l_v\right)\left(\sum_v t_v l_v\right)
 \ll \kappa q^{14}.
$$
若 $\varepsilon\ge2/q$ 即得 $\kappa\gg\varepsilon^4$，更小的 $\varepsilon$ 可用零下界。若允许总预算 $O(q^6)$ 而不限制单个方向，前一步已给出 $\gg\varepsilon^2$ 的下界（$\varepsilon\ge 2/q$）。

## 4. 局限

该证明用到了不同 $v$ 的记录来自同一批过点方向对。尚未利用红蓝指示沿整线不变，也没有证明折点分散时正反向投影必相交。它排除了在局部三维超平面分散情况下，用主线 §4 那种每方向仅 $q^3$ 个折点的构造解释正比例记录。局部三维超平面集中仍可能发生，不能与已经排除的局部二维平面集中混同。

[局部计数脚本](../experiments/verify_path_centers.py)在三个小域上检查割线相交恒等式、记录总数与小束平方和。[输出](../notes/checks/2026-12-16-path-centers.txt)只覆盖这些有限计数。

[进一步限制](conlon_transverse_centers.md)处理 $E_v$ 是仿射超平面、法向量来自固定非交替双线性型且偏移任意的情形。
