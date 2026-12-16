# 有限中心的覆盖上界与切片最大点度

2026-12-16 · §1–2 不需要 v10。§3 给出采用[平面集中加强稿](conlon_plane_review.md)时的定量推论，也说明只采用原 v10 可得什么。

## 1. 任意有限中心集

设 $A\subset K^4$，$h=|A|$。对任意无直线四边形族 $\mathcal L$，令 $m$ 为至少经过 $A$ 中一个点的不同族线数。则
$$
\boxed{m\ll q^3+qh+q^{5/2}\sqrt h.} \tag{1}
$$
特别地，$o(q^3)$ 个有限点只能覆盖 $o(q^4)$ 条线。该命题不接纳无穷远点。

给每条被覆盖的线 $L$ 指定一个中心 $c_L\in L\cap A$，在该线上只计另外 $q-1$ 个点。记 $e_X$ 是这样得到的点度。每对在 $X$ 处被计入的有序不同线 $L,M$ 给出非退化折线 $c_L,X,c_M$。两中心必不同，否则两线有两个公共点。此记录由三点唯一确定，包括线的次序。记 $r_{ab}$ 为两端指定为 $a,b$ 的记录数，$R=\sum r_{ab}$。则
$$
R=\sum e_X(e_X-1)\ge (q-1)^2 m^2/q^4-(q-1)m.
$$

关键是同端点的碰撞中共用的首线或末线已经有**指定中心**。[折线计数 §2](conlon_path_bounds.md)中每个三角形通常贡献 $6(q-2)$ 个碰撞，此处至多 6 个。确实，选共用边和首末次序后，共用边一端必须取这条线的指定中心，另一端是三角形对顶点。若各线的指定中心不符，记录只会减少。由 $T\le I=O(q^6)$ 得
$$
\sum_{a\ne b}\binom{r_{ab}}2\le 6T=O(q^6),\qquad
R^2\le h^2(R+O(q^6)).
$$
故 $R\ll h^2+hq^3$，代回即得 (1)。当 $h=0$ 直接成立。

[小域脚本](../experiments/verify_centers.py)对无序端点检验相应的 $3T$ 界。

## 2. 排除高重数中心

假设有 $\asymp q^2$ 个中心各有 $\asymp q^2$ 条原线经过。写 $h_L=|A\cap L|$，则 $\sum h_L\asymp q^4$，且 $\sum h_L(h_L-1)\le h(h-1)=O(q^4)$。由 Cauchy，$m\gg q^4$，与 (1) 的 $m=O(q^{7/2})$ 矛盾。这排除了[大线束四分法](conlon_heavy_progress.md)的第 3 项。

更一般地，令 $0<\gamma\le 1$，删去经过任一原度大于 $q^{3/2+\gamma}$ 的点的全部线。由 $\sum d_X^2=O(q^6)$，中心数 $O(q^{3-2\gamma})$，删线数为 $O(q^{4-\gamma})$。余族满足
$$
\max_X d_X\le q^{3/2+\gamma},\qquad \sum_X d_X^3\ll q^{15/2+\gamma}. \tag{2}
$$

## 3. 每片有限点度的幂次改进

假设任意逐点指定二维平面的标记总数为 $O(q^{5-\beta})$，其中 $0<\beta\le 1/10$。令 $\alpha=\beta/5$，$t=\lceil q^{1-\alpha}\rceil$。允许各片分别删线。存在各片子族 $\mathcal B_H\subseteq\mathcal L_H$ 满足
$$
\boxed{\max_{X\in H} d_{\mathcal B_H}(X)<2t,\qquad
\sum_H |\mathcal L_H\setminus\mathcal B_H|\ll q^{6-\alpha}.} \tag{3}
$$
因此除 $O(q^{4-\alpha/2})$ 个片外，每片只删 $O(q^{2-\alpha/2})$ 条。加强稿给出 $\alpha=1/50$，原 [v10](routeA_v10_general_plane_concentration.md) 给出 $1/8000$。即使有大量平行线也适用，因为这里仅控制有限点。

先在 (2) 取 $\gamma=1/10$，计入各片的总损失为 $O(q^{5.9})$。对余族，设 $B$ 是某过点平面中有至少 $t$ 条过点线的有限点集。由假设及 Cauchy，
$$
|B|\ll q^{4-\beta+\alpha},\qquad
\sum_{X\in B}d_X\ll q^{5-(\beta-\alpha)/2}.
$$
过 $X$ 的方向集在射影三维中有 $d_X$ 个点。[富线计数 (1)](conlon_heavy_progress.md) 取 $U\le d_X$，知这类富平面束的总数
$$
\ll t^{-1}\sum_{X\in B}d_X+t^{-4}\sum_X d_X^3
\ll q^{4-\beta/2+3\alpha/2}+q^{3.6+4\alpha}\ll q^{4-\alpha}.
$$
每束至多 $q+1$ 条线，其平面在 $q+1$ 个三维片中。在包含该平面的每个片只删去该束的线，总成本 $O(q^{6-\alpha})$。

余下每片中，点度若为 $s\ge2t$，则至少 $s(s-1)(s-t)$ 个有序非共面线三元组过该点。每组唯一确定有限点和片，故所有这类点的片内度数之和至多 $O(t^{-2}\sum d_X^3)=O(q^{5.6+2\alpha})$。删去相应的片内线即得 (3)。这里不必删去包含平行大线束的平面。

[切片归约](conlon_slice_reduction.md)的正比例好片可同时取这些上界，因每条删线只损失 $O(q)$ 条已选图边和 $O(q^2)$ 条已选两步路径。对局部集中、任意逐方向超平面和双重分散三个分支，(3) 均可使用。它不保证片内每个方向的线数为 $o(q)$。
