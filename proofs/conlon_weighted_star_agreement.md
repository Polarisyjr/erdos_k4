# 任意查表函数的加权星上吻合与三方向插值

2026-12-17。§§1–3 是直接的有限域组合证明，不依赖代数几何稿。§4 中超过一次的应用引用 P2 候选证明。它解决 [11a §5.3](conlon_round11a_global_coupling.md) 的稳健刚性 (R)，不要求不同星上选出的多项式预先相容。它没有证明 11a 的局部稳定性 (S)，后者已有[半密度反例](conlon_c_review_half.md)。

## 1. 加权命题

令 $K=\mathbb F_q$，$\alpha:K^3\to K$ 任意，权重 $w:K^3\to[0,1]$。写
$$
v_t=(1,-t,t^2),\quad \tau=(a,b,e).
$$
沿每条方向 $v_t$ 的仿射线 $\ell$ 任选一个次数不超过 $D$ 的一元多项式 $p_\ell$，以首坐标 $a$ 为变量。令
$$
b(\tau)=\mathbb E_t 1_{\{\alpha(\tau)=p_{\tau+Kv_t}(a)\}},\qquad
\delta=\mathbb E_\tau w(\tau)b(\tau).
$$
称 $\beta$ 满足方向次数条件，如果
$$
\deg_z\beta(A+z,B-tz,C+t^2z)\le D\tag{1}
$$
作为 $K[A,B,C,t][z]$ 中的形式多项式成立。

**命题。** 固定 $D\ge1$，有一个满足 (1) 的全局多项式 $\beta$，总次数至多 $2D$，使
$$
\mathbb E_\tau w(\tau)1_{\{\alpha(\tau)=\beta(\tau)\}}
\ \ge\ \delta^{4(D+2)^2}-O_D(1/q).\tag{2}
$$
特征不限。$D=1$ 时 $\beta\in\operatorname{span}_K\{1,a,b,e,b^2-ae\}$。取 $w=1$，若比例 $\gamma$ 的三维基点各有至少 $\eta q$ 个星斜率落在某条仿射线上，取各星的最佳拟合即有 $\delta\ge\gamma\eta$。因此 11a (R) 的正比例结论成立。

## 2. 证明

**挑方向。** 令 $W=w b$。独立均匀选三个方向参数。记 $E$ 为三个方向都吻合的参数点集。由于 $0\le w\le1$，
$$
\mathbb E_{t_1,t_2,t_3}\mathbb E_\tau W1_E
=\mathbb E_\tau w b^4\ge\delta^4 .
$$
有重复参数的概率至多 $3/q$。故可选互异方向使 $m=\mathbb E W1_E\ge\delta^4-3/q$，平凡的小域情形由误差吸收。三个向量由 Vandermonde 行列式给出一组基，以下用这组基的坐标 $x,y,z$。每条坐标线上，$\alpha$ 在 $E$ 上的值来自一个次数至多 $D$ 的多项式，因为 $a$ 沿坐标变量以斜率 1 变化。

**两次固定插值节点。** 对任意点集 $S$，沿某一坐标轴独立抽 $D+1$ 个节点，所有平行线用同一组节点。保留 $S$ 中所在平行线的全部节点都在 $S$ 中的点。若该线上 $S$ 的比例为 $p$，加权比例为 $h=\mathbb E_{\rm line}W1_S$，则保留权重的线平均期望为 $hp^{D+1}\ge h^{D+2}$。对线平均用凸性并扣除节点重复事件，存在一组不同节点使保留权重比例至少
$$
(\mathbb E W1_S)^{D+2}-\binom{D+1}2/q.
$$
从 $S=E$ 先沿 $y$ 轴固定节点 $y_j$，得 $E_1$，再从 $E_1$ 沿 $x$ 轴固定节点 $x_i$，得 $E_2$。于是
$$
\mathbb E W1_{E_2}\ge\delta^{4(D+2)^2}-O_D(1/q).
$$
这里用 $|a^k-b^k|\le k|a-b|$ 于 $[0,1]$。

对每对 $i,j$，令 $P_{ij}(z)$ 为 $(x_i,y_j,z)$ 这条轴线预选的多项式，已转换为变量 $z$。以 $L_i,M_j$ 表示两组 Lagrange 基，令
$$
\beta(x,y,z)=\sum_{i,j}L_i(x)M_j(y)P_{ij}(z).
$$
若 $(x,y,z)\in E_2$，则 $(x_i,y,z)\in E_1$，所以 $(x_i,y_j,z)\in E$。先在 $y$ 上插值得 $\alpha(x_i,y,z)$，再在 $x$ 上插值得 $\alpha(x,y,z)$。故 $\beta$ 在 $E_2$ 上吻合，总次数至多 $3D$。这里没有要求 $E$ 含一个大三维直积。

**降次数。** 还原原坐标。若 (1) 失败，某个高于 $D$ 的系数是 $\tau,t$ 的非零有界次多项式，所以 $O_D(1/q)$ 比例的 $(\tau,t)$ 可能使整条线的限制次数降到 $D$ 以下或等于 $D$。在其余平行线中，$\beta$ 与 $p_\ell$ 最多吻合 $3D$ 点。于是
$$
\mathbb E W1_{E_2}\le\Pr_{\tau,t}[\beta(\tau)=p_{\tau+Kv_t}(a)]\ll_D 1/q .
$$
这种情形下调整 (2) 的误差并取零多项式即可。否则 (1) 成立。关键是前两步保留了 $b$ 这个权重，故可用所有方向共同降次数。

若 $\beta$ 总次数为 $m$，写其最高齐次部分为 $(b^2-ae)^j H$，取 $j$ 最大。模 $b^2-ae$ 将 $H$ 化为 $b$ 次数至多一，比较 $t$ 的奇偶次幂可知 $H(1,-t,t^2)\not\equiv0$。在 $(z,B-tz,C+t^2z)$ 上，$z^{m-j}$ 系数中关于 $B,C$ 的 $j$ 次齐次项为
$$
(-2Bt-C)^j H(1,-t,t^2).
$$
低次部分无法抵消它。故 $m-j\le D$，从而 $m\le2D$。当 $D=1,m=2$ 时必有 $j=1$，得所述五维空间。证毕。

## 3. 允许每个四维起点选择不同的多项式

设 $\mathcal L\subset\mathcal F_\alpha$ 为任意子族。$w(\tau)$ 取该 Wenger 参数下选中的高度截距比例。对四维点 $X$ 记
$$
A_D(X)=\max_{\deg P\le D}|\{L\in\mathcal L:X\in L,\ c_L=P(a_L)\}|,\qquad
\eta_D=q^{-5}\sum_X A_D(X).
$$
这里 $a_L,c_L$ 为直线的 $y,z$ 斜率。固定三维基点 $(t,y,w_0)$ 时，过点的 Wenger 参数正是
$$
(a,y-ta,w_0-ty+t^2a).
$$
这与所有允许的方向直线一一对应。对每个高度 $z$ 选出最优 $P_z$。对每个 $a$，记 $b_a$ 为 $P_z(a)=\alpha(\tau_a)$ 的高度比例，$h_a$ 为既有该吻合又实际选中通过该高度的线的比例。则
$$
h_a^2\le w(\tau_a)b_a,
$$
因为高度截距与该点的高度一一对应，$h_a$ 不超过右侧的两个因子。故
$$
\max_{\deg P\le D}\mathbb E_a w(\tau_a)1_{\{P(a)=\alpha(\tau_a)\}}
\ge\mathbb E_a w(\tau_a)b_a\ge(\mathbb E_a h_a)^2.
$$
在三维基点上再平均，得 §1 的 $\delta\ge\eta_D^2$。所以存在满足方向次数条件的 $\beta$，使
$$
\frac{|\mathcal L\cap\mathcal F_\beta|}{q^4}\ge
\eta_D^{8(D+2)^2}-O_D(1/q). \tag{3}
$$
此处无需假设相邻高度给出相同的最优拟合。

## 4. 对 P3 的意义

若 $\mathcal L$ 无四边形，(3) 左端至多 $M(\mathcal F_\beta)/q^4$。当 $p>D$ 时可用[大特征稿](conlon_bounded_degree_large_characteristic.md)的局部结果，即使 $\deg\beta$ 可能大于 $D$。逐项核对如下。

- 若 $\partial_e\beta\ne0$，一般星次数 $r\le D$。当 $r=1$ 或更低时，§2 的次数论证使 $\beta$ 属于五维空间。$r=2,3$ 时分别用二次星与三次星的有横向导数情形，$r\ge4$ 用大特征稿 §4。各处横向总次数只需固定上界。例外基点有 $O_D(q^2)$ 个。
- 若 $\partial_e\beta=0$，则 $\deg\beta\le D$。否则上段的最高项必有 $1\le j\le D<p$，对 $e$ 求导后除以 $(b^2-ae)^{j-1}$ 再模 $b^2-ae$ 得 $-jaH\ne0$，矛盾。于是直接应用大特征主定理。

所以在这些 P2 输入成立的前提下，一致地有
$$
\boxed{\eta_D\ll_D q^{-1/(160(D+2)^2)}}.\tag{4}
$$
$D=1$ 只需五维空间的局部团界，对所有特征适用。对任意特征也可直接从 (3) 使用其他对应的宿主上界。

这把 P3 的一个充分条件缩短为下列局部问题。若线族有正密度且没有四边形，能否迫使某个固定 $D$ 的 $\eta_D$ 有正下界？(4) 已排除这种下界。因而要证明 P3，仍需证明稠密反例一定产生某种星上结构，或直接排除缺乏该结构的反例。仅从正比例加权吻合推出全局多项式的步骤已经不需要逆定理假设。
