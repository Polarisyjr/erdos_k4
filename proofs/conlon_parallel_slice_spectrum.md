# 同一组线在平行切片上的负二次型

2026-12-16 · 一般反例的候选推论，待独立复核。延续[固定图版本](conlon_simple_slice_graph.md)的相交问题。下文主要依赖[折线计数与三维界](conlon_path_bounds.md)。通过平行片间作差，可以使用同一组末线的点度偏差作为二次型两侧的向量，允许任意平行类大小。

**后续进展。** [单片谱稿](conlon_single_slice_spectrum.md)对同一张未修正的原图给出一般单片结论，允许对片内测试向量作渐近小的相对改动。

## 1. 结论

设 $\mathcal L$ 是 $\mathbb F_q^4$ 中至少有 $\delta q^4$ 条线的无四边形族。写 $V=\mathbb F_q^4$、$U=\{P:d_P\le Cq\}$，$C=C_\delta$ 充分大。选取不共用原线的两组 $\mathcal F,\mathcal T$，满足
$$
 \sum_{P\in U}d_{\mathcal F}(P)d_{\mathcal T}(P)\gg_\delta q^6. \tag{1}
$$
下述结论适用于每个满足 (1) 的分组，隐常数还可依赖 (1) 的下界。这样的分组存在，按线或按方向随机二分都能做到，见 §2。

固定一张简单图 $G$。不同点 $P,Q\in U$ 在原族中没有直接连线，且能经两条不同的 $\mathcal F$ 线走两步到达时连边。中点可在全空间，重边只计一次。把邻接矩阵在 $U$ 外补零。对仿射三维片 $H$ 定义
$$
 b_H(P)=1_{P\in H\cap U}\left(d_{\mathcal T,H}(P)-d_{\mathcal T}(P)/q\right),
$$
其中 $d_{\mathcal T,H}$ 计包含在 $H$ 中的 $\mathcal T$ 线。每个三维向量子空间 $\pi$ 有 $q$ 个平行片，记矩阵 $B_\pi$ 的列为这些 $b_H$。

有 $c>0$ 使至少 $c q^3$ 个方向 $\pi$ **同时**满足以下两条。

1. 存在维数至少 $cq$ 的实子空间 $L_\pi\subseteq\mathbf1^\perp\subset\mathbb R^q$。对每个 $\alpha\in L_\pi$，$f=B_\pi\alpha$ 满足
$$
 \mathbf1^t f=0,\qquad
 f^tGf\le -c q^5\|\alpha\|^2,\qquad
 \|f\|^2\ll_\delta q^3\|\alpha\|^2 . \tag{2}
$$
还可同时施加任意 $o(q)$ 条依赖 $\pi$ 的齐次线性约束，只损失 $o(q)$ 维。
2. 至少 $c q^2$ 对不同平行片 $H,H'$ 满足下式。令 $S=(H\cup H')\cap U$，$v=b_H-b_{H'}$，
$$
 f=v-\frac{\mathbf1^t v}{|S|}\,1_S .
$$
则 $|S|\ge q^3/2$ 且
$$
 \boxed{\quad f^tG f\le -c q^5,\qquad \|f\|^2\ll_\delta q^3 .\quad} \tag{3}
$$
特别地，在每个这样的双片诱导子图上，即便减去任意常数矩阵 $\rho\,\mathbf1_S\mathbf1_S^t$，所得矩阵的最小特征值仍至多 $-c' q^2$。$\rho$ 可逐对取为实际边密度。这里使用两个平行片，单片的附加条件及修正见 §7。

## 2. 固定图和带重数矩阵

由[折线界 §2](conlon_path_bounds.md)，$\sum d_P^2\ll q^6$。取 $C$ 充分大，使 $U$ 上有至少 $\delta q^5/2$ 次点线关联，且 $|U|\ge 3q^4/4$。故 $\sum_U d_P(d_P-1)\gg_\delta q^6$，任意两条相交线方向不同，随机二分取期望给出 (1)。

写 $A$ 为 $\mathcal F$ 的无自环点邻接矩阵，$T$ 为 $\mathcal T$ 的同类矩阵，$P_U$ 表示投影到 $U$。$W$ 用折线数代替 $G$ 的存在性，允许直接相邻的端点，但折线仍须非退化。令 $\Delta=W-G$。有
$$
 W=P_U\big(A^2-(q-2)A-(q-1)\operatorname{diag}(d_{\mathcal F})\big)P_U,\qquad
 W\succeq -Kq^2 I,\qquad
 \|\Delta\|_{\rm HS}^2\ll q^7 . \tag{4}
$$
第一式扣掉同线两步和对角。第二式由 $A^2-(q-2)A\succeq -(q-2)^2 I/4$ 得到。不同点间令 $r$ 为原族折线数，[碰撞恒等式](conlon_path_bounds.md)给出 $\sum r(r-1)\ll q^7$。直接相邻的点间折线总数为三角形数的六倍，至多 $O(q^6)$，其余点对的多计平方由 $r(r-1)$ 控制。这证明最后一式。同理分解 $T^2$，有
$$
 \|T^2\|_{\rm HS}\ll q^4,\qquad \|W\|_{\rm HS}\ll q^4 . \tag{5}
$$
其中同线项用 $\|T\|_{\rm HS}^2\ll q^6$，对角项用 $\sum d_P^2\ll q^6$。

写 $d=d_{\mathcal T}$。我们需要两个量
$$
 \langle G,T^2\rangle=0,\qquad d^tGd\gg_\delta q^{10}. \tag{6}
$$
前者用 $G$ 的端点不直接相邻，若还有 $\mathcal T$ 折线，则中点不可能与 $\mathcal F$ 折线相同，两支闭合为真四边形。后者由
$$
 \mathbf1^t A P_U d=(q-1)\sum_U d_{\mathcal F}(P)d(P)\gg_\delta q^7
$$
及 Cauchy 给出 $\|A P_U d\|^2\gg_\delta q^{10}$。转到 $W$ 时同线及对角合计损失 $O(q^9)$。再转到 $G$ 用 $\sum_{P,Q}\Delta_{PQ}\ll q^7$ 及 $U$ 上 $d\le Cq$，损失仍是 $O(q^9)$。这里不需要三角形数的逐线截断。

## 3. 平行片间的正交分解

记 $J=\mathbf1\mathbf1^t$，大小由上下文给定，$P_0=I-J/q$ 作用在系数空间。令 $Z_\pi$ 的列为 $1_H-q^{-1}\mathbf1$。对平行片组有精确公式
$$
 V_\pi:=B_\pi P_0=q^{-1}P_U T Z_\pi,\qquad
 \sum_\pi Z_\pi Z_\pi^t=q^3(I-J/q^4). \tag{7}
$$
事实上，一条过 $P$ 的 $\mathcal T$ 线若平行于 $\pi$，则对 $T1_H(P)$ 贡献 $(q-1)1_H(P)$，否则贡献 $1-1_H(P)$。对片指标消去均值得第一式。每个 $Z_\pi^t Z_\pi=q^3P_0$，不同方向的片交于 $q^2$ 个点，所以其列空间正交。总维数 $(q^3+q^2+q+1)(q-1)=q^4-1$，得第二式。

定义 $\Sigma=\sum_\pi V_\pi V_\pi^t$。由于 $T\mathbf1=(q-1)d$，(5)–(7) 给出
$$
 \Sigma=q P_U(T^2-(q-1)^2dd^t/q^4)P_U,\qquad
 \|\Sigma\|_{\rm HS}\ll q^5 ,
$$
$$
 \boxed{\quad
 \sum_\pi \operatorname{tr}(V_\pi^t G V_\pi)
 =-\frac{(q-1)^2}{q^3}d^tGd\le -c_0 q^9 .\quad} \tag{8}
$$
其中 $\|\Sigma\|_{\rm HS}$ 也可由 $0\preceq\Sigma\preceq qP_UT^2P_U$ 直接得到。与逐项舍去重复路径相比，这里有对整个系数矩阵同时有效的误差界。以 $\|\cdot\|_*$ 表示奇异值之和，
$$
 \boxed{\quad
 \sum_\pi\|V_\pi^t\Delta V_\pi\|_*
 \le\operatorname{tr}(|\Delta|\Sigma)
 \le\|\Delta\|_{\rm HS}\|\Sigma\|_{\rm HS}\ll q^{17/2}.\quad} \tag{9}
$$
第一步把实对称 $\Delta$ 分为正负两部分，分别取迹。这个误差比 (8) 小 $q^{1/2}$ 倍。

## 4. 正比例方向各有正比例的负谱

在每一片上，片内线数 $O(q^2)$，片内好点度至多 $Cq$，由[局部折线界 §3–4](conlon_path_bounds.md)得到 $\sum_{P\in H\cap U}d_{\mathcal T,H}(P)^2\ll q^3$。所以 $\|b_H\|^2\ll q^3$。同方向各列支撑不交，故
$$
 \|V_\pi\|_{\rm op}^2\le\|B_\pi\|_{\rm op}^2\ll q^3,\qquad
 M_\pi:=V_\pi^t W V_\pi\succeq -K' q^5 I . \tag{10}
$$
由 (8)、(9)，$\sum_\pi\operatorname{tr} M_\pi\le -c_0 q^9/2$。每个方向负迹的绝对值至多 $K' q^6$，所以 $\gg_\delta q^3$ 个方向有 $\operatorname{tr} M_\pi\le -c_1q^6$。在每个这样的方向，至少 $c_2 q$ 个特征值至多 $-c_2 q^5$。

由 (9)，舍去 $O(q^{11/4})$ 个方向后，余下各有 $\|V_\pi^t\Delta V_\pi\|_*\le q^{23/4}$。去掉误差绝对特征值超过 $c_2 q^5/2$ 的子空间只损失 $O(q^{3/4})$ 维。再对系数要求 $\mathbf1^t\alpha=0$ 和 $\mathbf1^t B_\pi\alpha=0$，得到 (2)。

## 5. 将见证向量限制在两张平行片上

先在上述每个方向中选很多片对，使带重数二次型为负且两片的坐标和接近。写
$$
 s_H=\mathbf1^t b_H,\qquad \bar s_\pi=q^{-1}\sum_{H\parallel\pi}s_H .
$$
由 (7) 及 $T1_U\le(q-1)d$，
$$
 \sum_\pi\sum_{H\parallel\pi}|s_H-\bar s_\pi|^2
 =\mathbf1^t\Sigma\mathbf1\le q\|T1_U\|^2\ll q^9 . \tag{11}
$$
固定足够大的 $D$，再舍去至多 $O(q^3/D)$ 个方向，保证每个剩余方向的内和至多 $Dq^6$。同时要求每片至少有 $q^3/2$ 个 $U$ 点。这只损失 $O(q)$ 个方向，因 (7) 给出
$\sum_{\pi,H}(|U\cap H|-|U|/q)^2\le q^3|U|\le q^7$。

取 $\epsilon>0$ 稍后指定。按 $(s_H-\bar s_\pi)/q^{5/2}$ 的值将同方向的片分组。先删掉绝对值大于 $R$ 的片，每个方向损失至多 $Dq/R^2$ 个。余者在 $[-R,R]$ 取宽至多 $\epsilon$ 的区间分组。删掉大小不足 $\eta q$ 的组，再损失至多 $(2R/\epsilon+2)\eta q$ 个。先取 $R$ 大，再对给定的 $\epsilon$ 取 $\eta$ 小，使总删片数至多 $c_1 q/(4K')$。

设 $P$ 为投影到保留组内分别和为零、其余坐标为零的系数子空间。去掉的维数至多删片数加组数。由 (10) 得
$$
 \operatorname{tr}(P M_\pi)\le -c_1 q^6/2 .
$$
对每组 $J_0$，其和为零投影等于
$$
 \frac1{|J_0|}\sum_{\{H,H'\}\subset J_0}(e_H-e_{H'})(e_H-e_{H'})^t.
$$
令 $v=b_H-b_{H'}$。每个 $v^tWv\ge-2K' q^5$，这些无序对的总权重至多 $q/2$，每对权重至多 $1/(\eta q)$。所以每个方向至少有 $c_3 q^2$ 对同时满足
$$
 v^tWv\le -c_4 q^5,\qquad |\mathbf1^t v|\le\epsilon q^{5/2}. \tag{12}
$$
这里 $c_4>0$ 可独立于 $\epsilon$ 选取，$c_3$ 可以依赖 $\epsilon$。

对这样的片对，令 $u=(\mathbf1^t v/|S|)1_S$，则 $\|u\|^2\ll\epsilon^2q^2$。对任一片 $H$，有
$$
 \|A1_{U\cap H}\|^2\ll q^6.
$$
片外点 $X$ 的贡献至多 $d_X^2$，片内点的邻居数至多 $q d_{\mathcal F,H}(X)$。为避免在片内使用未经截断的度平方，可直接对片内线数 $m\ll q^2$ 计算
$\sum_{X\in H}d_{\mathcal F,H}(X)^2\le qm+m(m-1)\ll q^4$。于是 $u^t(W+Kq^2 I)u\ll\epsilon^2 q^5$，使用 $0\le W\le P_U A^2 P_U$ 的逐项界。由 (12)，$v^t(W+Kq^2 I)v\ll q^5$。对该半正定型用 Cauchy，得
$$
 (v-u)^tW(v-u)\le (-c_4+O_\delta(\epsilon))q^5 .
$$
固定 $\epsilon$ 充分小。此时 (12) 中的合格对数仍为 $\gg_\delta q^2$。

最后恢复简单图。令 $f=v-u$。对每个方向，
$$
 \sum_{\{H,H'\}\parallel\pi} vv^t=q V_\pi V_\pi^t
$$
求和遍历该方向的所有无序片对。由 (9) 的迹上界，对全体方向、全体片对有 $\sum v^t|\Delta|v\ll q^{19/2}$。对 (12) 保留的片对，$uu^t\preceq O_\delta(q^2)\Pi_\pi$，其中 $\Pi_\pi$ 是投影到 $\{1_{U\cap H}:H\parallel\pi\}$ 张成空间的正交投影。以下采用更精细的合计界
$$
 \sum_{\{H,H'\}\text{ 保留}} uu^t
 \preceq O_\delta(q^3)\Pi_\pi,\qquad
 \Pi_\pi\preceq 2P_U\left(q^{-3} Z_\pi Z_\pi^t+J/q^4\right)P_U .
$$
第一式用 $(1_{U\cap H}+1_{U\cap H'})(1_{U\cap H}+1_{U\cap H'})^t$ 被两张单片外积之和的两倍控制，每片出现至多 $q-1$ 次，系数平方为 $O(1/q)$。第二式由各片 $|U\cap H|\ge q^3/2$ 得到。

由 (7)，所有保留方向的投影和被 $2P_U(I+O(q^3)J/q^4)P_U$ 控制，其 Hilbert–Schmidt 范数为 $O(q^3)$。由 (4) 得
$$
 \sum_{\text{保留对}} u^t|\Delta|u\ll q^3 q^3 q^{7/2}=q^{19/2},\qquad
 \sum_{\text{保留对}} |f^t\Delta f|\ll q^{19/2}.
$$
故至多 $O_\delta(q^{9/2})$ 个片对因误差大于 $c_4q^5/4$ 而须删去。只有 $O_\delta(q^{5/2})$ 个方向会因此损失至少 $c_3 q^2/2$ 个片对。余下方向同时满足 (2)、(3)。

## 6. 全图的负谱维数和剩余缺口

还有一个全图结论。$G$ 至少有 $\gg_\delta q^4$ 个特征值至多 $-c q^2$。事实上由 (8)、(9) 有 $-\operatorname{tr}(W\Sigma)\gg_\delta q^9$。设 $W_-$ 是负部的绝对值，则
$$
 q^9\ll_\delta\operatorname{tr}(W_-\Sigma)
 \le \|W_-\|_{\rm HS}\|\Sigma\|_{\rm HS}\ll q^5\|W_-\|_{\rm HS}.
$$
由 (4) 每个负特征值绝对值至多 $Kq^2$，所以必须有正比例达到 $q^2$ 量级。误差矩阵 $\Delta$ 中绝对特征值超过任意固定 $\epsilon q^2$ 的维数为 $O_\epsilon(q^3)$，删去这些维度后用极小极大原理即可。

在 (2)、(3) 中，任意常数边密度对给定向量的二次型均为零。若用无环模型 $\rho(J-I)$，$0\le\rho\le1$，二次型只改变 $O(q^3)$。但一般稠密图本来就允许 $q^2$ 量级的负特征值。尚须利用 $G$ 由整条 $\mathcal F$ 线的两步路径生成，以及 $\mathcal T$ 线同时决定所有 $B_\pi$，排除 (2) 或 (3)。仅把 (8) 相加还原成路径数仍回到原有的不相交条件。

## 7. 单片版本与平行类的贡献

单片有两种结论。对一般反例，取足够小的固定 $\tau>0$，定义一个在选片之前就固定的半正定矩阵
$$
 R_\tau=(G-\tau q^3 I)_+ .
$$
它仅含 $G$ 中超过阈值的正谱，秩至多 $\|G\|_{\rm HS}^2/(\tau q^3)^2\ll_\delta q^2$。对至少 $c q^4$ 个 $H$，写 $S=H\cap U$，有 $|S|\ge q^3/2$ 且
$$
 \boxed{\quad
 f=b_H-\frac{\mathbf1^t b_H}{|S|}1_S,\qquad
 f^t(G-R_\tau)f\le -c q^5 .\quad} \tag{13}
$$
若 $\mathcal T$ 的各方向线数 $m_a$ 满足 $\sum_a m_a^2=o(q^6)$，则至少 $c q^4$ 个 $H$ 上还有
$$
 \boxed{\quad b_H^t G b_H\le -c q^5 .\quad} \tag{14}
$$
(14) 直接使用原图，但使用未减去片内均值的 $b_H$。这两处都只用单个末线组 $\mathcal T$。

### 7.1 从平行片差回到单片的精确修正

令 $p_a$ 为 $U$ 中落在 $\mathcal T$ 的某条 $a$ 向线上的点的指示向量，$d_U=P_Ud$，$\Sigma_0=\sum_H b_H b_H^t$。有
$$
 \mathcal M:=\Sigma_0-\Sigma
 =q\sum_a p_ap_a^t-\frac{q-1}{q^3}d_Ud_U^t\succeq0 . \tag{15}
$$
事实上 $\mathcal M=q^{-1}\sum_\pi (B_\pi\mathbf1)(B_\pi\mathbf1)^t$，而
$B_\pi\mathbf1=\sum_a(1_{a\subset\pi}-1/q)p_a$。每个方向落在 $q^2+q+1$ 个 $\pi$ 中，每两个不同方向同处 $q+1$ 个 $\pi$，展开即得。

这里 $\operatorname{tr}\mathcal M\ll q^6$，因为 $\sum_a\|p_a\|^2\le q|\mathcal T|$。还有
$$
 \mathbf1^t\mathcal M\mathbf1\le q^3\sum_a m_a^2\ll q^9 .
$$
后一式使用[平行对界 (5a)](conlon_full_fourier_tail.md)，它有直接的初等证明。写 $I_{ab}$ 为 $a,b$ 向线间的相交对数。不同方向时在每个平行于 $a+b$ 的二维片上一方至多一条线，否则得到四边形。故 $I_{ab}\le m_a+m_b$。给点 $X$ 赋权 $w_X=\sum_{L\in\mathcal T:L\ni X}m_{\operatorname{dir}L}$，记 $s=\sum m_a^2$。由 Cauchy，
$$
 s^2/q^2\le\sum_X w_X^2\le q\sum_a m_a^3+2|\mathcal T|s\ll q^4 s ,
$$
用了 $m_a\le q^3$。

### 7.2 截去较大的正谱后在单片消去均值

令 $D=(-Kq^2 I-G)_+$，$K$ 取 (4) 中的常数。由 $W\succeq-Kq^2 I$ 有 $\|D\|_{\rm HS}\le\|\Delta\|_{\rm HS}$，在 $G$ 的特征基中逐个比较对角元即可。置 $L=G+D-R_\tau$，则
$$
 -Kq^2 I\preceq L\preceq\tau q^3 I,\qquad
 \operatorname{tr}(L\Sigma_0)
 \le -c_0 q^9+O(q^{17/2})+O_\delta(\tau q^9).
$$
用到了 (8)、$\|D\|_{\rm HS}\|\Sigma\|_{\rm HS}\ll q^{17/2}$ 与 (15) 的迹界。先取 $\tau$ 充分小，得到 $\gg_\delta q^4$ 个 $H$ 满足 $b_H^t L b_H\le -c_5q^5$，因为由 (10) 每片负贡献至多 $O_\delta(q^5)$。数量及 $c_5$ 的下界可在足够小的 $\tau$ 范围内统一选取。

由 (11)、(15)，$\sum_H(\mathbf1^t b_H)^2\ll q^9$。故可保留上述片中至少一半，使 $|S|\ge q^3/2$ 且 $|\mathbf1^t b_H|\le C_5q^{5/2}$，其中 $C_5$ 也可独立于 $\tau$。片内均值向量 $u=b_H-f$ 满足 $\|u\|^2\ll_\delta q^2$。作用于半正定型 $L+Kq^2 I$，$u$ 的二次型至多 $O_\delta((\tau+1/q)q^5)$，$b_H$ 的至多 $O_\delta(q^5)$。与 §5 一样使用 Cauchy，取 $\tau$ 足够小，得 $f^t L f\le -c_5 q^5/2$。由 $G-R_\tau\preceq L$ 得 (13)。

### 7.3 少平行对时无需截去正谱

用 $G$ 的元素属于 $\{0,1\}$，(15) 直接给出 $\operatorname{tr}(G\mathcal M)\le q^3\sum_a m_a^2=o(q^9)$。还需控制负谱修正 $D$。为此有
$$
 \|\mathcal M\|_{\rm HS}^2\le q^2\sum_{a,b}(p_a^t p_b)^2\ll_\delta q^{10}.
$$
对角项在乘 $q^2$ 前至多 $q^2\sum m_a^2$。非对角用 $p_a^t p_b\le m_a+m_b$ 及 $\sum_b p_a^tp_b\le Cq^2m_a$，故也是 $O_\delta(q^8)$。于是 $\operatorname{tr}((G+D)\Sigma_0)\le -c_0q^9+o(q^9)$。由 $G+D\succeq-Kq^2I$ 和 (10) 取正比例的片，再用 $G\preceq G+D$ 得 (14)。事实上这里 $\sum_a m_a^2\le \gamma_\delta q^6$ 且 $\gamma_\delta$ 固定充分小也够用。

式 (13) 的固定修正量可能在某些片上很大。单靠秩为 $O(q^2)$ 无法把它放回原图。无额外条件时，§5 的双片版本保留完整的 $G$ 和零均值。

## 8. 计算核验范围

[核验脚本](../experiments/verify_parallel_slice_spectrum.py)对 $q=3,4,5,7$ 枚举全部平行片组，使用贪心样本和加入非共面四边形的阳性对照。用整数核对路径矩阵、(7)、总迹、片对差分和 (15)。阳性对照的总迹额外含有 $q\langle G,T^2\rangle$，不能使用 (8) 中假设无闭合后的简式。脚本在有线的点上保存矩阵，其他点的相关行列为零。核范数不等式使用浮点特征值计算。[输出](../notes/checks/2026-12-16-parallel-slice-spectrum.txt)中的负片对数量只检查二次型小于零，未检验渐近量级。阳性对照中也存在这样的负片对。
