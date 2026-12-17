# 原图上的单片负二次型与预先指定的正交约束

2026-12-16 · 一般反例的候选推论，待独立复核。接续[平行切片谱稿](conlon_parallel_slice_spectrum.md)，保持其中的固定简单图，允许任意平行类大小。这里修改片内向量，最终二次型使用完整的原图。

## 1. 定理

设 $V=\mathbb F_q^4$，$\mathcal L$ 是至少 $\delta q^4$ 条仿射线的无四边形族，$\delta>0$ 固定。取 $U=\{P:d_P\le Cq\}$，$C=C_\delta$ 足够大。若原线的两个不交子族 $\mathcal F,\mathcal T$ 满足
$$
 \sum_{P\in U}d_{\mathcal F}(P)d_{\mathcal T}(P)\ge c_0 q^6 ,
$$
定义简单图 $G$ 的边为 $U$ 内不同点对 $P,Q$，要求 $PQ\notin\mathcal L$ 且存在经两条不同的 $\mathcal F$ 线从 $P$ 到 $Q$ 的折线。中点可任意，重边只计一次，矩阵在 $U$ 外补零。这种分组总能由随机二分取得。下文常数可依赖 $\delta,C,c_0$。

每个三维仿射片 $H$ 取
$$
 b_H(P)=1_{U\cap H}(P)\big(d_{\mathcal T,H}(P)-d_{\mathcal T}(P)/q\big).
$$
设 $Z$ 是预先给定的实矩阵，行对应 $V$，列为支撑在 $U$ 的正交单位向量，列数 $m\le q^{1/2}$，满足
$$
 \max_{P\in U}\sum_{i=1}^m |Z_{Pi}|^2\le C_1 q^{-7/2}. \tag{1}
$$
允许 $Z$ 依赖线族与分组，固定 $C_1$。例如可只取归一化常数向量 $1_U/\sqrt{|U|}$，或取至多 $\sqrt q$ 个坐标均为 $O(q^{-2})$ 的正交单位向量。

**结论。** 对至少 $c q^4$ 个片 $H$，有实向量 $f_H$ 满足
$$
 \boxed{\quad
 \operatorname{supp} f_H\subseteq U\cap H,\qquad
 Z^t f_H=0,\qquad
 \|f_H-b_H\|_2\ll q^{149/100},\qquad
 f_H^tG f_H\le -c q^5 .
 \quad} \tag{2}
$$
这里 $\|b_H\|_2\ll q^{3/2}$，在 (2) 的片上还能得到 $\|f_H\|_2,\|b_H\|_2\asymp q^{3/2}$，见 §7。特别是选取常数列后，单个诱导子图在均值为零的空间上有至多 $-c' q^2$ 的 Rayleigh 商，减去任意常数边密度不改变这个商。结论是对每个 $Z$ 都有许多片，片集可以依赖 $Z$。未声称同一个片上有 $\sqrt q$ 维的负子空间。

## 2. 输入与需要控制的均值

令 $P_U$ 表示投影到 $U$，$A$ 为 $\mathcal F$ 的全空间无自环点邻接矩阵，$A_0=P_U A P_U$。记 $W$ 为带重数的 $\mathcal F$ 折线矩阵，端点在 $U$，允许端点直接相邻，$\Delta=W-G$。由[平行切片谱稿 (4)–(5)](conlon_parallel_slice_spectrum.md)，
$$
 W\succeq-K_0q^2I,\qquad \|\Delta\|_{\rm HS}\ll q^{7/2},\qquad
 \|A^2\|_{\rm HS}\ll q^4.
$$
其中 $\|\cdot\|_{\rm HS}$ 是元素平方和的平方根。对实对称矩阵 $Y$，记 $|Y|$ 及 $Y_+$ 分别按特征值取绝对值及正部。令
$$
 D=(-K_0q^2I-G)_+,\qquad K=K_0+1,\qquad
 L_0=G+D+Kq^2 I .
$$
在 $G$ 的特征基中逐个比较 $W$ 的对角元，得 $\|D\|_{\rm HS}\le \|\Delta\|_{\rm HS}$。还有
$$
 L_0\succeq q^2 I,\qquad
 \max_P (L_0)_{PP}\ll q^2,\qquad \|L_0\|_{\rm op}\ll q^4.
$$
对角界用 $D\preceq G^2/(K_0q^2)$ 和简单图的度上界。

写 $\Sigma_0=\sum_H b_H b_H^t$。对每个三维方向 $\pi$，令 $\bar b_\pi$ 为对应 $q$ 个 $b_H$ 的平均，定义
$$
 \Sigma=\sum_\pi\sum_{H\parallel\pi}(b_H-\bar b_\pi)(b_H-\bar b_\pi)^t,\qquad
 \mathcal M=\Sigma_0-\Sigma=q\sum_\pi\bar b_\pi\bar b_\pi^t .
$$
[平行切片谱稿 (8)、(10)、(15) 和 §7.3](conlon_parallel_slice_spectrum.md)给出
$$
 \operatorname{tr}(G\Sigma)\le-c_2q^9,\quad
 \|\Sigma\|_{\rm HS}+\|\mathcal M\|_{\rm HS}\ll q^5,\quad
 \operatorname{tr}\mathcal M\ll q^6,\quad
 \|b_H\|^2\ll q^3 . \tag{3}
$$
若 $p_a$ 是 $U$ 中落在 $\mathcal T$ 的某条 $a$ 向线上的点的指示向量，则
$$
 0\preceq\mathcal M\preceq q\sum_a p_ap_a^t .
$$
障碍是 $\operatorname{tr}(G\mathcal M)$ 可能达到 $q^9$。下面用整线计数证明，这一量的正贡献可以由比 $q^2$ 维小得多的空间吸收。

## 3. 平行末线与首线的交点

令 $N$ 为点与 $\mathcal F$ 线的关联矩阵，行限制到 $U$ 并在其他位置补零。则
$$
 NN^t=A_0+P_U\operatorname{diag}(d_{\mathcal F})P_U,\qquad A_0\succeq-Cq I.
$$
有
$$
 \boxed{\quad \sum_a\|N^t p_a\|^2\ll q^6,\qquad
 \operatorname{tr}\big((A_0+Cq I)\mathcal M\big)\ll q^7 .\quad} \tag{4}
$$
第一式逐条 $\mathcal F$ 线 $J$ 数它在 $U$ 中与 $a$ 向 $\mathcal T$ 线的交点。对角部分至多 $\sum_U d_P^2\ll q^6$。不同交点对应两条不同的平行末线，因为 $J$ 本身不在 $\mathcal T$ 中。两条平行线可以有多条在其中一端共点的横截线，须计入其重数。对每个平面和方向 $a$，设其内有 $r\ge2$ 条 $a$ 向末线、$s$ 条横截首线。由[平面引理](conlon_path_bounds.md)，$r\ge3$ 时 $s\le1$。$r=2$ 且 $s\ge2$ 时所有首线必同过其中一条末线上的点 $Y$，另一条末线为例外线。此时每条首线与过 $Y$ 的那条末线构成一对相交线，唯一确定该平面和方向 $a$。这些相交对在所有这样的平面与方向上不重复，故这部分 $\sum 2s\ll q^6$。$s\le1$ 的平面按平行对求和，由[平行对界 (5a)](conlon_full_fourier_tail.md)得 $O(q^6)$。第二式用 $A_0+Cq I\succeq0$、$\sum_a\|p_a\|^2\ll q^5$ 和 §2 的均值上界。

取 $\eta=q^{-7/50}$，令 $A_s$ 只保留 $A_0$ 中不超过 $\eta q^2$ 的特征值。对 $x\in[-Cq,\eta q^2]$，$x^2\le \eta q^2(x+Cq)+C^2 q^2$。因此
$$
 \operatorname{tr}(A_s^2\mathcal M)\ll \eta q^9+q^8 . \tag{5}
$$
被去掉的正特征值数至多 $O(\eta^{-4})$，因为 $\operatorname{tr}A_0^4\le\operatorname{tr}A^4\ll q^8$。

## 4. 全空间中点的处理

将中点按原度分成 $U$、$U_m=\{Cq<d_X\le q^{29/10}\}$ 和 $U_b=\{d_X>q^{29/10}\}$ 三部分，设
$$
 B_i=P_U A P_{U_i} A P_U\qquad (i=m,b).
$$
同线折返矩阵是各首线的无自环完全图邻接矩阵平方之和，半正定。因此
$$
 W\preceq P_U A^2P_U=A_0^2+B_m+B_b .
$$
只需如下粗估计
$$
 \operatorname{rank} B_b\ll q^{1/5},\qquad \|B_m\|_{\rm HS}=o(q^4). \tag{6}
$$
首项用 $\sum d_X^2\ll q^6$。由[高点尾界 §2](conlon_b2_round3.md)取 $C$ 足够大，倍增求和得
$$
 \sum_{U_m}d_X^2\ll q^{11/2}\log q+q^{59/10}=o(q^6),\qquad
 \sum_{U_m}d_X\ll q^{9/2}+q^3\log q .
$$
非退化折线部分的元素和至多 $q^2\sum_{U_m}d_X^2$，多计项的平方和用全族同端点碰撞界 $O(q^7)$，故其平方和 $o(q^8)$。同线不同端点部分的平方和至多 $q^2\sum_{J\in\mathcal F}|J\cap U_m|^2\le q^3\sum_{U_m}d_X$。对角部分元素和至多 $q\sum_{U_m}d_X$，最大元素 $O(q^2)$，也满足所需界。

## 5. 哪些正谱需要消去

加入指定约束的半正定项，置
$$
 L=L_0+q^{21/4}ZZ^t,\qquad
 P=1_{(q^{37/10},\infty)}(L),\qquad Q=I-P .
$$
这里 $P$ 是相应特征空间的正交投影。由 (1)，$L_{XX}\ll q^2$。$G,D,Z$ 都支撑在 $U$ 上，故 $P$ 的像也支撑在 $U$ 上。由 $\|G\|_{\rm HS}\ll q^4$，$L_0$ 的这个高谱部分维数至多 $O(q^{8-74/10})$，因为 $D$ 只抬高过负的特征值。加上秩至多 $q^{1/2}$ 的项后仍有
$$
 r:=\operatorname{rank}P\ll q^{3/5}.
$$
记 $L_s=QLQ$，有 $0\preceq L_s\preceq L$，$\|L_s\|_{\rm op}\le q^{37/10}$。关键估计是
$$
 \boxed{\quad \operatorname{tr}(L_s\mathcal M)=o(q^9).\quad} \tag{7}
$$

把 $A_0^2$ 分成 $A_s^2$ 和余下的大谱部分。由 §4，
$$
 0\preceq L_s\preceq L\preceq Y+R,\qquad
 Y=A_s^2+B_m+|\Delta|+D+Kq^2 I,\qquad
 R=(A_0^2-A_s^2)+B_b+q^{21/4}ZZ^t .
$$
这里 $Y,R$ 均半正定，$\operatorname{rank} R\ll q^{14/25}+q^{1/5}+q^{1/2}\ll q^{14/25}$。由于 $L_s-Y$ 在 $\ker R$ 上二次型非正，它的正部秩至多 $\operatorname{rank}R$，算子范数至多 $\|L_s\|_{\rm op}$。所以
$$
 \operatorname{tr}(L_s\mathcal M)\le\operatorname{tr}(Y\mathcal M)
 +q^{37/10}\sqrt{\operatorname{rank}R}\,\|\mathcal M\|_{\rm HS}
 \le \operatorname{tr}(Y\mathcal M)+O(q^{8.98}).
$$
在 $Y$ 中，$A_s^2$ 的贡献由 (5) 为 $o(q^9)$，$Kq^2 I$ 的贡献 $O(q^8)$，而 $D,|\Delta|,B_m$ 合计贡献由 (3)、(6) 和 Hilbert–Schmidt 不等式也为 $o(q^9)$。这证明 (7)，无需同时对角化这些矩阵。

## 6. 先在全空间取负值，再把向量放回单片

由于 $L_s-L_0=q^{21/4}ZZ^t-PLP$，其正部秩至多 $m$，算子范数至多 $q^{37/10}$。这里不要求 $Q$ 和 $L_0$ 交换。于是
$$
 \operatorname{tr}(L_s\Sigma)\le
 \operatorname{tr}(L_0\Sigma)+q^{37/10}\sqrt m\,\|\Sigma\|_{\rm HS}
 \le K q^2\operatorname{tr}\Sigma-c_2 q^9+o(q^9).
$$
用到 $\operatorname{tr}(D\Sigma)=O(q^{17/2})$。再用 (7)，得
$$
 \sum_H b_H^t (L_s-Kq^2 I)b_H
 \le -c_2 q^9+o(q^9) . \tag{8}
$$
每片左端项至少 $-O(q^5)$，故 $\gg q^4$ 个片各自有 $b_H^t(L_s-Kq^2 I)b_H\le-c_3q^5$。

记 $P_H$ 为坐标投影到整个 $H$。我们用支撑在 $U\cap H$ 的向量
$$
 y_H=b_H-qP_H P b_H=Qb_H-e_H,\qquad
 e_H=(qP_H-I)P b_H .
$$
为了使这次替换在 $L$ 下代价小，先由 (3) 得
$$
 \sum_H\|P b_H\|^2\le \sqrt r\,\|\Sigma_0\|_{\rm HS}\ll q^{53/10}.
$$
由仿射片正交恒等式 $\sum_H(1_H-q^{-1}\mathbf1)(1_H-q^{-1}\mathbf1)^t=q^3(I-\mathbf1\mathbf1^t/q^4)$，逐元素相乘得
$$
 \sum_H(qP_H-I)L(qP_H-I)=q^5\operatorname{diag}(L)-q L .
$$
这里 $\operatorname{diag}(L)$ 只保留对角。故
$$
 \sum_H\operatorname{tr}\big(P(qP_H-I)L(qP_H-I)P\big)
 \ll q^7 r\ll q^{38/5}.
$$
舍去 $o(q^4)$ 个片后，逐片有
$$
 \|P b_H\|^2\le q^{1.34},\qquad
 \operatorname{tr}\big(P(qP_H-I)L(qP_H-I)P\big)\le q^{3.64}.
$$
因此 $e_H^t L e_H\le q^{4.98}$，$\|e_H\|^2\le q^{2.98}$。在保留的负值片上，$(Q b_H)^t L (Q b_H)=b_H^t L_s b_H\ll q^5$。对半正定型 $L$ 用 Cauchy 得
$$
 y_H^t L y_H=b_H^t L_s b_H+o(q^5),\qquad
 \|y_H-b_H\|\ll q^{1.49}.
$$
从而考虑 $Kq^2 I$ 的变化后仍有
$$
 y_H^t (L_0-Kq^2 I)y_H\le -c_3 q^5/2,\qquad
 \|Z^t y_H\|^2\ll q^{-1/4}. \tag{9}
$$
后一式用 $L_0\succeq0$ 和 $L$ 中 $q^{21/4}$ 倍的项。

## 7. 片内精确正交化

由相同的片正交恒等式，对 $Z$ 任两列的逐点乘积求和，得
$$
 \sum_H \|q Z^t P_H Z-I_m\|_{\rm HS}^2
 \le q^5 \sum_X\left(\sum_i Z_{Xi}^2\right)^2
 \le C_1q^{5-7/2}m\le C_1 q^2.
$$
因此舍去 $O(q^2)$ 个片后，每片都有 $Z^t P_H Z\succeq I_m/(2q)$。在这些片上令
$$
 u_H=P_H Z(Z^tP_H Z)^{-1} Z^t y_H,\qquad f_H=y_H-u_H.
$$
若 $m=0$，约定 $u_H=0$。支撑与正交条件均成立，且由 (9)
$$
 \|u_H\|^2\le 2q\|Z^t y_H\|^2\ll q^{3/4},\qquad
 u_H^t L_0 u_H\ll q^{19/4}.
$$
在 $L_0$ 下再用 Cauchy，$K q^2 I$ 的变化也为 $o(q^5)$。由 $G\preceq L_0-Kq^2 I$ 与 (9) 得 (2)。实际上保留了 $f_H^t(L_0-Kq^2 I)f_H\le-c q^5$，而 $L_0-Kq^2 I\succeq-K_0q^2 I$，所以 $\|f_H\|^2\gg q^3$。由 (2) 知 $\|b_H\|$ 同阶，改动的相对二范数为 $O(q^{-1/100})$。

## 8. 与猜想的距离

这是关于每个一般正密度反例的必要条件。它保留完整的简单图和单片支撑，可以预先消掉一批均匀分布的全空间向量。$f_H$ 相对 $b_H$ 的改动在二范数尺度上小于 $q^{3/2}$，但大正特征值会放大改动，故仍不能由此推出 $b_H^tG b_H$ 自身为负。

若能证明任何这样的整线族都有某个满足 (1) 的约束空间，使除 $o(q^4)$ 个片外的诱导子图在相应正交补上的最小 Rayleigh 商至少为 $-o(q^2)$，即可矛盾。这是充分条件，尚未证明。特别地，(2) 没有给出单个 $H$ 上的负特征值数目下界超过一维。


## 9. 有限核验

[核验脚本](../experiments/verify_single_slice_spectrum.py)在 $q=3,4,5,7$ 上分别使用无四边形样本和两条平行末线加 $q$ 条共点首线的平面样本。后一种有 $2q$ 个带横截首线的有序平行对，说明不能对每对平行线只计一条横截线。脚本直接枚举该计数，以整数核对切片正交公式，以浮点数核对正部秩界、投影误差及片内正交化等式。[输出](../notes/checks/2026-12-16-single-slice-spectrum.txt)中的负值次数仅表示符号，没有测试渐近常数或相对误差指数。
