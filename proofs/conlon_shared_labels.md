# 跨片选线的实秩下界与相交对下界

2026-12-16 · 候选证明，待独立复核。问题来自[第四轮的离散切片缺口](../notes/conlon_round4.md)。借用了相邻最大流项目中“把请求放在同一矩阵、控制共享部分与例外”的思路。下文的谱比较直接推导，不依赖该项目的算法结论。

## 1. 结论

令 $\mathcal L$ 为 $\mathbb F_q^4$ 中无直线四边形的线族，$\mathcal H$ 为全部仿射三维超平面。记 $\mathcal L_H=\{L\in\mathcal L:L\subset H\}$。允许三角形。令 $Z$ 为实矩阵，行标为 $H$，列标为 $L$。在 $L\subset H$ 的位置要求 $|Z_{HL}|\le 1$，其余位置任填。对每片记
$$
z_H=(Z_{HL})_{L\in\mathcal L_H},\qquad
\Delta_H(z)=\frac{(\sum_L z_L)^2}{q^2}-
\frac1q\sum_{L\sim N}z_L z_N.
$$
此处求和均限在该片，$\sim$ 按**有序**不同线有限相交计数。$\|Z\|_*$ 为奇异值之和，$\|Z\|_F$ 为 Frobenius 范数。

**定理。** 若 $\sum_H(\Delta_H(z_H))_+\ge\delta q^6$，$\delta>0$ 固定，则充分大的 $q$ 上
$$
\begin{array}{c|c|c}
 & \|Z\|_*\ \text{下界} & \|Z\|_F=O(q^4)\ \text{时的实秩下界} \\\hline
\text{一般方向} & \gg_\delta q^{17/4} & \gg q^{1/2}\\
\text{每个所用方向至少有 }\eta q^2\text{ 条线} & \gg_{\delta,\eta} q^{9/2}&\gg q
\end{array} \tag{1}
$$
一般方向用 [v10](routeA_v10_general_plane_concentration.md) 的定性平面集中上界 $\sum_X b_X=o(q^5)$，$b_X$ 为过 $X$ 的最大共面线束大小。重方向只用[方向三阶矩](conlon_b2_round3.md)与基本计数。秩的结论由 $\|Z\|_*\le \sqrt{\operatorname{rank}Z}\|Z\|_F$ 得到。全矩阵有界足以保证 Frobenius 条件。没有要求 $Z$ 的因子来自有限域上的多项式。

**例子。** 若正比例片各挑出 $\ge c q^2$ 条线，内部无序有限相交对只有 $o(q^3)$ 个，取其指示为 $z_H$，其余片可任意选。每个目标片 $\Delta_H\ge(c^2-o(1))q^2$。无论怎样填片外位置，(1) 均适用。若每片从同一个全局划分中任取若干类且只看落在该片的线，则秩不超过类别数。由此排除一般方向的 $o(\sqrt q)$ 类和重方向的 $o(q)$ 类，即便每片有指数多种选法。对近二部图，也可用两色的 $\pm1$ 标签，使负相关直接贡献正缺口。

还允许用有界的预测值代替真实片内标签，只要全部关联位置的平方误差和为 $o(q^6)$，见 §5。**§6 进一步证明，一般方向的 $\Omega(\sqrt q)$ 实秩下界对任意片外实数补全都成立。**

## 2. 使全局图近似半正定，同时限制单个平面中的邻居数

下文记 $N=|\mathcal H|=q(q^3+q^2+q+1)$，$Q=q^2+q+1$，$p=Q/N$，$\rho=(q+1)/Q$。每线属 $Q$ 片，共面不同线对属 $q+1$ 片，异面线对属唯一一片。由[基本界](conlon_path_bounds.md)，$|\mathcal L|=O(q^4)$，每片线数 $O(q^2)$，全局相交对 $O(q^6)$。特别地，全片相交矩阵 $A_H^{\rm all}$ 满足 $A_H^{\rm all}+qI\succeq0$，因为它是点线关联的 Gram 矩阵减去 $qI$。所以 $(\Delta_H)_+\ll q^2$，假设给出 $\gg_\delta q^4$ 个缺口 $\gg_\delta q^2$ 的片。

固定小常数 $\epsilon>0$，最终只需相对 $\delta$ 充分小。以下截断对所有片同时进行。

1. 删去大小超过 $Kq^2$ 的方向类，再删去全局有限相交度超过 $Kq^2$ 的线。取 $K=K(\epsilon)$ 足够大，总删线 $\le\epsilon q^4$。前一项用[方向截断](conlon_slice_reduction.md)的 $O(q^4/\sqrt K)$ 界，后一项用总相交对数。余族中每条线的共面邻居数 $O_K(q^2)$。
2. 只用原点度 $d_X\le Cq$ 的有限点作交点。取足够大的绝对常数 $C$，由[高点尾界 (1)](conlon_b2_round3.md) 按倍增阈值 $d\ge Cq$ 求和，未用点上的原关联数 $\ll\sum_d(q^{11/2}/d+q^3)=O(q^{9/2}+q^3\log q)=o(q^5)$。若有符号，删高点相交项时用每个点的有序和 $\ge-\sum_{L\ni X}z_L^2$，不用假定删边使缺口增大。
3. 在余族中，对上一步保留的相交边，若两线张成的仿射平面内余线数 $>T$，将该边记为待删。一般情形取 $T=\lceil A_0\sqrt q\rceil$，$A_0$ 只依赖 $C$。重方向情形取充分大常数 $T=T(\epsilon,\eta,K)$。两种情形都可使待删边数至多 $\epsilon^2q^6$，详见下段。
4. 再删去参与超过 $\epsilon q^2$ 条待删边的线，总数 $\le 2\epsilon q^4$。在最后的线集 $\mathcal A$ 上去掉剩余待删边。记所得对称邻接矩阵为 $A$，其片内限制为 $A_H$，每条线在任一过它平面内的图邻居数至多 $T$。$A$ 的最大度至多 $Cq^2$。

**第 3 步。** 用[平面引理](conlon_path_bounds.md)，每个这样的平面除至多一条例外线外都是一个线束。平面线数 $m_\Pi$ 满足 $\sum_{\Pi:m_\Pi\ge2}m_\Pi^2\ll_K q^6$，因为每对共面线只确定一个平面。涉及例外线的损失为 $O_K(q^6/T)$，也处理了平行主束。重方向下，方向直线 $\ell$ 上有 $r_\ell$ 个原方向，则有限主束大小至多 $r_\ell$，每个 $\ell$ 只对应 $q^2$ 个平移平面。由 $\sum_\ell r_\ell^3\ll_\eta q^4$，大有限主束损失 $O_\eta(q^6/T)$。

一般方向下，固定被保留的 $X$，有 $d_X\le Cq$。所有中心为 $X$ 的大主束各含至少 $T$ 条线，两束至多交一线。记总大小 $J$，束数 $\le J/T$，对每条过点线的束重数用 Cauchy 得 $J^2\le d_X(J+(J/T)^2)$。取 $A_0^2\ge 2C$，则 $J\le 2d_X$。该点损失至多 $O(d_X b_X)$，求和为 $o_C(q^6)$。这里用的是所有原方向的定性平面集中界。

**全局下界。** 对 $L\in\mathcal A$ 记 $h_L$ 为该线上保留点数除以 $q$，有 $0\le h_L\le1$，$\sum(1-h_L)\le\epsilon q^4$。点线关联矩阵取保留点作行，其列和为 $qh_L$，至多 $q^4$ 行。Gram 矩阵由 Cauchy 下界为 $q^{-2}hh^\top$。扣掉至多 $qI$ 的对角和最大度至多 $\epsilon q^2$ 的待删边，得
$$
A\succeq q^{-2}hh^\top-(q+\epsilon q^2)I.
$$
故下列两个实对称算子中的第一个半正定，第二个定义在片内。
$$
C_*=\frac\rho q(A-q^{-2}hh^\top)+\xi I,\qquad
D_H=\frac{A_H}{q}-\frac{\rho}{p q^3}h_Hh_H^\top+\xi I,
\qquad \xi=\rho(1+\epsilon q). \tag{2}
$$
这里 $h_H$ 是 $h$ 的片内限制。注意 $\rho/(p q^3)=(1+O(q^{-1}))/q^2$ 且 $\xi=O(q^{-1}+\epsilon)$。

## 3. 同一个向量在所有片中的作用误差

以 $R_H$ 表示从 $\mathcal A$ 限制到 $\mathcal A_H$ 的矩阵。令
$$
E_H=D_H R_H-R_H C_* .
$$
对每个全局实向量 $f$，有
$$
\boxed{\sum_H\|E_H f\|_2^2\ll_{\epsilon} qT\|f\|_2^2.} \tag{3}
$$
这里只需估计相交矩阵和秩一项，平移项自动抵消。

固定 $L$，过它的平面和三维片分别是 $\mathrm{PG}(2,q)$ 的点和直线。在每个平面放权 $w_\Pi=\sum_{M\subset\Pi} A_{LM}f_M$。射影平面方差恒等式给出
$$
\sum_{H\supset L}\left|\sum_{\Pi\subset H}w_\Pi-\rho\sum_\Pi w_\Pi\right|^2
\le q\sum_\Pi |w_\Pi|^2\le qT\sum_M A_{LM}|f_M|^2.
$$
除以 $q^2$ 再对 $L$ 求和，由最大度 $O_C(q^2)$ 即得该部分。

令 $u_L=h_L f_L$。由线对所属片数，
$$
\sum_H\left|\sum_{L\subset H}u_L-p\sum_L u_L\right|^2
=(Q-1)\sum_L u_L^2+q\!\!\sum_{L\ne M\ {\rm 共面}}u_Lu_M
 +(1-Q^2/N)(\sum_Lu_L)^2
\ll_K q^3\|f\|_2^2.
$$
最后一项非正，共面有序和由最大共面度控制。乘以 $(\rho/(pq^3))^2\max_H\|h_H\|_2^2=O(q^{-2})$，得到秩一项的贡献 $O_K(q)\|f\|_2^2$。证毕。

## 4. 把负谱变成矩阵的对偶证书

这里借鉴[最大流简稿 §3 的权重估计](../../Directed-All-Pairs-Max-Flow/paper_new/concise_sections/03-hybrid-ipm.tex)中只考察最坏对象的做法。片内的负特征向量可以各不相同。选择一个全局最坏的向量，使展开式中难控的交叉项自动同号。

取任意固定 $\tau>0$，记 $P_H$ 为 $D_H$ 在特征值 $\le-\tau$ 上的正交投影。令
$$
X_H=-D_HP_H\succeq0,\qquad S_H=X_H^{1/2},\qquad
W=\sum_H R_H^\top X_H R_H .
$$
取 $W$ 最大特征值 $\lambda$ 的单位特征向量 $f$。由 (3) 及 $P_HE_H=-X_H R_H-P_H R_H C_*$，
$$
\begin{aligned}
C_\epsilon qT&\ \ge\ \sum_H \|P_HE_H f\|_2^2\\
&=\sum_H\|X_H R_H f\|_2^2+\sum_H\|P_H R_H C_* f\|_2^2
+2\langle W f,C_* f\rangle\\
&\ge \tau\lambda+2\lambda\langle f,C_* f\rangle
\ge \tau\lambda .
\end{aligned} \tag{4}
$$
这里用到 $X_HP_H=X_H$、$X_H^2\succeq\tau X_H$。两个半正定矩阵的乘积通常不能直接判定二次型的符号，取极值向量避免了这一问题。因此对任意 $g$ 同时有
$$
\sum_H\|S_H R_H g\|_2^2=\langle g,Wg\rangle
\ll_{\epsilon} (qT/\tau)\|g\|_2^2. \tag{5}
$$

设有 $\gg_\delta q^4$ 个片，使 $y_H$ 为片内所选标签在 $\mathcal A_H$ 上的限制，且
$$
-y_H^\top D_H y_H\gg_\delta q^2. \tag{6}
$$
因为 $\|y_H\|_2^2\ll q^2$，取充分小的固定 $\tau=\tau(\delta)$ 后，$\|S_H y_H\|_2\gg_\delta q$。在这些片上定义矩阵 $B$ 的行
$$
B_{H,\cdot}=\frac{(S_H y_H)^\top}{\|S_H y_H\|_2}S_H R_H ,
$$
其他片行填零，删掉的列亦补零。由 (5) 得 $\|B\|_{\rm op}\ll_{\epsilon,\tau}\sqrt{qT}$。每行只在实际关联处有支撑，因此任意片外补全都有
$$
c_\delta q^5\ \le\ \langle B,Z\rangle_F
\le \|B\|_{\rm op}\|Z\|_*.
$$
最后一步可直接对 $Z$ 作奇异值分解。由此 $\|Z\|_*\gg q^{9/2}/\sqrt T$，正是两种指数。

## 5. 核对截断与预测误差

证明原假设足以推出 (6)。设 $y_H$ 是真实标签的限制。下面各项合计给出
$$
\sum_H\big(\Delta_H(z_H)+y_H^\top D_H y_H\big)_+
\ \ll\ (\epsilon+o(1))q^6. \tag{7}
$$
隐常数与 $\epsilon$ 无关，$o(1)$ 可依赖它。计算如下。

* 高点上每个片的相交有序和不小于该点所用线数的负值。故去掉高点的单侧代价至多 $Q\,o(q^5)/q=o(q^6)$，利用每个点线关联随线重复 $Q$ 次。
* 在低点上删至多 $3\epsilon q^4$ 条原线，每线只涉及 $O(Cq^2)$ 个邻居。每个相交对随片重复 $q+1$ 次，故除以 $q$ 后损失 $O(\epsilon q^6)$。同理去掉待删边的代价 $O(\epsilon^2 q^6)$。
* 将 $\sum z_L$ 换成 $\sum h_L y_L$，逐片绝对误差之和至多 $Q(3\epsilon q^4+\sum(1-h_L))$。两个和本身均为 $O(q^2)$，先作平方差再除以 $q^2$ 的总损失为 $O(\epsilon q^6)$。系数替换只花费 $O(q^5)$。最后，$\xi\sum_H\|y_H\|^2\ll(\epsilon+q^{-1})q^6$。

因此取足够小的固定 $\epsilon$，在原来缺口 $\gg_\delta q^2$ 的片中至少保住一半，可用 (6)。这一步不需要两批任意正比例片有交集。

**容许预测误差。** 若预测的关联值也在 $[-1,1]$ 且与真实值的总平方误差为 $o(q^6)$，只需在 (7) 右侧另加 $o(q^6)$，并在 (6) 和证书中使用预测值。事实上，记 $g_{LH}$ 为 $A_H$ 的片内度，用 §3 的相交项方差取 $f=\mathbf1$ 得
$$
\sum_{H,L\subset H}g_{LH}^2
\ll q^2\cdot qT|\mathcal A|+Q\rho^2\sum_L(\deg_A L)^2\ll_\epsilon q^8 .
$$
故预测误差 $e_{HL}$ 导致相交项总误差至多 $2\sum g_{LH}|e_{HL}|/q=o(q^6)$。其余项由 $\sum |e_{HL}|=o(q^6)$ 得到。证毕。

## 6. 用杠杆分数去掉片外数值限制

**加强。** 在 (1) 的缺口假设下，每个实补全均满足
$$
\boxed{\operatorname{rank}_{\mathbb R} Z\gg_\delta\sqrt q,}
$$
即使没有任何片外数值上界。重方向下本节也给出这个无条件秩界，若要使用 (1) 中更强的 $\gg q$ 仍需 Frobenius 条件。此处的思路来自[最大流稿的正则权重](../../Directed-All-Pairs-Max-Flow/paper_new/concise_sections/03-hybrid-ipm.tex)，下面单独证明所需的静态版本。

反设沿一列 $r=\operatorname{rank}Z=o(\sqrt q)$，$r\ge1$。写 $Z_{HL}=a_H^\top v_L$，向量维数 $r$。先固定任意小的常数 $\alpha>0$。如 §2 第 1 步，暂时舍弃 $\le\alpha q^4$ 条线，其余线每条的共面度为 $O_\alpha(q^2)$。以下 $L$ 只遍历这些余线。置 $\theta=r/(\alpha q^4)$。

**静态降权。** 存在 $0\le w_L\le1$，使得
$$
G=\sum_L w_L v_Lv_L^\top,\qquad
w_L v_Lv_L^\top\preceq\theta G,\qquad
\#\{L:w_L<1\}\le r/\theta . \tag{8}
$$
对 $\nu>0$，在 $0<w_L\le1$ 上最小化
$$
\log\det(\nu I+\sum_L w_L v_Lv_L^\top)-\theta\sum_L\log w_L .
$$
因第一项有下界且任一权重趋零时第二项趋无穷，存在最小点。对 $\log w_L$ 求偏导，得
$\sigma_L=w_L v_L^\top(\nu I+G)^{-1}v_L\le\theta$，
且 $w_L<1$ 时取等号。又 $\sum_L\sigma_L=\operatorname{tr}(G(\nu I+G)^{-1})\le r$。由 Cauchy，$w_Lv_Lv_L^\top\preceq\theta(\nu I+G)$。固定 $q$，令 $\nu\downarrow0$ 并取收敛子列，矩阵序和严格降权的个数上界均保留，得到 (8)。这里允许极限权重为零。

**让切片同时检验整个列空间。** 在 $G$ 的像空间上取逆平方根，令 $b_L=\sqrt{w_L}G^{-1/2}v_L$，零权重时直接取零向量。则
$$
\sum b_Lb_L^\top=I,\qquad \|b_L\|^2\le\theta,\qquad
\sum_L\|b_Lb_L^\top\|_F^2\le\theta r.
$$
将 §3 第二个方差界逐矩阵元素相加，得到
$$
\frac1N\sum_H\left\|p^{-1}\sum_{L\subset H}b_Lb_L^\top-I\right\|_F^2
\ll_\alpha\frac{q^3\theta r}{Np^2}
\ll_\alpha r^2/q=o_\alpha(1). \tag{9}
$$
故除 $o_\alpha(q^4)$ 片外，均有 $\sum_{L\subset H}w_Lv_Lv_L^\top\succeq(p/2)G$，在核上也成立。这是对每个好片同时控制所有向量，故可将依赖于片的 $a_H$ 代入。只用关联位置的有界性就有
$$
\sum_{L:w_L=1}Z_{HL}^2\le a_H^\top G a_H
\le \frac2p \sum_{L\subset H} w_L Z_{HL}^2\ll q^4 .
$$
关键是先用包括降权列在内的局部观测作检验，最后才舍弃降权列。若一开始把大杠杆分数的列直接删光，剩余矩阵的杠杆分数可能重新变大。

**完成。** 将暂舍列、降权列和例外行全部置零，得到 $\widetilde Z$。秩至多 $r$，$\|\widetilde Z\|_F\ll q^4$，在关联位置至多改变
$2\alpha q^4 Q+o_\alpha(q^4)O(q^2)$
个值。取 $\alpha\to0$ 足够慢即可使总平方误差 $o(q^6)$。具体地，对 $\alpha=1/j$ 依次取后续样本使例外片比例至多 $1/j$，只要子列上的矛盾即可。于是 §5 的预测误差版本和 (1) 给出 $r\gg_\delta\sqrt q$，矛盾。该论证也容许最初矩阵在关联位置作有界的 $o(q^6)$ 总平方误差预测。

## 7. 使用范围与缺口

* 若每片选取 $s_H$ 条线组成集合 $S_H$，指示矩阵的实秩为 $o(\sqrt q)$，或矩阵满足一般方向的 $\|Z\|_*=o(q^{17/4})$ 或重方向的 $o(q^{9/2})$，则有
$$
\sum_H \left(\frac{s_H^2}{q}-2I(S_H)\right)_+=o(q^7).
$$
  以往的逐线方差可直接处理同一个全局子族。这里支持不同片根据共享数据选出不同的子族，亦允许 $o(q^6)$ 个关联位置发生有界错误。
* 设每条线有相同格式的实向量 $v_L$、每片有自己的 $u_H$，预测是 $\langle u_H,v_L\rangle$。由 $\|UV^\top\|_*\le\|U\|_F\|V\|_F$，即使维数任意，只要两类向量的均方根长度之积为 $o(q^{1/4})$（重方向 $o(\sqrt q)$），在 $|\mathcal L|=O(q^4)$ 的条件下仍得上述排除。这里没有对内积再作阈值截断。
* 若标签只在关联处给定，**不能**自动推断存在小核范数补全。片外全部补零的粗界仅为 $\|Z\|_*\le O(q^2)\|Z\|_F=O(q^5)$。也没有证明任意单片必有正缺口，或任意极端线族都可产生这样的可预测标签。一般 Conlon 猜想仍有缺口。

[实验脚本](../experiments/verify_shared_labels.py)核查方差公式、对偶证书及正则化杠杆分数的有限维部分，并包含故意改错中心系数的反向检验。
