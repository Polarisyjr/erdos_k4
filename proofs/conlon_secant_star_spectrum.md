# 扩域投影前的方向差谱

2026-12-17。候选证明，待独立复核。输入是一般四维无四边形线族。这里在[全部编号的加性能量](conlon_secant_full_energy.md) §3 的第二次随机投影之前工作。新结论是 (5)，在下篇用来控制经过指定点的候选线。全篇只用有限域上的线性代数和计数。

## 1. 抽样和保留的边

记 $K=\mathbb F_q,E=\mathbb F_{q^2},V=K^4$。按[边差稿](conlon_secant_edge_differences.md) §§2–3 的预处理，方向 $a$ 的线数 $m_a\le4q^2$，线总数 $O(q^4)$，共面有序线对数 $O(q^6)$，后者包括平行对。只使用度数至多 $Cq$ 的点。点 $X$ 上的星 $D_X$ 为经过它的线方向集，对其余点置空。令 $I_{ab}$ 为方向对 $(a,b)$ 的有序相交对数，$a\ne b$，有 $I_{ab}\le m_a+m_b\le8q^2$。在正密度反例假设下 $\sum_X |D_X|(|D_X|-1)\gg q^6$。

随机选二维核 $W\le V$，固定补空间坐标 $V=K^2\oplus W$。以 $t\in K^2$ 标记 $W$ 的陪集。删去完全落在 $W$ 中的方向，另外每个方向唯一写成
$$
 a=(d_s,u),\quad d_s=(s,1)\ (s\in K),\quad d_\infty=(1,0),\qquad u\in W.
$$
记 $l_{Xs}$ 为星中投到 $s$ 的方向数。若 $\sum_s l_{Xs}^2>Lq$，将该星置空，$L$ 为足够大的固定常数。只计同星内 $s\ne s'$ 的有序对。随机核使固定方向消失的概率 $O(q^{-2})$，使互异方向投到同一方向的概率 $O(1/q)$。故每星的平方和期望 $O(q)$。删星的期望损失为 $O(q^6/L)$，其余删对损失期望 $O(q^5)$。以下 $D_X$ 表示处理后的星。

固定一片 $t$，记
$$
 r_{ss'}(u,v)=\#\{X\in t:(d_s,u),(d_{s'},v)\in D_X\},\quad s\ne s'.
$$
把 $u,v$ 同时模掉 $W$ 中的一个方向 $b$，所得重数为 $r^b_{ss'}$。定义
$$
 A_t=\sum_{s\ne s',u,v}r_{ss'}(u,v)^2,\qquad
 B_t=\sum_{b\in\mathbb P(W)}\sum_{s\ne s',\tilde u,\tilde v}r^b_{ss'}(\tilde u,\tilde v)^2.
$$
则
$$
 \mathbb E_W\sum_t A_t\ll q^6,\qquad
 \mathbb E_W\sum_t B_t\ll q^7.\tag{1}
$$
第一式对不同交点用同片概率 $O(q^{-2})$，再用 $\sum I_{ab}^2\ll q^8$。

第二式先均匀取 $V$ 的方向 $b$，再取含 $b$ 的随机 $W$，最后乘 $q+1$。两对边记为 $(X,a_1,a_2)$ 和 $(X',a'_1,a'_2)$。对应方向在 $V/b$ 中必须相同。如果两组对应方向都不同，则 $b$ 同时在两个对应方向张成的平面中。这两个平面若相同，则 $W$ 与 $\langle a_1,a_2\rangle$ 非零相交，已被 $s\ne s'$ 排除。故 $b$ 至多一种。若仅一组不同，$b$ 至多 $q+1$ 种。

- 若 $X'-X\notin b$，给定 $b$ 后同片概率 $O(q^{-2})$。两组都不同、仅一组不同、全同的期望贡献分别至多
$$
 O(q^{12}q^{-3}q^{-2}),\quad O(q^{10}q^{-2}q^{-2}),\quad O(q^8q^{-2}).
$$
中项用固定首方向的边数至多 $m_a q\cdot Cq\ll q^4$。
- 若 $X=X'$，两组都不同的贡献 $O(q^8 q^{-3})$，仅一组不同为 $O(q^7 q^{-2})$，全同为 $O(q^6)$。
- 若 $0\ne X'-X\in b$，则 $b$ 唯一。第一组对应原线投到同一条线，因而共面或相同。先选原线对，再选其上两点，再选两条邻线，贡献至多 $O(q^6 q^2 q^2 q^{-3})$。

故每个随机 $b$ 平均 $O(q^6)$，得到 (1)。下文只用 $A_t\le C_1q^4,B_t\le C_1q^5$ 的片。由 (1) 及每片至多 $C^2q^4$ 条边，取 $C_1$ 足够大后可同时保留 $\gg q^6$ 条边。

## 2. 换参数与 Fourier 变换

固定上述任一合格片，均匀取 $\lambda\in E\setminus K$。时间形式 $T(x_1,x_2,u)=x_1+\lambda x_2$。用 $(\bar T,u)$ 作 $\ker T$ 在扩域后的三个 $E$ 坐标，这里 $\bar T$ 表示共轭系数的线性式。方向 $a$ 除以 $T(a)$ 后的后三坐标为
$$
 n_a=(z_s,v_s u)\in G=E\oplus E^2,\quad
 z_s=\frac{s+\bar\lambda}{s+\lambda},\qquad v_s=\frac1{s+\lambda}.
$$
无穷处取 $z_\infty=v_\infty=1$。定义非负函数 $f=f_{t,\lambda}$，每个保留有序对给 $n_a-n_{a'}$ 增加 $q^2$。在大小为 $q^6$ 的 $G$ 上取平均 Fourier 变换。记 $\mu_t=\mathbb E f=q^{-4}\sum r_{ss'}$。用非平凡 $K$ 加法特征，频率记作 $(\beta,M)$，$\beta$ 为首个 $E$ 上的 $K$ 线性式，$M:E\to W^*$ 为 $K$ 线性映射，后两坐标上的相位指数在 $v_s u$ 处是 $(Mv_s)(u)$。

每个非零 $z_s-z_{s'}$ 至多对应两个有序方向对，由范数一圆上两点的差决定其积。给定 $s,s'$ 后 $v_s,v_{s'}$ 是 $K$ 基。由 Parseval，
$$
 \sum_{\beta,M}|\widehat f(\beta,M)|^2\ll 1\cdot q^{-2} A_t\ll q^2,\quad
 \sum_{\beta,\ \mathrm{rank} M\le1}|\widehat f(\beta,M)|^2\ll q^{-4} B_t\ll q.\tag{2}
$$
第二式将像包含在 $b^\perp$ 的频率按 $b$ 求和。对应空间商只剩 $q^4$ 个元素，仍按每个有序对质量 $q^{-4}$ 计算。

令 $R_{ss'}$ 为 $r_{ss'}$ 在 $W^2$ 上不归一化的 Fourier 变换，$m_{ss'}=\sum_{u,v}r_{ss'}(u,v)$。每星的 $l_{Xs}l_{Xs'}$ 组成的矩阵二范数至多 $Lq$，相加得 $\sum m_{ss'}^2\le L^2 q^6$。再由首坐标 Parseval 得
$$
 \sum_\beta |\widehat f(\beta,M)|^2\le 2q^{-6}\sum m_{ss'}^2\ll 1.\tag{3}
$$
对 $i=1,2$ 分别有
$$
 \sum_{s\ne s'}\sum_{\mathrm{rank}(k,k')=i}|R_{ss'}(k,k')|^2\ll q^{6+i}.\tag{4}
$$
这里秩指两个 $W^*$ 向量张成的维数。满秩用 $q^4 A_t$，秩一用 $q^2 B_t$。

## 3. 大系数的个数

对任意固定 $\eta>0$，有一致的
$$
 \boxed{\mathbb E_\lambda\#\{(\beta,M):\mathrm{rank} M=i,\ |\widehat f(\beta,M)|\ge\eta\}=o_\eta(q^i),\quad i=1,2.}\tag{5}
$$
反设不然。由 (2)–(3)，有正比例的 $\lambda$ 各有一集 $\mathcal B_\lambda$ 的 $\asymp q^i$ 个不同的 $M$，每个都可配上一个大系数频率 $\xi_M=(\beta_M,M)$。常数可依赖反设比例。每个这样的 $M$ 都在 $\gg q^2$ 对 $s,s'$ 上有
$$
 |R_{ss'}(Mv_s,-Mv_{s'})|\ge \eta q^2/2.
$$
确实，全部绝对值之和至少 $\eta q^4$，再用 $\sum m_{ss'}^2\ll q^6$ 和 Cauchy。

由 (4)，所有可能的大值记录 $(s,s',k,k')$ 至多 $O_\eta(q^{2+i})$ 个。固定 $\lambda$ 后上述命中记录没有重复，因为 $v_s,v_{s'}$ 为基。对各 $\lambda$ 的记录集做二次计数，存在不同的 $\lambda,\gamma$，且 $\gamma\ne\bar\lambda$，共享 $\gg q^{2+i}$ 个记录。实际上共同记录总数 $\gg q^{6+i}$，同参数或共轭参数仅贡献 $O(q^{4+i})$。

写 $v_s(\lambda)$ 以区别两套参数。对任意非零 $M,N$，方程
$$
 Mv_s(\lambda)=Nv_s(\gamma)
$$
至多有四个 $s$。取左侧非零的一个分量，它在有限 $s$ 上是一次以下的非零分子除以不可约二次式 $N_{E/K}(s+\lambda)$。右边的分母与之互素，交叉相乘至多三次，另加无穷点。

对固定 $s$ 和 $y\in W^*$ 令 $a_{sy}$ 计 $\mathcal B_\lambda$ 中满足 $Mv_s(\lambda)=y$ 的个数，对 $\gamma$ 定义 $b_{sy}$。经过 $(s,y)$ 的共同记录至多 $4a_{sy} b_{sy}$，也至多 $(q+1)\min(a_{sy},b_{sy})$。因此在 $a_{sy}\ge c q$ 的组中有 $\sum a_{sy}\gg q^{1+i}$，其中 $c>0$ 充分小。于是这些组提供 $\gg q^{2+i}$ 个同组有序不同矩阵对。同一对至多同组一次，因为 $v_s(\lambda)$ 代表互异的 $K$ 方向。若 $i=1$，这已超过全部 $O(q^2)$ 对。

若 $i=2$，每个大组 $J$ 中有 $\gg_\eta |J|^2$ 个矩阵对满足
$$
 |\widehat f(\xi_M-\xi_{M'})|\ge c_\eta>0.
$$
这是因为选相位后，组内特征之和对 $f$ 的积分至少为 $\eta |J|$，以 $f$ 加权 Cauchy，得到差处 Fourier 绝对值总和至少 $\eta^2|J|^2/\mu_t$。每项至多 $\mu_t=O(1)$，可删对角项。组内差矩阵奇异，由 (2) 这样的大差频率总共只有 $O_\eta(q)$ 个。每个差频率至多对应 $|\mathcal B_\lambda|$ 对，合计 $O_\eta(q^3)$，与要求的 $\gg q^4$ 矛盾。这证明 (5)。

由 (2) 和 (5)，分开大小系数即可推出
$$
 \mathbb E_\lambda \sum_{\beta,\ \mathrm{rank} M=i}|\widehat f(\beta,M)|^3=o(q^i),\qquad i=1,2.\tag{6}
$$
本结论没有给出任取 $\lambda$ 后再以任意子族重算 $f$ 的保证。抽取用于 $f$ 的星和边必须先于这次换参数。
