# 闭合线的谱分解与负相关频率的数量下界

2026-12-16 · 候选证明。沿用[秩一稿](conlon_rank_one_closing.md)的点矩阵与 Schatten 范数记号。下文对闭合计数减掉一项谱贡献后给出平方和估计。减掉这一项后的量带符号，不能把它当作概率分布。

## 1. 结论

若有 $\delta q^4$ 条无四边形线，则可取 $M\gg_\delta q^4$ 条构成 $S$，取第一坐标使 $\sum_\xi |F(\xi)|^4\ll1$。这里 $F=q^{-4}\sum_{x\in S}\psi(\xi\cdot x)$。对[三步路径的闭合分布](conlon_closing_spectrum.md) $\mu$，构造下文显式的 $H_\xi$ 和 $Y_\xi$，有
$$
 \frac{N_*}{q^{10}}\widehat\mu(\xi)= H_\xi+Y_\xi,
 \qquad \sum_\xi |Y_\xi|^2\ll_\delta q^{-2},
 \qquad \sum_\xi F(\xi)\overline{Y_\xi}\le -(M/q^4)^4+o_\delta(1). \tag{1}
$$
$N_*\asymp_\delta q^{10}$ 为去除退化后的路径数。$H$ 来自好点邻接矩阵的大特征值，在与 $F$ 配对时有正下界。因此，虽然 (1) 不声称 $\widehat\mu$ 本身的非零频率平方和为 $O(q^{-2})$，但产生负相关的部分可压到这一尺度。

特别地，存在常数 $c_\delta,C_\delta>0$，在秩二且满足
$$
 c_\delta q^{-2}\le |F(\xi)|\le C_\delta q^{-1}
$$
的频率中，至少有 $\gg_\delta q^4$ 个满足 $\operatorname{Re}(F(\xi)\overline{Y_\xi})<0$。删去任意 $o(q^4)$ 个频率后，剩余这些负项之和仍 $\le -c'_\delta$。证明不依赖对候选反例的结构分类。

## 2. 预处理

相比秩一稿，最大点度的截断改成 $K_0 q^{3/2}$，$K_0$ 为依赖 $\delta$ 的充分大常数。[高点尾界](conlon_b2_round3.md)按倍增区间求和，删去原度数超过此阈值的点上的全部线损失至多 $O(q^4/K_0+q^3\log q)$。这次允许损失小的固定比例。再按秩一稿删去大方向类并选择[完整能量稿](conlon_chart_energy.md)保证的第一坐标。记点度 $d_X$，有
$$
 \sum_X d_X^3\ll_\delta q^7 .
$$
确实好点 $d_X\le Cq$ 时用 $\sum d_X^2\ll q^6$，其余每个区间 $D<d_X\le2D$ 贡献 $O(q^{11/2}D+q^3 D^2)$，几何求和即可。

## 3. 路径矩阵与谱项

令 $B$ 为点邻接矩阵除以 $q^2$，$P$ 为好点投影，$A=PBP$，故 $A\succeq-(C/q)I$。用 $\mathcal O$ 将首末同一时刻的矩阵元置零。记 $W_{XY}$ 为从 $X$ 到 $Y$ 的合格三步路径数除以 $q^6$，条件完全同闭合线稿，包括四个时刻互异及三角形修正。则
$$
 \|W-\mathcal O(BPAPB)\|_2\ll_\delta q^{-1}. \tag{2}
$$

细节沿用秩一稿 §4 的逐项上界，以下给出达到 $q^{-1}$ 的步骤。

1. 两步同线时要控制 $q^{-1}B^2$ 和 $\operatorname{diag}(B^2)B$ 及其转置。前者由 $\|B\|_4\ll1$ 得证，后者的范数平方至多 $q^{-9}\sum d_X^3\ll_\delta q^{-2}$。
2. 隔步同一时刻时，除对角外有 $UB,VB$ 及其转置。$V$ 是同一时刻折线超过一次的部分，$\|V\|_2\ll q^{-1}$，故 $\|VB\|_2\ll q^{-1}$。$U_{XZ}$ 至多 $q^{-4}$ 且只支持在 $X,Z$ 同一时刻。过 $Y$ 的每条线在该时刻只有一个点，所以 $(UB)_{XY}\le q^{-6}d_Y$。故 $\|UB\|_2^2\le q^{-12}q^4\sum_Y d_Y^2\ll q^{-2}$。
3. 三角形退化总共 $O(q^7)$ 条，固定端点 $X,Y$ 后至多 $O(q\max d_X)$ 条。若闭合线 $XY$ 为首线，则末线过 $Y$，至多 $d_Y$ 种，中间线在这两线的仿射平面内，至多 $q+2$ 种，交点随之确定。交换首末同理。因而这部分矩阵的范数平方为 $O_\delta(q^{-12}q^7 q^{5/2})=O_\delta(q^{-5/2})$。

取常数 $L>C$，令 $A_h$ 为只保留 $\lambda>L/q$ 的谱部分，$A_s=A-A_h$。定义
$$
 H=\mathcal O(BP A_h P B),\qquad Y=W-H .
$$
由 (2) 及 Schatten Hölder，
$$
 \|Y\|_2\le O_\delta(q^{-1})+\|B\|_4^2\|A_s\|_\infty\ll_\delta q^{-1}.
$$
由于 $\mathcal O(B)=B$，且 $B-A$ 在四范数下为 $o(1)$（秩一稿 §3），
$$
 \langle B,H\rangle=\operatorname{tr}(B^2P A_h P B)
 =\operatorname{tr}(A_h^4)+o(1)\ge(M/q^4)^4-o(1).
$$
第二步只替换三个 $B$，使用 $P A_h P=A_h$ 和 $\|A_h\|_4\le\|A\|_4$。最后一步由常向量的 Rayleigh 商得到。$B$ 的平均行和为 $(1-1/q)M/q^4$，换成 $A$ 只产生 $o(1)$ 误差。无四边形给 $\langle B,W\rangle=0$，于是 $\langle B,Y\rangle\le -(M/q^4)^4+o(1)$。

## 4. 投影回六维频率

对任意端点矩阵 $T$，在同一时刻作空间 Fourier 换基后的矩阵记为 $\widetilde T$，约定同秩一稿。定义
$$
 T_\xi=q^{-1}\sum_{t\ne u}\widetilde T_{t\alpha,u\beta},\qquad
 (t\alpha-u\beta,\alpha-\beta)=\xi .
$$
每个时刻对的 $\alpha,\beta$ 唯一。故 $\sum|T_\xi|^2\le (1-1/q)\|T\|_2^2$，同时 $\langle T,B\rangle=\sum F(\xi)\overline{T_\xi}$。对 $W$，端点空间坐标为 $x,y$，连接线参数为 $z$ 时，$\alpha\cdot x-\beta\cdot y=\xi\cdot z$。所以 $W_\xi=q^{-1}q^{-3}q^{-6} N_*\widehat\mu(\xi)$，得 (1)。

对任意频率集 $D$，
$$
 \sum_{\xi\in D}|F(\xi)Y_\xi|
 \ll_\delta q^{-1}\left(\sum_{\xi\in D}|F(\xi)|^2\right)^{1/2}
 \ll_\delta |D|^{1/4}/q. \tag{3}
$$
零频和秩一频率合计为 $o(1)$，用秩一稿 (4) 的平方和界。$|F|<c/q^2$ 的部分至多 $O_\delta(c)$，因总频率数为 $q^6$。$|F|>D_0/q$ 的部分至多 $O_\delta(1/D_0)$，用 $\sum|F|^4\ll1$。取适当常数后区间内负项总量有正下界，(3) 即给出数量和删频结论。

**尚待解决。** (3) 给出 $q^4$ 量级的临界频率数。要排除反例，仍须利用 $Y$ 与 $F$ 来自同一族线，控制这批小系数的联合符号。只看两者的范数容许 (1) 的负相关。

[脚本](../experiments/verify_rank_one_closing.py)在 $q=4,5$ 的样本中检查 $H,Y$ 投影、配对和 $W_\xi$ 的精确归一化。为在小域同时保留两个谱部分，脚本按最大特征值的 $0.8$ 倍截断。这些恒等式对任意阈值成立。[输出](../notes/checks/2026-12-16-rank-one-closing.txt)不检验渐近谱隙或频率数量下界。
