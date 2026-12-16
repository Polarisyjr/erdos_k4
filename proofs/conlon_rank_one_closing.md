# 一般四维线族的闭合计数 · 排除秩一频率的联合负贡献

2026-12-16 · 候选证明，待独立复核。延续[闭合线的 Fourier 分析](conlon_closing_spectrum.md)。以下的秩指频率 $\xi=(P,Q)$ 的两个三维向量在 $K$ 上张成的维数。没有宿主、特征或方向分布限制。

## 1. 结论

假设有至少 $\delta q^4$ 条无四边形的线，$\delta>0$ 固定。按[相交差稿 §2](conlon_chart_variance.md)的预处理，删去通过原度数大于 $q^{8/5}$ 的点的线，并删去原方向类大小超过 $q^{21/10}$ 的线。损失 $o(q^4)$ 条。对余族任取第一坐标，舍去 $O(q^3)$ 条竖线。用 $S\subset K^3\times K^3$ 记参数 $(a,b)$，在时刻 $t$ 的位置为 $ta+b$，记 $M=|S|$。

使用闭合线稿的归一化 $F(\xi)=q^{-4}\sum_{s\in S}\psi(\xi\cdot s)$ 和同一个三线闭合分布 $\mu$（四时刻互异，两内点度数至多 $Cq$，已去除首末线与闭合线重合的退化）。则
$$
 \boxed{\sum_{\operatorname{rank}\xi=1} F(\xi)\overline{\widehat\mu(\xi)}
 \ge -O_\delta(q^{-1/8}(\log q)^{1/4}).} \tag{1}
$$
和式含 $\pm\xi$，为实数。结论是单侧的，并不声称绝对值小。它同时处理所有秩一频率，无大小阈值。

取[能量界](conlon_chart_energy.md)给出的坐标使 $\sum |F|^4\ll1$，由闭合线稿 $\|\widehat\mu\|_{\ell^\infty(\xi\ne0)}\ll_\delta q^{-1}$ 及 $\mu(S)=0$，可得
$$
 \boxed{\sum_{\operatorname{rank}\xi=2,\ |F(\xi)|<q^{-1/4}}
 F(\xi)\overline{\widehat\mu(\xi)}
 \le -M/q^4+O_\delta(q^{-1/8}(\log q)^{1/4}).} \tag{2}
$$
因此反例必须在秩二的小系数上产生常数量级的负相关。以下先把秩一筛选表示成矩阵分块，再处理符号和退化路径。

## 2. 点矩阵和频率分块

在 $q^4$ 个点上，令 $B_{XY}=q^{-2}$ 当且仅当 $X\ne Y$ 且 $XY$ 为所选线，其他为零。记 $d_X$ 为点度。下文 $\|\cdot\|_p$ 表示奇异值的 $\ell^p$ 范数，$\langle U,V\rangle=\operatorname{tr}(U^*V)$。从[折线计数 §2](conlon_path_bounds.md)得
$$
 (B^2)_{XX}=q^{-4}(q-1)d_X,\qquad
 (B^2)_{XY}=q^{-4}\big((q-2)1_{XY\in S}+r(X,Y)\big)\quad (X\ne Y).
$$
其中 $r$ 用两条不同的线，$\sum r^2\ll q^8$，$\sum r(r-1)\ll q^7$。由 $\sum d_X^2\ll q^6$ 得
$$
 \|B\|_4\ll1,\qquad \|B\|_2\ll q. \tag{3}
$$

在每个时刻的空间坐标取正交归一 Fourier 基 $q^{-3/2}\psi(-\alpha\cdot x)$。时刻 $t,u$ 不同时，矩阵元为
$$
 B_{t\alpha,u\beta}=q^{-1}F(t\alpha-u\beta,\alpha-\beta).
$$
同一时刻整块为零。$t\ne u$ 时频率变换可逆，两个输出向量的秩等于 $\alpha,\beta$ 的秩。

记 $P_0$ 为 $\alpha=0$ 的投影，其余空间按 $\alpha$ 的射影方向分成正交投影 $P_j$。定义
$$
 Z(B)=P_0 B P_0,\quad
 J(B)=P_0 B(I-P_0)+(I-P_0)BP_0,\quad
 D(B)=\sum_j P_j B P_j,\quad R(B)=J(B)+D(B).
$$
$Z,R$ 分别保留零频、秩一。$D$ 在所有 Schatten 范数下为压缩（先压到 $I-P_0$，再对各块独立乘随机正负号作共轭并平均）。$J$ 也是压缩，它等于原矩阵减去关于 $I-2P_0$ 的共轭再除以二。所以 $\|R(B)\|_4\ll1$。此外
$$
 \|R(B)\|_2^2=(1-1/q)\sum_{\operatorname{rank}\xi=1}|F(\xi)|^2\ll q^{11/10}. \tag{4}
$$
确实秩一频率有 $(tQ,Q)$ 或 $(P,0)$ 两类。各自补上零频再用正交性，得到上界 $q^{-5}(\sum_X d_X^2+\sum_a m_a^2)$，其中 $m_a$ 为方向类大小。

## 3. 半正定近似给出的符号

以 $P$ 表示在点基中保留好点 $d_X\le Cq$ 的投影。写 $A=PBP$。由[高点尾界](conlon_b2_round3.md)及预处理，
$$
 \sum_{X\text{ 坏}}d_X^2\ll q^{11/2}\log q,\qquad
 \sum_{X\text{ 坏}}d_X\ll q^{9/2}.
$$
故
$$
 \|B-A\|_4\ll e_q:=q^{-1/8}(\log q)^{1/4},\qquad
 \|B-A\|_2\ll q^{3/4}. \tag{5}
$$
第二式直接数坏点关联。第一式对 $(I-P)B$ 取四次方，得到 $\sum_{X,Y\text{ 坏}}|(B^2)_{XY}|^2$。对角贡献 $O(q^{-1/2}\log q)$。非对角的同线部分由 $q\sum_{X\text{ 坏}} d_X$ 对端点计数，贡献 $O(q^{-1/2})$。折线部分用 $r^2\le1+2r(r-1)$ 和坏点数 $O(q^{7/2})$，贡献 $O(q^{-1})$。再由 $B-A=(I-P)B+PB(I-P)$ 即得。

若 $N$ 为点线关联矩阵，$A=q^{-2}P(NN^*-\operatorname{diag} d)P$，所以 $A\succeq-(C/q)I$。我们证明
$$
 \langle R(A), A^3\rangle\ge -O(q^{-1/8}). \tag{6}
$$

对 $J$ 部分，$A_0=A-J(A)$ 是两块对角矩阵。实函数 $s\mapsto\operatorname{tr}(A_0+sJ(A))^4$ 为凸偶函数，因 Schatten 四范数的四次方凸，且关于 $I-2P_0$ 共轭会反转 $s$。在 $s=1$ 的导数非负，故 $\langle J(A),A^3\rangle\ge0$。

对 $D$ 部分，$D(A)\succeq-(C/q)I$，并由 (4)、(5) 得 $\|D(A)\|_2\ll q^{3/4}$。将 $A$ 按特征值 $|\lambda|\le \tau=q^{-7/8}$ 和其余分为 $A_s,A_l$。小部分满足
$$
 |\langle D(A),A_s^3\rangle|\le\|D(A)\|_2\tau\|A\|_4^2\ll q^{-1/8}.
$$
大部分特征值均为正（充分大 $q$），故
$$
 \langle D(A),A_l^3\rangle\ge -(C/q)\operatorname{tr} A_l^3
 \ge -(C/q)\tau^{-1}\|A\|_4^4\ge -O(q^{-1/8}),
$$
从而得 (6)。由 (3)、(5) 和四因子 Schatten Hölder，逐因子换回 $B$ 得到
$$
 \langle R(B),B P B P B\rangle\ge -O(e_q). \tag{7}
$$
此处两内点仍限制为好点。具体地，$B P B P B=(BP)A(PB)$，首末因子各自与 $A$ 相差 $O(e_q)$ 的四范数。

## 4. 从矩阵立方到四时刻

在点基中把三步路径记成 $X_0,X_1,X_2,X_3$，内点为好点。每条路径的矩阵权重为 $q^{-6}$。$R(B)$ 在首末同一时刻时为零。相邻点时刻已不同。其余需去掉的路径分三类。

**相邻两步同线。** 若首两步同线，压成一步的上界矩阵为
$$
 L=q^{-1}B+\operatorname{diag}(B^2).
$$
这里 $\operatorname{diag}$ 表示只保留对角的矩阵。故整条路径矩阵逐项不超过 $LB$，末两步同线用 $BL$。有
$$
 \|\operatorname{diag}(B^2)B\|_2^2=\sum_X((B^2)_{XX})^3
 \ll q^{-9}\sum_X d_X^3\ll q^{-7/5}.
$$
故 $\|LB\|_2\ll q^{-7/10}$。

**隔一个点时刻相同。** 设 $E$ 是 $B^2$ 只保留两端时刻相等的矩阵。非对角同线项为零。非对角的 $r$ 拆成 $1_{r>0}+(r-1)_+$，对应矩阵为 $U,V$，已乘 $q^{-4}$。每行 $U$ 至多 $q^3$ 个非零元，所以 $\|U\|_\infty\le q^{-1}$（算子范数），$\|U\|_2^2\le q^{-1}$，因而 $\|U\|_4\le q^{-3/4}$。同一时刻端点的折线碰撞总共只有 $O(q^6)$。事实上每个三角形指定共用边及次序后，该边上与对顶点同一时刻的点至多一个。由 $T\ll q^6$ 得 $\|V\|_2^2\ll q^{-8} T\ll q^{-2}$。故
$$
 \|EB\|_2\le\|\operatorname{diag}(B^2)B\|_2+\|U\|_4\|B\|_4+\|V\|_2\|B\|_\infty
 \ll q^{-7/10}.
$$
两个可能的重复对应 $EB,BE$。前两类的并集虽有重叠，但坏路径矩阵在点基中非负且逐项受四个上界矩阵的和控制。由 (4)，与 $R(B)$ 的配对绝对值为 $O(q^{-7/10+11/20})=O(q^{-3/20})$。

**三角形退化。** 此时四时刻已不同且相邻两步异线。由[闭合线稿 §2](conlon_closing_spectrum.md)，至多 $12(q-3)T\ll q^7$ 条路径会使闭合线与端线重合。为控制权重，在参数空间写 $f=1_S$，$f_1$ 为只保留秩一频率的部分。由秩一频率分成 $q+1$ 个三维空间减去零频，对任意候选参数 $z=(a,b)$，
$$
 f_1(z)=q^{-3}\left(m_a+\sum_t d_{(t,ta+b)}\right)-(q+1)M/q^6. \tag{8}
$$
故 $\|f_1\|_\infty\ll1$。在点基中，首末时刻不同的 $R(B)_{XY}=q^{-2}f_1(z_{XY})$，其中 $z_{XY}$ 为连接线参数。这是 §2 分块等式的逆变换。故三角形修正对配对至多影响 $O(q^7 q^{-6} q^{-2})=O(q^{-1})$。

## 5. 合并

所余路径总数 $N_*\asymp_\delta q^{10}$，闭合参数的分布正是 $\mu$。于是由 (7) 和 §4，
$$
 -O(e_q)\le q^{-8}N_*\,\mathbb E_\mu f_1
 =q^{-10}N_*\sum_{\operatorname{rank}\xi=1} F(\xi)\overline{\widehat\mu(\xi)}.
$$
这证明 (1)。特别地由 (8)，设 $z$ 是随机闭合线，则
$$
 \mathbb E_\mu\left[m_{a(z)}+\sum_{X\in z}d_X\right]
 \ge (q+1)M/q^3-O_\delta(q e_q).
$$
即使所有闭合线都不在族中，平均方向类大小与沿线点度之和也不能比均匀基准低一个固定倍数的 $q$。

剩余的秩二项对应两个非零、不同射影方向间的矩阵元。分块保留的半正定性不能直接用于这部分。(2) 只给出反例所需的联合抵消，未证明它不可能发生。

[后续的谱分解](conlon_closing_residual.md)在减去一项谱贡献后控制小系数的数量。[检查脚本](../experiments/verify_rank_one_closing.py)在 $q=4,5$ 的无四边形样本上比较点矩阵分块、六维 Fourier 反演和式 (8)，枚举三步路径核对 §4 的分解。[输出](../notes/checks/2026-12-16-rank-one-closing.txt)只核对有限恒等式，不验证渐近界。
