# 秩二负相关的方向分布

2026-12-16 · 候选证明，待独立复核。接续[闭合线谱分解](conlon_closing_residual.md)。这里的负相关均指减去大特征值项后的带符号矩阵 $Y$。所有结论适用于一般四维线族。

## 1. 结论

若有 $\delta q^4$ 条无四边形的线，可以在谱分解稿预处理时再舍去少量固定比例的线并选第一坐标，使参数集 $S$、谱项 $Y$ 同时具有下列性质。令 $K=\mathbb F_q$，第一坐标的三维核为 $U$，$F(P,Q)=q^{-4}\sum_{(a,b)\in S}\psi(Pa+Qb)$，$P,Q\in U^*$。每个秩二频率 $\xi=(P,Q)$ 确定一个射影方向 $w=\ker P\cap\ker Q\subset U$。记
$$
 \Gamma_w=\{(P,Q):\langle P,Q\rangle=w^\perp\},\qquad
 E_w=\sum_{\xi\in\Gamma_w}|F(\xi)|^2.
$$
则
$$
 \boxed{\sum_{w\in\mathbb P(U)}E_w^2\ll_\delta q^2.}\tag{1}
$$
负相关在两个尺度上都必须分散。

1. 有 $\gg_\delta q^2$ 个 $w$，每个都有
$$
 \operatorname{Re}\sum_{\xi\in\Gamma_w}F(\xi)\overline{Y_\xi}
 \le -c_\delta/q^2.
$$
还可要求每个这样的 $w$ 内有 $\gg_\delta q^2$ 个不同的负相关频率，满足 $c'_\delta/q^2\le |F|\le C_\delta/q$。
2. 在时刻内对空间位置作 Fourier 变换，将非零空间频率按射影方向 $i,j\in\mathbb P(U^*)$ 分块。记 $B_{ij},Y_{ij}$ 为点矩阵在这两个方向之间的块。至少有 $\gg_\delta q^4$ 个有序不同方向对满足
$$
 \operatorname{Re}\langle Y_{ij},B_{ij}\rangle\le -c''_\delta/q^4 .
$$

两种计数的可用总数分别是 $q^2+q+1$ 和 $(q^2+q+1)(q^2+q)$。仅从谱分解稿中的 $\gg q^4$ 个不同负频率不能直接推出第一项，因为**单个** $\Gamma_w$ 已有 $\asymp q^4$ 个频率。

## 2. 所有平行线对在各投影方向的二阶矩

先在四维向量空间 $V$ 中计数，不选第一坐标。按[切片归约 §2](conlon_slice_reduction.md)删去原大小大于 $K_1 q^2$ 的方向类，损失 $O(q^4/\sqrt{K_1})$ 条。$K_1$ 取依赖 $\delta$ 的足够大常数。沿用谱分解稿的高点删除。以下 $M_0,m_a$ 分别为删后总线数和方向 $a$ 的线数，则
$$
 M_0\ll q^4,\qquad S_2:=\sum_a m_a^2\ll_\delta q^6.
$$
每个有序相异平行线对唯一确定一个仿射二维平面，记其射影方向直线为 $j$，相应的对数为 $p_j$。置
$$
 p(w)=\sum_{j\ni w}p_j,\qquad p(\pi)=\sum_{j\subset\pi}p_j,
$$
其中 $w$ 为 $\mathrm{PG}(3,q)$ 的点，$\pi$ 为其中的平面。同[能量稿式 (2)](conlon_chart_energy.md)，每两条射影直线的公共点数和公共平面数相等，重合时都为 $q+1$。因而
$$
 \sum_w p(w)^2=\sum_\pi p(\pi)^2\ll_\delta q^{11}.\tag{2}
$$

证明上界。令 $m_{a,H}$ 为 $\pi$ 向仿射三维片 $H$ 内方向 $a$ 的线数，$m_\pi=\sum_{a\in\pi}m_a$。平行对的方向直线在 $\pi$ 内等价于两线属于同一 $H$。故
$$
 p(\pi)=\frac1q\sum_{a\in\pi}m_a^2-m_\pi+V_\pi,\qquad
 V_\pi=\sum_{a\in\pi}\sum_{H\parallel\pi}(m_{a,H}-m_a/q)^2.
$$
方差总和有精确恒等式
$$
 \sum_\pi V_\pi=q^2 M_0-S_2/q.\tag{3}
$$
事实上 $\sum_\pi p(\pi)=(q+1)(S_2-M_0)$，而每个方向落在 $q^2+q+1$ 个射影平面中。代回即得 (3)。

由[三维上界](conlon_path_bounds.md)，$m_\pi\ll q^3$，故每个平面的基准项绝对值 $O_\delta(q^4)$，$0\le V_\pi\le\sum_{a,H} m_{a,H}^2\ll_\delta q^5$。所以 $\sum V_\pi^2\le(\max V_\pi)\sum V_\pi\ll_\delta q^{11}$，基准项的平方和也 $O_\delta(q^{11})$，证毕。

## 3. 选坐标与频率块的质量

随机取第一坐标，固定 $w$ 落在 $U$ 内的概率为 $(q^2+q+1)/(q^3+q^2+q+1)$。所以存在同一个坐标使
$$
 \sum_{w\subset U}p(w)^2\ll_\delta q^{10},\qquad
 \sum_\xi|F(\xi)|^4\ll1.
$$
用 (2) 和[完整能量平均界](conlon_chart_energy.md)分别作 Markov 并取交集即可。舍去竖线后余 $M\gg_\delta q^4$ 条。

记 $n_w(z)$ 为沿 $w$ 投影到三维后，具有像线参数 $z\in(U/w)^2$ 的线数。Fourier 正交性给
$$
 E_w\le\sum_{P,Q\in w^\perp}|F(P,Q)|^2
 =q^{-4}\sum_z n_w(z)^2
 \le q^{-4}(M+b_w+p(w)),\tag{4}
$$
其中 $b_w\ll q^4$ 由[固定端点差折线界](conlon_chart_variance.md) §2 给出。确实投影为同一条像线的一对线都落在一个含 $w$ 方向的仿射平面内。相交对的方向张成空间含 $w$，两方向本身均非 $w$，平行对则计入 $p(w)$。由 (4) 得 (1)。

## 4. 从总负相关到各方向的下界

记 $t_w=\sum_{\Gamma_w}|Y_\xi|^2$，$v_w=\sum_{\Gamma_w}|F(\xi)|^4$。由[谱分解稿 (1)](conlon_closing_residual.md)，$\sum t_w\ll_\delta q^{-2}$、$\sum v_w\ll1$，秩二总相关的实部小于 $-c$，其中 $c>0$ 只依赖 $\delta$。任意 $k$ 个 $w$ 的全部绝对贡献之和不超过
$$
 \left(\sum_{w\text{ 所选}} E_w\right)^{1/2}\left(\sum_w t_w\right)^{1/2}
 \ll_\delta (k/q^2)^{1/4}.\tag{5}
$$
先舍去任何 $E_w>D$、$t_w>D/q^4$ 或 $v_w>D/q^2$ 的方向。舍去的方向为 $O_\delta(q^2/D)$ 个，取 $D$ 足够大，由 (5) 舍去的贡献小于 $c/4$。余下每个方向的绝对贡献不超过 $D/q^2$，故至少 $\gg_\delta q^2$ 个方向达到结论第一项的负相关。

在每个这样的方向内，$|F|<\epsilon/q^2$ 部分对绝对贡献至多 $\epsilon\sqrt D/q^2$，因频率数至多 $q^4$。$|F|>A/q$ 部分至多 $(q/A)\sqrt{v_w t_w}\le D/(Aq^2)$。取固定小 $\epsilon$ 和固定大 $A$ 后，区间内负项的绝对值和仍 $\gg_\delta q^{-2}$。若这些负项只有 $h$ 个，Hölder 上界 $h^{1/4}v_w^{1/4} t_w^{1/2}\ll_\delta h^{1/4} q^{-5/2}$，故 $h\gg_\delta q^2$。

## 5. 每个频率如何分配到方向对

固定不同射影方向 $i,j\in\mathbb P(U^*)$，令 $w^\perp=i+j$。在这两个方向之间，$B$ 的 Fourier 矩阵元是 $q^{-1}F(t\alpha-u\beta,\alpha-\beta)$，其中 $t\ne u$，$0\ne\alpha\in i$，$0\ne\beta\in j$。由 $Q=\alpha-\beta$ 唯一解出 $\alpha,\beta$，再由 $P=t\alpha-u\beta$ 唯一解出 $t,u$。反过来只需 $\xi\in\Gamma_w$ 且 $Q\notin i\cup j$ 就合法，因为 $t=u$ 会使 $P,Q$ 相关。因此有精确公式
$$
 \|B_{ij}\|_2^2=q^{-2}\sum_{\xi\in\Gamma_w:\ Q\notin i\cup j}|F(\xi)|^2
 \le q^{-2} E_w. \tag{6}
$$
这里用 Hilbert–Schmidt 范数。每个 $w$ 有 $q(q+1)$ 个这样的方向对，固定 $\xi$ 恰落在其中 $q(q-1)$ 个。由 (1)，$\sum_{i\ne j}\|B_{ij}\|_2^4\ll_\delta1$。

由 $\sum_{i\ne j}\|Y_{ij}\|_2^2\ll_\delta q^{-2}$ 及 Cauchy，任意 $k$ 个不同方向对上的绝对贡献之和为 $O_\delta(k^{1/4}/q)$。而所有不同方向对合计正好是秩二相关。故即使只保留实部小于 $-c''_\delta/q^4$ 的块，只要常数够小，仍有负的常数量级的总和，需要 $\gg_\delta q^4$ 个块。

**还可同时成立。** 对 §4 保留的每个负方向 $w$，该方向内 $\sum_{i+j=w^\perp}\|Y_{ij}\|_2^2$ 未必由 $t_w$ 反向控制。但其对 $w$ 的和至多 $O_\delta(q^{-2})$，所以在 §4 的删除步骤中加上此量大于 $D/q^4$ 的条件仍然成立。由 (6) 及 Cauchy，每个留下的负方向中，任意 $k$ 个方向对的绝对贡献合计至多 $D\sqrt{k}/q^3$。该方向至少有 $\gg_\delta q^2$ 个方向对的实部小于 $-c''_\delta/q^4$。

**局限。** 上界 (5) 消除了少数投影方向造成全部负相关的可能性。负相关在正比例的投影方向上同时出现能否和同一个线族相容，尚未排除。

## 6. 加强版 · 方向分块本身无需删线

式 (1) 甚至对**原族**在随机第一坐标下取期望成立，即
$$
 \mathbb E_{[l]}\sum_{w\subset\ker l} E_w^2\ll q^2.\tag{7}
$$
此处 $E_w$ 使用该坐标的所有非竖直线。为使 (7) 使用绝对常数，需同时扣掉投影中所有 $w$ 向线自身贡献的平行对，和 Fourier 中只读斜率的部分。

取 §2 的量但不作任何截断。令 $p_0(w)=p(w)-m_w^2$，$P_{\rm par}=S_2-M_0$。有恒等式
$$
 q^{-1}\sum_{w\in\pi}p_0(w)=V_\pi-m_\pi+P_{\rm par}/q.
$$
因为 $\sum_{w\in\pi}p(w)=q p(\pi)+P_{\rm par}$。由射影点与平面的关联矩阵等式（每点属 $q^2+q+1$ 个平面，每对不同点共属 $q+1$ 个平面），去均值后 $q^{-1}$ 倍关联矩阵为等距。因此
$$
 \sum_w (p_0(w)-\overline{p_0})^2\le\sum_\pi (V_\pi-m_\pi)^2\ll q^{11}.
$$
这里即使 $m_a$ 很大也有 $m_{a,H}\ll q^2$，故 $V_\pi\ll q^5$，用 (3) 即可。令 $n=q^3+q^2+q+1$，则 $\overline{p_0}=((q+1)P_{\rm par}-S_2)/n\le S_2/q^2$。

对任意第一坐标，(4) 中 $p(w)$ 可换成 $p_0(w)+m_w$，因为 $w$ 向线全是竖线。再从 Fourier 右侧减掉 $Q=0$ 的项，这部分按斜率模 $w$ 分组，由正交性至少为
$$
 q^{-6}\sum_{a\text{ 非竖}}m_a^2\ge q^{-6} S_2-O(1).
$$
确实竖线总数 $O(q^3)$。所以
$$
 E_w\le O(1)+q^{-4}|p_0(w)-\overline{p_0}|.
$$
对 $l$ 取平均即得 (7)。这一加强对每个固定原族成立，不能在看到坐标后再任意依赖坐标选择子族。用于谱分解稿时可直接先做该稿的预处理，再对余族应用 (7)，无需本稿 §2 额外的方向截断。


[核验程序](../experiments/verify_direction_blocks.py)直接枚举射影点和射影平面，核对平行对平方和、(3)、(4) 中的正交等式、(6) 以及 §6 中去均值的关联矩阵等式。[输出](../notes/checks/2026-12-16-direction-blocks.txt)为 $q=4,5$ 的有限样本。后续见[同一个谱余项对各条原线的限制](conlon_linewise_residual.md)。
