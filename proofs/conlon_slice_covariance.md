# 用三维切片检测终点重合

2026-12-16 · 一般反例的候选推论，待独立复核。沿用[径向投影](conlon_radial_closure.md)的实际折线。在每个起点可以直接用整数判别式检测非共面四边形。对假想反例，下面把倍率 $1$ 处缺失的匹配定位到正比例的仿射三维切片。没有要求每个方向只有很少平行线。

## 1. 每对末线的判别式

令 $V=\mathbb F_q^4$。固定 $X$，将一个记录写为 $(P,a)$，其中 $P\ne X$，首线 $XP$ 与末线 $P+a$ 都在原族，$a$ 是一维向量子空间，$a\ne\langle P-X\rangle$。一个记录代表末线上 $q-1$ 种非零第二步。对每个不含 $X$ 的三维仿射切片 $H$ 定义
$$
 v_{X,P,a}(H)=1_{P\in H} \big(1_{a\subset\operatorname{dir}H}-1/q\big).
$$
下文的内积在所有这样的 $H$ 上求和，不取平均。两个记录 $(P,a),(Q,b)$ 满足 $a\ne b$。先考察两个首线不同的情形，写
$$
 u=P-X,\qquad v=Q-X,\qquad W=\langle u,v\rangle .
$$
若 $a,b$ 都不在 $W$ 中，则有精确公式
$$
 \boxed{\qquad
 \langle v_{X,P,a}, v_{X,Q,b}\rangle =
 \begin{cases}
 0 & \dim(W+a+b)=4,\\
 q-1 & Q-P\in a+b,\\
 -1 & \dim(W+a+b)=3,\ Q-P\notin a+b.
 \end{cases}\qquad} \tag{1}
$$
第二种恰为两条末线有限相交，交点不可能是 $P,Q$ 或 $X$，所以给出真四边形。在第三种，若还满足 $u,v\notin a+b$，沿末线找 $Y,Z$ 使 $Y-X=t(Z-X)$ 有唯一的解，$t\ne0,1$ 且两步都非零。事实上在 $(W+a+b)/(a+b)$ 中 $u,v$ 都非零，故 $t$ 唯一，再用 $a\ne b$ 解出两个末端位移。若其中一个为零，则另一个也在 $W$ 中，矛盾。若 $u,v$ 中有一个在 $a+b$ 中，则没有非零倍率解，内积仍为 $-1$。反过来[径向稿 §1](conlon_radial_closure.md)中非单位倍率的每对秩三匹配恰给出第三种记录对。

**证明。** 不含 $X$ 的切片有唯一表示 $H=\{Z:\xi(Z-X)=1\}$。要求 $P,Q$ 都在 $H$ 中相当于 $\xi(u)=\xi(v)=1$，有 $q^2$ 个解。固定 $a,b$ 的非零代表。其在 $V/W$ 中独立时，$\xi(a),\xi(b)$ 联合均匀，内积为零。相关时写 $b=\lambda a+\alpha u+\beta v$，$\lambda\ne0$。两个零值事件相同当且仅当 $\alpha+\beta=0$，等价于 $Q-P\in a+b$。否则两事件互斥。对两个中心化指标求和即为 (1)。

以下补全退化情形。

* 两首线不同且恰有一个末方向在 $W$ 中，内积为零。若两个都在 $W$ 中，两个指标都为常量，方向在 $W$ 中时只有 $\langle Q-P\rangle$ 使指标为 1。在无四边形族中两末线必交于 $P$ 或 $Q$，否则四个交点互异。因此恰有一个指标为 1，内积为 $-(q-1)$。
* 首线相同且 $P\ne Q$ 时，没有允许的 $H$。若 $P=Q$ 则共有 $q^3$ 个允许的 $H$。当 $a,b$ 模去 $\langle P-X\rangle$ 后独立，内积为零。否则两零值事件互斥，内积为 $-q$。

这证明在无四边形族中，**任意两个不同末方向的记录，逐对内积都非正**。判别式 (1) 本身不需要无四边形假设。共面四边形须另验，不能从缺少正号直接断定全族无禁形。

## 2. 必须同时发生在许多切片上的平方和亏损

假设有 $|\mathcal L|\ge\delta q^4$ 条无四边形线。由[平行对界 (5a)](conlon_full_fourier_tail.md)，删去线数大于 $B q^2$ 的方向类，损失至多 $O(q^4/B)$ 条。取 $B=B_\delta$ 足够大使余族仍有至少 $\delta q^4/2$ 条线。以下所有点度和方向数均在余族上算。令 $U=\{P:d_P\le C_\delta q\}$，常数取[径向稿](conlon_radial_closure.md)要求的大小。仅限制折点在 $U$，起点任意。

令 $n_{X,H,a}$ 计首线从 $X$ 出发，在 $H\cap U$ 折向 $a$ 的记录个数。设
$$
 s_{X,H,a}=(1_{a\subset\operatorname{dir}H}-1/q)n_{X,H,a},\qquad
 D_H=\sum_{X\notin H}\sum_a s_{X,H,a}^2,\qquad
 E_H=\sum_{X\notin H}\left(\sum_a s_{X,H,a}\right)^2 .
$$
有常数 $c,C'>0$ 只依赖 $\delta$，使至少 $c q^4$ 个仿射三维切片满足
$$
 \boxed{\quad E_H+c q^5\ \le\ D_H\ \le\ C' q^5 .\quad} \tag{2}
$$
每个 $H$ 中的总和只涉及原线上点度和过点原线在片中的条数。具体地，令 $A_{XP}=1_{X\ne P,\ XP\in\mathcal L}$，$d_{P,H}$ 为片内点度。则
$$
 E_H=\sum_{X\notin H}\left(
 \sum_{P\in U\cap H} A_{XP}\left(d_{P,H}-\frac{d_P-1}{q}\right)\right)^2 . \tag{3}
$$
因为首线 $XP$ 横截 $H$，排除它不影响 $d_{P,H}$。式 (2) 约束的是**片内方向计数与片外相邻关系如何配合**。

### 2.1 总亏损

按不同末方向展开 $E_H-D_H$，对所有切片求和。由 §1，每项非正，且每个非单位倍率的秩三匹配贡献 $-1$。对预处理后的族使用[径向稿 (2)](conlon_radial_closure.md)，得
$$
 \sum_H(D_H-E_H)\ \ge\ \sum_{t\ne0,1} K_3(t)\ \gg_\delta q^9 . \tag{4}
$$
这里先按每对记录合计所有切片，未声称每个 $H$ 都有 $D_H\ge E_H$。下文需证少数异常切片承载不了 (4)。

### 2.2 切片对角项不能集中

对任意一批切片 $\mathcal B$，置 $\theta=|\mathcal B|/q^4$。有
$$
 \boxed{\quad \sum_{H\in\mathcal B}D_H\ll_\delta q^9\sqrt{\theta+1/q}.\quad} \tag{5}
$$
记 $w_{H,a}=1_{a\subset\operatorname{dir}H}-1/q$。展开 $n_{X,H,a}^2$ 的两个折点 $P,Q$。

**同折点。** 每个 $P$ 有至多 $C_\delta q^2$ 个起点。对 $a$ 求和的权重至多 $d_{P,H}+d_P/q^2$。由[三维界](conlon_path_bounds.md)有 $\sum_{P\in H} d_{P,H}\ll q^3$，故每片这部分是 $O_\delta(q^5)$。

**不同折点。** 对 $P,Q\in U\cap H$，$P\ne Q$，设 $\mathcal D_P$ 为过 $P$ 的原线方向集，写
$$
 W_H(P,Q)=\sum_{a\in\mathcal D_P\cap\mathcal D_Q}w_{H,a}^2 .
$$
可用 $r(P,Q)$ 上界共同起点数，其中 $r$ 计从 $P$ 到 $Q$ 的全部非退化折线。因为 $X$ 在片外，$XP,XQ$ 必不同。此处把 $a$ 等于首线方向的限制放宽，只增加上界。

先估计以 1 代替 $r$ 的量。令 $m_a$ 计全族 $a$ 向线数，$m_{a,H}$ 计包含在 $H$ 的 $a$ 向线数，$\pi=\operatorname{dir}H$。非平行于 $H$ 的 $a$ 向线在片中仅有一个点，故
$$
 \sum_{P\ne Q\in U\cap H} W_H(P,Q)
 \le q^2\sum_{a\subset\pi}m_{a,H}^2+q^{-2}\sum_a m_a^2
 \ll_\delta q^5+q^2 V_H,\quad
 V_H=\sum_{a\subset\pi}(m_{a,H}-m_a/q)^2 .
$$
这里用到了 $m_a\le B q^2$ 与 $\sum_{a\subset\pi}m_a\ll q^3$，后一式按平行片用三维界。由[平行类的方差恒等式](conlon_direction_blocks.md)有 $\sum_H V_H=q^2|\mathcal L|-\sum_a m_a^2/q=O(q^6)$，也可按每对不同平行线共处 $q+1$ 个切片直接展开。于是
$$
 \sum_{H\in\mathcal B}\sum_{P\ne Q\in U\cap H}W_H(P,Q)\ll_\delta(\theta+1/q)q^9 . \tag{6}
$$

对固定不同好点 $P,Q$，含两点的切片有 $q^2+q+1$ 个。除 $\langle Q-P\rangle$ 外的每个公共方向只平行于其中 $q+1$ 个，公共方向数至多 $C_\delta q$。从而 $\sum_{H\supset\{P,Q\}}W_H(P,Q)\ll_\delta q^2$。由[同端点碰撞恒等式](conlon_path_bounds.md)得
$$
 \sum_H\sum_{P\ne Q\in U\cap H} W_H(P,Q)(r(P,Q)-1)_+^2
 \ll_\delta q^2\sum_{P\ne Q}r(P,Q)(r(P,Q)-1)\ll_\delta q^9 .
$$
与 (6) 用 Cauchy，得 (5)。

先取全部切片得到 $\sum_H D_H=O_\delta(q^9)$。故 $D_H>C' q^5$ 的切片只有 $O_\delta(q^4/C')$ 个。取 $C'$ 充分大，由 (5) 这些片对 (4) 的贡献不足一半。其余每片贡献至多 $C' q^5$，即得 (2)。

## 3. 还须证明的事

若从整条线共同生成各片数据的条件推出 $\sum_H(D_H-E_H)\le o(q^9)$，即可与 (4) 矛盾。目前 (2) 本身没有排除这种亏损。尤其 (1) 中的零与负号是逐对跨片相加后得到的，不能将它们直接搬到单个切片。

[小域整数核验](../experiments/verify_slice_covariance.py)枚举每个样本中所有不同末方向的记录对，直接由切片内积和几何分类两种方式算出结果，并核对式 (3)、方差恒等式和总亏损。核验包括刻意加入非共面四边形的样本。[输出](../notes/checks/2026-12-16-slice-covariance.txt)中这些样本也可能有正的总亏损，说明只验总亏损不能判定无四边形。有限检查未验证渐近估计。
