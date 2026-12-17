# 限制到唯一折线后的切片负相关

2026-12-16 · 候选证明，待独立复核。接续[切片内积判别式](conlon_slice_covariance.md)。目标是把必要的负相关放在简单图上，将来自不同末方向的两组权重彻底分开。证明不依赖轻平行方向假设。

**固定图版本见 §8。** 可以先固定四维空间的一张图，每个切片只取它的诱导子图。该版本可独立阅读 §§1–2、§§4–6、§8，略去 §2 对 $b_L^*$ 的要求、§3 和 §4 的式 (4)。

## 1. 结论与量词

设 $\mathcal L$ 是 $\mathbb F_q^4$ 中至少有 $\delta q^4$ 条线的无四边形族，$q$ 充分大。以下点度、三角形与路径唯一性均针对**原族**。记 $U=\{P:d_P\le Cq\}$，$C=C_\delta$ 充分大。可以固定

* 一批允许的起点 $U_*=\{X:d_X\le C_*q\}$，
* 一组首线 $\mathcal F$ 和两组末线 $\mathcal A,\mathcal B$，三组使用的射影方向两两不交。

对每个仿射三维片 $H$，在 $U\cap H$ 上定义无向简单图 $G_H$。不同点 $P,Q$ 相邻的条件为

1. 直线 $PQ$ 不在原族中。
2. 原族中从 $P$ 到 $Q$ 恰有一条非退化折线 $P\to X\to Q$。
3. 该折线两条线都在 $\mathcal F$ 中，且 $X\in U_*\setminus H$。

对任一线组 $\mathcal S$ 定义
$$
 b_{\mathcal S,H}(P)=d_{\mathcal S,H}(P)-d_{\mathcal S}(P)/q,
$$
分别用该组在片内与全空间的点度。存在 $c=c_\delta>0$，至少 $c q^4$ 个不同的 $H$ 满足
$$
 \boxed{\quad
 \sum_{P,Q}G_H(P,Q)b_{\mathcal A,H}(P)b_{\mathcal B,H}(Q)
 \le -c q^5 .\quad} \tag{1}
$$
求和按有序点对，$G_H(P,Q)$ 是邻接矩阵。可使这些片还同时满足
$$
 \sum_{P,Q}G_H(P,Q)\gg_\delta q^6,\qquad
 \sum_{P\in U\cap H} |b_{\mathcal S,H}(P)|^2\ll_\delta q^3
 \quad(\mathcal S=\mathcal A,\mathcal B). \tag{2}
$$
因此两个方向互斥的点度偏差向量在同一个稠密简单图上产生了 $q^2$ 量级的归一化双线性型。两侧向量不同，式 (1) 本身不能推出负特征值。

## 2. 保留足够多的实际记录

设 $M\ll q^4$ 为原线数。由[折线界](conlon_path_bounds.md)，$\sum_Xd_X^2\ll q^6$，原线三角形共 $O(q^6)$ 个。先选 $C$ 足够大使 $U$ 上有 $\gg_\delta q^5$ 次点线关联，从而有 $\gg_\delta q^6$ 对有序相交线。每对各取两个非交点为起终点，给出 $\gg_\delta q^8$ 条折线 $X\to P\to Y$。限制 $X\in U_*$ 最多损失
$$
 C q^3\sum_{X\notin U_*}d_X\ll C q^8/C_* ,
$$
取 $C_*$ 足够大。

设 $g_L$ 为使用 $L$ 的三角形数，$b_L^*$ 为含 $L$ 的单个三维片中在 $U$ 内与 $L$ 相交的其他原线数最大值。[逐线占用界 (3)](conlon_endpoint_projection.md)给出
$$
 \sum_L b_L^*\ll q^{6-1/20},\qquad \sum_L g_L\ll q^6 .
$$
令 $\mathcal F_0$ 为满足 $g_L\le Bq^2$ 且 $b_L^*\le q^{2-1/40}$ 的线，$B$ 足够大。不满足者有 $O(q^4/B+q^{4-1/40})$ 条。每条作首线至多有 $Cq^4$ 条折线。限制首线在 $\mathcal F_0$ 后，仍余 $\gg_\delta q^8$ 条折线。

只从末线候选中去掉线数超过 $B' q^2$ 的方向类。由[平行对界 (5a)](conlon_full_fourier_tail.md)损失 $O(q^4/B')$ 条末线，每条至多影响 $Cq^4$ 条路径，故取 $B'$ 足够大，路径数仍为 $\gg_\delta q^8$。首线、原族度数和路径唯一性均不变。

按射影方向独立二染色，第一色在 $\mathcal F_0$ 中的线作 $\mathcal F$，第二色的末线候选作 $\mathcal T$。每条折线首末方向不同，故可固定染色使剩余首线在 $\mathcal F$、末线在 $\mathcal T$ 的折线仍有 $\gg_\delta q^8$ 条。

记 $K_3(t)$ 为只使用这些折线的[径向匹配数](conlon_radial_closure.md)。有
$$
 \sum_{t\ne0,1} K_3(t)\gg_\delta q^9 . \tag{3}
$$
直接按起点 $X$ 及终点相对起点的方向分入 $O(q^7)$ 个格，Cauchy 给出 $\gg_\delta q^9$ 个有序对。倍率 $1$ 的项由原族同端点碰撞界至多 $O(q^8)$。其余同平面项按[径向稿 §§2.1–2.2](conlon_radial_closure.md)至多 $O(q^{9-1/10})$。这些上界在限制路径后仍成立。

## 3. 非唯一中点不能贡献主量级的径向匹配

从 (3) 的每个匹配取出两折点构成的折线 $P\to X\to Q$，令 $W$ 为 $XP,XQ$ 张成的仿射平面。两末方向 $a,b$ 都不在 $\operatorname{dir}W$ 中，在商空间 $V/\operatorname{dir}W$ 中投影为同一射影点。固定两个末方向及折线，至多给一次非单位倍率匹配，见[切片判别式 §1](conlon_slice_covariance.md)。

若 $PQ$ 在原族中，三条线组成三角形，至多 $O(q^6)$ 条这样的折线，各有 $O(q^2)$ 对末方向。若 $P,Q$ 间有另一路径，两条折线须共用首线或共用末线，否则形成四边形。交换 $P,Q$ 后设共用 $L=PX$。则 $Q$ 为一个以 $L$ 为对边的三角形顶点，$X$ 是它在 $L$ 上的顶点之一。固定此带标记三角形，$P$ 可沿 $L$ 变化，$W$ 已固定。

在 $Q$ 处选末方向 $b$，至多 $Cq$ 种。此时 $P$ 处末线必须在 $W$ 与 $b$ 张成的三维片中。对 $P\in L\cap U$ 合计至多 $b_L^*$ 种。于是这部分有序匹配总共至多
$$
 O(q^6\cdot q\cdot q^{2-1/40})=o(q^9).
$$
故 (3) 中仍有 $\gg_\delta q^9$ 对满足 §1 的前两个条件。

## 4. 将总负贡献放在简单图上

记 $\mathcal D_P$ 为过 $P$ 的 $\mathcal T$ 方向集，$w_a=1_{a\subset\operatorname{dir}H}-1/q$。先定义
$$
 S_H=\sum_{P,Q}G_H(P,Q)
 \sum_{\substack{a\in\mathcal D_P,\ b\in\mathcal D_Q\\ a\ne b}}w_a w_b .
$$
固定 §3 保留的 $P,X,Q$，允许的片恰为含 $P,Q$ 而不含 $X$ 的所有 $H$。按[逐对符号判别](conlon_slice_covariance.md)，每个不同方向对跨片求和非正，每个非单位倍率秩三匹配给 $-1$。故
$$
 \sum_H S_H\le -c_0 q^9 . \tag{4}
$$
这里的量是**有符号**的。仅有 (4) 不能排除少数片贡献全部负值。下面给出单侧的非集中界。

### 4.1 全部路径、同折点和相邻点

对 $X\in U_*\setminus H$ 及 $a$，令
$$
 z_{X,H,a}=w_a\#\{P\in U\cap H:XP\in\mathcal F,\ a\in\mathcal D_P\},\quad
 E_H=\sum_X(\sum_a z_{X,H,a})^2,\quad D_H=\sum_{X,a}z_{X,H,a}^2 .
$$
则 $E_H-D_H$ 计所有不同末方向对，包括 $P=Q$ 和每个可选的 $X$。这里尚未限制唯一性。
对任意片集 $\mathcal C$，记 $\theta=|\mathcal C|/q^4$，有
$$
 \sum_{H\in\mathcal C}D_H\ll_\delta q^9\sqrt{\theta+1/q}. \tag{5}
$$
沿用[对角界 §2.2](conlon_slice_covariance.md)即可。那里 $W_H(P,Q)$ 只用末线方向，方差公式用 $\mathcal T$，$r(P,Q)$ 与碰撞次数均可用原族上界。限制起点和首线只会减少对角项。

记 $h_H(P)=d_{P,H}+C+1$，其中度数按原族计。由[局部折线不等式 §3–4](conlon_path_bounds.md)，每片在 $U$ 上有
$$
 \sum_{P\in U\cap H} h_H(P)^2\ll_\delta q^3,\qquad
 \max_{P\in U\cap H}h_H(P)\ll_\delta q.
$$
这也证明了 (2) 中的向量界。每个 $P$ 处 $\sum_{a\in\mathcal D_P}|w_a|\le h_H(P)$。同折点项绝对值合计至多 $Cq^2\sum_P h_H(P)^2\ll q^5$。若原族有 $PQ$ 线，从 $P$ 到 $Q$ 的非退化折线与该线构成三角形。这一部分不能将每对 $P,Q$ 当成只有一个中点，下面单独控制。

对一条线 $L$ 及 $Q\notin L$，令 $k_{LQ}$ 是经过 $Q$ 且有限遇 $L$ 的原线数，若此数小于 2 则置零。每两个不同的交点给出以 $Q$ 为顶点、$L$ 为对边的三角形。因此
$$
 \sum_{Q\notin L}k_{LQ}^2\le 4g_L .
$$
有 $PQ$ 线时，取 $L=PX$，此时 $QX$ 与 $QP$ 都计入 $k_{LQ}$。有重复路径时，按 §3 选择共用边，交换次序后同样取 $L=PX$。这里仅用到两条具有相同端点的不同折线须有共用首线或共用末线。所以这两类被删项的绝对值之和至多
$$
 R_H=2\sum_{\substack{L\in\mathcal F,\ L\pitchfork H\\ P=L\cap H\in U}}
 h_H(P) \sum_{Q\in (U\cap H)\setminus L} k_{LQ}h_H(Q) . \tag{6}
$$
其中 $L\pitchfork H$ 表示横截，每个 $L,H$ 决定唯一 $P$，可能的 $X$ 数由 $k_{LQ}$ 控制。$R_H$ 也控制不要求两末方向不同的绝对值和。

### 4.2 以三角形对边为索引的二阶矩

对固定 $L\in\mathcal F$ 写 $k_Q=1_{Q\in U\setminus L} k_{LQ}$，则 $\sum k_Q^2,\sum k_Q\ll q^2$。断言
$$
 \sum_H\left(\sum_{Q\in H}k_Q h_H(Q)\right)^2\ll_\delta q^6 . \tag{7}
$$
常数部分由逐点 $k_Q$ 展开，使用单点在 $O(q^3)$ 个片内、不同两点在 $O(q^2)$ 个片内。对含度部分，令 $m_N=\sum_{Q\in N} k_Q$，$N$ 遍历原线。有
$$
 \sum_N m_N\ll q^3,\qquad
 \sum_N m_N^2\le q\sum_Q d_Q k_Q^2\ll q^4 .
$$
先按片内原线写成 $\sum_{N\subset H} m_N$ 再平方。同一线在 $O(q^2)$ 个片内，异面线对只在一个片内，故这两类贡献共 $O(q^6)$。同向线权和至多 $\sum_Q k_Q\ll q^2$，平行对的权积和为 $O(q^5)$。相交异线对的权积和也至多 $O(q^5)$。事实上以 $A$ 表示原族无自环点邻接矩阵，$D=\operatorname{diag}(d_Q)$，有
$$
 \sum_Z\left(\sum_{N\ni Z} m_N\right)^2=\|(D+A)k\|_2^2\ll q^5 .
$$
这里 $\|D k\|_2^2\ll q^4$，$(A^2)_{QQ}=(q-1)d_Q$。不同好点间 $(A^2)_{QR}\le q-2+r(Q,R)\ll q$，因为固定一条折线，其余每条都须共用它的首线或末线，条数至多 $d_Q+d_R$。所以 $\|A k\|_2^2\ll q^2\sum k_Q^2+q(\sum k_Q)^2\ll q^5$。共面异线对各在 $q+1$ 个片内，证明 (7)。

对 (6) 在每个 $H$ 用 Cauchy，第一因子的平方至多 $Cq\sum_{P\in U\cap H}h_H(P)^2\ll q^4$。第二因子的平方对所有片合计由 (7) 至多 $O(q^{10})$。从而
$$
 \sum_H R_H^2\ll q^{14},\qquad
 \sum_{H\in\mathcal C}R_H\ll q^9\sqrt\theta . \tag{8}
$$
结合 §4.1，
$$
 |S_H-(E_H-D_H)|\ll q^5+R_H .
$$
故 $\sum_H E_H\ll q^9$，用到了 (4)、(5)、(8)。而任意 $\mathcal C$ 上
$$
 \sum_{H\in\mathcal C}(-S_H)_+ \ll q^9\sqrt{\theta+1/q}.
$$
删去 $E_H+D_H+R_H>C_1 q^5$ 的片，仅损失 (4) 中任意小的固定比例，取 $C_1$ 充分大即可。余下有 $\gg_\delta q^4$ 个片同时满足 $S_H\le -c_1q^5$ 和 $E_H+D_H+R_H\le C_1q^5$。

## 5. 固定同一个末方向二分

把 $\mathcal T$ 按方向独立等概率分为 $\mathcal A,\mathcal B$。记 (1) 左端为 $Z_H$。对 §4 选中的片，$\mathbb E Z_H=S_H/4$。还有
$$
 \mathbb E |Z_H|^2\ll_\delta q^{10}.
$$
为证明此式，暂时恢复所有起点合格的路径，包含同折点。恢复的误差至多 $O(q^5+R_H)$。把 $z_{X,H,a}$ 视为关于 $X$ 的实向量 $z_a$，方向分组的独立符号记为 $\epsilon_a$。恢复后的量为
$$
 \frac14\left(E_H-\|\sum_a\epsilon_a z_a\|_2^2\right).
$$
展开四次方后只有成对的指标保留，故 $\mathbb E\|\sum_a\epsilon_a z_a\|_2^4\le 3(\sum_a\|z_a\|_2^2)^2=3D_H^2$，得证。由 Cauchy，$Z_H\le -c_1q^5/8$ 的概率有正常数下界。对片数取期望就能固定同一组 $\mathcal A,\mathcal B$ 使 (1) 成立。

## 6. 简单图的边数

以下只用 §2 的首线计数。每个 $X$ 所接的候选折点集合为
$$
 T_X=\{P\in U:P\ne X,\ XP\in\mathcal F\}.
$$
由 §2 有 $\sum_{X\in U_*}|T_X|\gg q^6$，因为每次选折点后至多 $Cq^2$ 个末线终点。Cauchy 得 $\sum_{X\in U_*}|T_X|(|T_X|-1)\gg q^8$。同首线对为 $O(q^7)$，其余因相邻、重复而删的有 $O(q^7)$ 个。故有 $\gg q^8$ 对 $P,Q$ 满足前两项、其唯一中点 $X\in U_*$ 且两线属于 $\mathcal F$。

对这样的有序对组成的固定简单图 $G$，取均匀随机片 $H$。令 $Y$ 计两端都在片内的有序边数，则 $\mathbb E Y\gg q^6$ 且 $\operatorname{Var}Y=O(q^{11})$。确实两边四个端点仿射独立时共同入片概率为 $(1+O(1/q))q^{-4}$。仿射秩至多二的四元组至多 $O(q^{14})$ 组，秩恰二时概率 $O(q^{-3})$。秩一的四元组至多 $O(q^{10})$ 组，概率 $O(q^{-2})$。这里仿射秩指仿射包的维数，每组有序端点确定边。故除 $O(q^3)$ 个片外都有 $Y\gg q^6$。中点 $X$ 也在片内时必须同时包含两条相交首线，原图每条边至多有 $q+1$ 个这样的片。故再舍去 $O(q^3)$ 个片后有 (2) 的边数下界。

## 7. 片外中点版本还缺什么

(1) 把负相关限制到没有直接连线、没有重复折线的点对，并使用两批互不平行的末线。筛选时仍允许原族有三角形、平行对和高点。该结论没有推出矛盾。两组权重均由整条末线在片中的包含关系生成。一般稠密图和任意两个有界二阶矩的权向量完全可以产生这种负相关。
## 8. 固定四维简单图的诱导子图

**定理。** §1 中只要求 $P,Q$ 不直接相邻且存在一条中点 $X\in U_*$、两线均在 $\mathcal F$ 中的非退化折线。允许原族中还有其他路径，中点也可以在片内。每个点对只计一次，仍可得到 (1) 和 (2)。此时先定义全空间的简单图 $G$，再取各片的诱导子图 $G[U\cap H]$。对每条无向边预先任取一个合格中点，以此区分片内和片外。三组线和所取的片不要求与 §1 同时实现。该版本无需局部平面集中界、径向投影定理或逐线超平面占用界。

### 8.1 固定边的精确公式

仍按 §2 选线，首线候选只需 $g_L\le Bq^2$。对任意不同的 $P,Q$ 和不同的末方向 $a,b$ 有
$$
 \sum_{H\supset\{P,Q\}} w_a w_b
 =q\,1_{\{Q-P\in (a+b)\setminus(a\cup b)\}}
    -\frac{q-1}{q^2}. \tag{9}
$$
事实上含两点的片有 $q^2+q+1$ 个，含方向 $a$ 的有 $q+1$ 个（若 $a=\langle Q-P\rangle$ 则是全部）。同时含 $a,b$ 的片数在 $Q-P\in a+b$ 时为 $q+1$，否则为 1。展开即得 (9)，包括 $a$ 或 $b$ 平行于 $PQ$ 的情形。

指标为 1 正好表示从 $P$ 沿 $a$，再沿 $b$ 到 $Q$ 有一条非退化折线。当 $P,Q$ 是 $G$ 的边且 $a\in\mathcal D_P,b\in\mathcal D_Q$，这将给出一条与原折线边线全异的第二条折线，因为首线组与末线组方向不交。中点相同会迫使两条首线重合，故得到真四边形，指标只能为零。令 $S_H^{\rm all}$ 为 §4 的 $S_H$ 改用 $G[U\cap H]$ 后的值。精确得到
$$
 \sum_H S_H^{\rm all}
 =-\frac{q-1}{q^2}\sum_{P,Q}G(P,Q)
 \left(d_{\mathcal T}(P)d_{\mathcal T}(Q)-|\mathcal D_P\cap\mathcal D_Q|\right)
 \le -c_2q^9 . \tag{10}
$$
为看最后一步，按 §6 的 $T_X$，令 $s_X=\sum_{P\in T_X} d_{\mathcal T}(P)$。由 §2 的路径计数有 $(q-1)\sum_{X\in U_*}s_X\gg q^8$，故 $\sum_{X\in U_*}s_X^2\gg q^{10}$。同一首线上的折点对（包括同折点）、相邻点对和有重复路径的点对共 $O(q^7)$ 次，权重每次至多 $C^2 q^2$。公共方向项也至多 $Cq\cdot q^8$，故得 (10)。

### 8.2 片内中点项的负贡献有逐片上界

令 $I_H=S_H^{\rm all}-S_H$。本节的 $S_H$ 只用选定中点在片外的边，每条边只计一次。与 §4 的区别在于有多条折线的点对也可保留一条。§4.1–4.2 的删项上界仍适用，因为每个被删的片外中点仍涉及相邻或重复的点对。对 $I_H$ 中一条有序边，令 $N_{PQ}$ 是所有异向末线对中 $w_a w_b<0$ 的绝对值之和。有
$$
 N_{PQ}\le C(d_{P,H}+d_{Q,H}).
$$
因为负项有一个方向平行于片，另一个方向至多 $Cq$ 种，每项绝对值至多 $1/q$。中点在片内时 $PX,QX$ 都包含在 $H$ 中。对片内原线 $L$ 置
$$
 j_L=\sum_{P\in L\cap (U\cup U_*)} d_{P,H}.
$$
由[局部折线计数 §3](conlon_path_bounds.md)，$\sum_{L\subset H}j_L^2\ll q^4$。具体地，令 $t_L=\sum_{P\in L\cap(U\cup U_*)}(d_{P,H}-1)$，则 $j_L\le q+t_L$。片内有 $O(q^2)$ 条线，$\sum t_L\ll q^3$。展开 $\sum t_L^2$，相同交点部分至多 $O(q)\sum t_L$，不同交点部分是两端线之间的路径数，至多片内线数平方加 $O(q)\sum t_L$。

对 $d_{P,H}$ 项先选 $PX=L$。沿 $L$ 对 $P$ 求权和至多 $j_L$，沿 $L$ 对 $X$ 及其余点 $Q$ 求选择数至多 $qj_L$。故
$$
 \sum_{(P,Q)\text{ 用片内中点}}N_{PQ}\ll q\sum_{L\subset H} j_L^2\ll q^5 . \tag{11}
$$
所以 $I_H\ge-O(q^5)$，且其中所有单项的绝对值和至多 $I_H+O(q^5)$。

### 8.3 同一分组、许多诱导子图

由 §4.1–4.2 的误差估计（这些估计不使用 (4)）及 (11)，
$$
 S_H^{\rm all}= E_H-D_H+I_H+O(q^5+R_H),\qquad
 \sum_H(E_H+D_H+R_H+|I_H|)\ll q^9.
$$
第二式用 (5)、(8)、(10)、$E_H\ge0$ 和 $I_H\ge-O(q^5)$。对任意 $\mathcal C$ 仍有
$$
 \sum_{H\in\mathcal C}(-S_H^{\rm all})_+
 \ll_\delta q^9\sqrt{|\mathcal C|/q^4+1/q}.
$$
故 $\gg_\delta q^4$ 个片各自有 $S_H^{\rm all}\le-c_3 q^5$ 且 $E_H+D_H+R_H+|I_H|\ll_\delta q^5$。对这些片照 §5 做同一次随机方向二分。加入片内中点对二分后的量影响至多 $|I_H|+O(q^5)$，由 (11) 可知这对每种二分都成立。二阶矩界仍是 $O_\delta(q^{10})$，故可以固定两组末线，得到 (1)。边数界见 §6，向量界见 §4.1。

### 8.4 剩余的相交问题

令 $R_{\mathcal A,\mathcal B}(P,Q)$ 计先沿 $\mathcal A$、后沿 $\mathcal B$ 从 $P$ 到 $Q$ 的折线。对选定的三组线，(9) 逐边给出
$$
 \sum_H\sum_{P,Q\in U\cap H}G(P,Q)b_{\mathcal A,H}(P)b_{\mathcal B,H}(Q)
 =q\sum_{P,Q}G(P,Q)
 \left(R_{\mathcal A,\mathcal B}(P,Q)-\frac{q-1}{q^3}d_{\mathcal A}(P)d_{\mathcal B}(Q)\right).
$$
故只在全体切片上求和会回到原有的不相交条件。新限制在于常数比例的**单片**必须有 (1) 的负相关，且同一个 $G$、同一个方向分组要同时实现它。尚未证明这种相容性不可能。这里采用存在性定义，建图时无需查询 $\mathcal A,\mathcal B$ 间的折线数。四个边方向分属上述三组时，两种路径一旦共享端点即产生真四边形。

## 9. 核验范围

[脚本](../experiments/verify_simple_slice_graph.py)在 $q=3,4,5,7$ 上使用贪心线族，枚举全部仿射三维片。核对三角形权重、按原族判定唯一性、两种图的删项上界、随机符号展开、固定边的片内中点出现次数及 (10) 的整数等式。[输出](../notes/checks/2026-12-16-simple-slice-graph.txt)中仅 $q=3$ 的样本包含三角形。其余样本用于核对无三角形时的项。没有用小域数据检验渐近指数或选择常数。
