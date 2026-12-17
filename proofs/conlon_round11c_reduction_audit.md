# Conlon 第十一轮 C · 约化 $M_4(\mathcal K_q)\le\max_\alpha M_4(\mathcal F_\alpha)+q^{7/2}+6q^3$ 的独立审稿

2026-12-17。身份：独立、对抗性审稿人。审稿对象是 [route_round8_contact_k5_and_wf_2plus2.md](route_round8_contact_k5_and_wf_2plus2.md) 第 1 节（引理 1.1、定理 1），以及 [conlon_round8_wenger3d_test.md](conlon_round8_wenger3d_test.md) §5.2 的部分复核和修补。方法：每一步自己重推；能在小域上穷举的，用**从头写的**脚本核对，没有 import 作者或前一位复核者的任何脚本。

- 脚本：`experiments/round11c_common.py`（有限域 $\mathbb F_q$，$q\in\{2,3,4,5,7,8,9\}$，含特征 2、3 的扩域；$\mathcal K_q$；按定义判定四边形的三种独立实现）、`round11c_lemma11.py`、`round11c_planar.py`、`round11c_literal.py`、`round11c_global.py`、`round11c_controls.py`、`round11c_constants.py`。
- 输出：[2026-12-17-round11c.txt](../notes/checks/2026-12-17-round11c.txt)。
- 没有修改任何已有文件，没有 git commit。

**四边形只按定义判定**：四条互异的线 $l_1,\dots,l_4$，$l_i\cap l_{i+1}=\{P_i\}$（下标模 4），四个 $P_i$ 互异且有限。允许三角形、平行线、共点线。

## 0. 判决表

| # | 对象 | 判决 | 要点 |
|---|---|---|---|
| 1 | 引理 1.1：$\mathcal K_q$ 的每个三角形落在一张 $\Pi_{a,b,e}$ 中；三角形总数公式；$\mathcal F_\alpha$ 无三角形 | **正确** | 辛形式证明逐步核对无误。另给一个不用辛几何的直接证明（§2.2）。$q=2,3,4,5$ 穷举全部三角形（$q=5$ 共 125000 个），跨平面三角形 0 个，总数与公式一致。$q=7,8,9$ 抽样 |
| 2 | 平面内：网格排除、情形 I（$u_1\ge3$） | **正确** | — |
| 3 | 平面内：情形 II（$u_1\le2$）原文论证 | **有缺口（证明错，结论对）** | 原文以任意一对线的交点 $O$ 为中心，这一步是错的。按原文选的中心，最坏会有 $q-3$ 条线不过它（$q=7$ 时 4 条，$q=8$ 时 5 条），"每平面至多丢 3 条"不能由原文推出。$q=7$ 的全局族中有 4 张平面出现这种情形 |
| 4 | round8 复核稿 §5.2 的修补（取重数最大的点） | **正确且完整** | 每平面实际至多丢 **1** 条（原文写 3）。$q\le9$ 穷举全部无四边形平面线集（$q=9$ 共 3142702 个）：0 例外 |
| 5 | 退化情形：共点、平行、一线属于两平面、$\lvert S'\rvert\le3$、$u_1=0$ | **全部覆盖** | 每条 $\mathcal K_q$ 线恰属于一张 $\Pi$。两张不同的 $\Pi$ 至多共有一条竖直纤维，而竖直纤维不是族中的线 |
| 6 | 全局组装：$\alpha$ 良定义，$\mathcal L_{\rm par}=\mathcal L\cap\mathcal F_\alpha$ 是某个 $\mathcal F_\alpha$ 的无四边形子族 | **正确** | — |
| 7 | 星部分：$\mathcal G_{\rm star}$ 无 $C_4$；按纤维分块用 Reiman 界 | **正确** | 另有一点原文没说：$\mathcal G_{\rm star}$ 的 4-圈必落在同一纤维块内，所以按纤维分块相对于"$\mathcal G_{\rm star}$ 无 $C_4$"没有损失（§4.3） |
| 8 | 常数 $q^{7/2}+6q^3$ | **正确，可改进** | 对一切 $q\ge2$ 成立。修补后的计数给出 $q^{7/2}+3q^3$（§5） |
| 9 | 整体：$M_4(\mathcal K_q)\le\max_{\alpha}M_4(\mathcal F_\alpha)+q^{7/2}+6q^3$ | **成立**（情形 II 换用修补论证） | 反方向 $\max_\alpha M_4(\mathcal F_\alpha)\le M_4(\mathcal K_q)$ 平凡。所以两者相差 $O(q^{7/2})$ |

**结论**：约化成立。唯一的实质缺口在原文情形 II 的证明，round8 复核稿的修补正确地补上了这个缺口。所有数值检查都没有发现反例。§6 给出干净的重述和完整证明。

## 1. 记号

$K=\mathbb F_q$，$q$ 为任意素数幂（含特征 2）。$L(a,b,c,d,e)=\{(x,ax+b,cx+d,bx+e):x\in K\}$，$\mathcal K_q$ 为全部 $q^5$ 条这样的线，它们两两不同，因为每条线是 $x$ 的图像。标签 $\tau=(a,b,e)$，平面 $\Pi_\tau=\{(x,ax+b,z,bx+e)\}$，平面坐标为 $(x,z)$。纤维 $F_{x,y,w}=\{(x,y,z,w):z\in K\}$。

- 投影 $\rho:(x,y,z,w)\mapsto(x,y,w)$ 把 $L(a,b,c,d,e)$ 映成三维 Wenger 线 $W(a,b,e)=\{(x,ax+b,bx+e)\}$，而 $\Pi_\tau=\rho^{-1}(W(\tau))$。所以每条 $\mathcal K_q$ 线恰在一张 $\Pi$ 中（$\tau$ 由线决定），并且 $\Pi_\tau$ 中的 $\mathcal K_q$ 线恰为平面上的 $q^2$ 条非竖直线 $z=cx+d$。
- 两条不同的 Wenger 线至多交于一点：$a=a'$ 时由 $y$ 坐标得 $b=b'$，再由 $w$ 坐标得 $e=e'$；$a\ne a'$ 时交点的 $x$ 唯一。所以两张不同的 $\Pi$ 至多共有一条纤维，而纤维不是 $\mathcal K_q$ 的线。【数值：$q=2,\dots,5$ 全部平面对，0 例外；每条纤维恰在 $q$ 张平面中】

## 2. 引理 1.1

### 2.1 原文的辛形式证明：逐步核对

- 点 $X\mapsto[1:x:y:z:w]$。$X_0=[1:0:b:d:e]$，$X_\infty=[0:1:a:c:b]$。$\Omega(U,V)=(u_0v_4-u_4v_0)+(u_1v_2-u_2v_1)$。计算得 $\Omega(X_0,X_\infty)=b-b=0$，所以每条线是全迷向的。$\ker\Omega=\langle e_3\rangle$ 是 $z$ 方向，$\operatorname{rank}\Omega=4$。在特征 2 中 $\Omega$ 仍然交错（$\Omega(U,U)=0$ 逐项成立）。
- 三角形三线共面，三个顶点线性无关，张成 $W_\Pi$（3 维）。任意两个顶点同在一条三角形边上，所以 $\Omega$ 在 $W_\Pi$ 上恒为 0。
- 若 $W_\Pi\cap\ker\Omega=0$，则 $W_\Pi$ 在 $K^5/\ker\Omega$（非退化，4 维）中的像是 3 维全迷向子空间，与"至多 2 维"矛盾。所以 $e_3\in W_\Pi$，即 $\Pi$ 含竖直方向，$\rho(\Pi)$ 是一条线，等于 $\rho(L_1)=W(\tau_1)$。三条线同理，标签相同。**无误。**

### 2.2 独立的直接证明（不用辛几何）

设 $L_1,L_2,L_3$ 两两交于互异点 $X_{12},X_{23},X_{13}$。

- 若 $\rho(L_1)=\rho(L_2)\ne\rho(L_3)$：$X_{13},X_{23}$ 都在 $\rho(L_1)\cap\rho(L_3)$（单点）上方，所以 $x$ 坐标相同。二者都在 $L_3$ 上，而 $L_3$ 每个 $x$ 只有一点，于是 $X_{13}=X_{23}$，矛盾。
- 若三条投影两两不同：三个投影点中有两个重合时，例如 $\rho X_{12}=\rho X_{13}$，二者都在 $L_1$ 上且 $x$ 相同，于是 $X_{12}=X_{13}$，矛盾。所以投影是 Wenger 中的三角形。但 Wenger 无三角形：过点 $X$ 的 Wenger 线方向为 $(1,a,y_0-ax_0)$，全部落在平面 $\pi_X:w-w_0=y_0(x-x_0)-x_0(y-y_0)$ 中，而 $\pi_X$ 的方程决定 $X$。三角形所在平面同时是 $\pi_{X_{12}}$ 与 $\pi_{X_{13}}$，所以 $X_{12}=X_{13}$，矛盾。
- 所以三条投影相同，三线同在一张 $\Pi$ 中。

在平面内，三条线构成三角形当且仅当斜率两两不同且不共点。共点的截距三元组为 $q^2$ 个（每个共点位置一个），所以总数为 $q^3\binom q3(q^3-q^2)$。在 $\mathcal F_\alpha$ 中，同一 $\Pi$ 的线斜率相同、互相平行，所以 $\mathcal F_\alpha$ 无三角形。

**数值**：$q=2,3,4,5$ 穷举全部三角形，得 $0,\ 486,\ 12288,\ 125000$，与公式一致，跨平面三角形 0 个（$q=4$ 是特征 2）。$q=7,8,9$ 随机取顶点，共 68 万余个三角形关联，跨平面 0 个。

## 3. 平面内的情形分析

设 $S=\mathcal L\cap\mathcal K_\tau$，看作 $AG(2,q)$ 中一组非竖直线。$S$ 无四边形是 $\mathcal L$ 无四边形的推论。$u_1\ge u_2\ge\cdots$ 为各斜率类的大小。

### 3.1 网格与情形 I：正确

- **网格。** 若 $u_1,u_2\ge2$，取 $p_1\parallel p_2$ 与 $r_1\parallel r_2$，则 $(p_1,r_1,p_2,r_2)$ 是四边形：同类的两线不交，所以四个交点互异。
- **情形 I。** 设 $u_1\ge3$，类外有 $\ell'\ne\ell''$。由 $u_2\le1$，二者不平行，交于 $P$。$P$ 至多在大类的一条线上，所以可取 $\ell_1,\ell_2$ 不过 $P$。$(\ell_1,\ell',\ell_2,\ell'')$ 的四个交点：相邻的两个，要么一个在 $\ell_1$ 上、一个在 $\ell_2$ 上（二者平行，不交），要么相等就意味着 $P\in\ell_1$ 或 $P\in\ell_2$。对角的两个也分别在 $\ell_1$ 与 $\ell_2$ 上。所以四点互异，构成四边形。故类外至多 1 条线。原文无误。

### 3.2 情形 II 的原文论证：有缺口

原文：$\ell_a,\ell_b$ 交于 $O$，$\ell_c$ 不过 $O$，构成三角形 $OPQ$；"任何第四条不过 $O$ 的线 $\ell_d$ 都会闭合四边形"。若 $\ell_d$ 过 $Q=\ell_b\cap\ell_c$，则 $\ell_b,\ell_c,\ell_d$ 三线共点。四条线中若有三线共点，就不可能有四边形：4-圈有 4 条边，必含这三条线中至少两对，而这两对的交点都是同一个共点。所以原文的推断是错的。round8 复核稿指出的正是这一点，我确认无误。

**缺口不只在措辞。** 原文没有说明中心 $O$ 怎样选，实际上是取任意一对线的交点。以这样的 $O$ 为中心，不过 $O$ 的线可以远多于 2 条：$S'$ 是 $k$ 条共点于 $Q$ 的线再加 1 条线 $\ell_a$，取 $O=\ell_a\cap\ell_b$（$\ell_b$ 过 $Q$），则有 $k-1$ 条线不过 $O$。穷举（`round11c_literal.py`）得到，在情形 II 的 $S'$ 中，按原文选的中心之外最多有 $0,1,2,4,5$ 条线（$q=3,4,5,7,8$），一般为 $q-3$。所以原文的证明推不出"每平面至多丢弃 3 条"。若照字面执行，丢弃数可以达到 $\Theta(q^4)$，正好是要约化掉的量级。显式例子（$q=5$，平面坐标 $(x,z)$）：$S'=\{z=x,\ z=2x,\ z=3x,\ z=4x+1\}$ 无四边形。$\ell_a=\{z=x\}$ 与 $\ell_b=\{z=4x+1\}$ 交于 $O=(3,3)$，而 $z=2x$、$z=3x$ 都不过 $O$。

### 3.3 修补：正确且完整

**引理 A。** 设 $S'$ 是 $AG(2,q)$ 中两两不平行、无四边形的线集。则存在点 $O$，使 $S'$ 中至多一条线不过 $O$。若 $\lvert S'\rvert\ge4$，**任意**重数最大的点都满足要求。

*证明。*
1. 四条两两不平行、无三线共点的线有 6 个互异交点，按任意循环次序都构成四边形。所以 $S'$ 中任意四条线必有三线共点。
2. $\lvert S'\rvert\le2$：取公共点（或线上任一点），不丢线。$\lvert S'\rvert=3$：若共点，不丢线；否则取任两条的交点，丢 1 条。
3. $\lvert S'\rvert\ge4$：设 $O$ 是重数最大的点，重数 $m\ge3$。若 $\ell,\ell'$ 都不过 $O$，二者交于 $R\ne O$。过 $O$ 的线中至多一条过 $R$，所以可取两条 $b,c$ 过 $O$ 而不过 $R$。则 $\{\ell,\ell',b,c\}$ 中没有三线共点：$\{\ell,\ell',\cdot\}$ 只能共点于 $R$，$\{\cdot,b,c\}$ 只能共点于 $O$。这与第 1 步矛盾。$\square$

**引理 A'（射影形式，统一情形 I 与 II）。** 任何无四边形的平面线集 $S$ 中，除至多一条外，所有线过同一个射影点（有限点或一个方向）。这与 [conlon_path_bounds.md](conlon_path_bounds.md) §1 的平面引理是同一个命题。证明与上面相同：把平行看作在无穷远点相交；四条无三线射影共点的线中，平行对构成 $K_4$ 中的一个匹配，可以扩成完美匹配，它的补是一个 4-圈，这个 4-圈的相邻交点都有限且互异。

**由此每平面至多丢弃 1 条。**
- 情形 I：丢弃 $\le1$。
- 情形 II：$\alpha$ 类（$\le2$ 条）进入 $\mathcal L_{\rm par}$。剩下的 $S'$ 两两不平行：若 $u_1=2$，由网格引理 $u_2\le1$；若 $u_1\le1$，本来就两两不平行。对 $S'$ 用引理 A，丢弃 $\le1$。
- 这对 $\alpha$ 在并列最大类之间的**任何**取法都成立。

原文的 $3q^3$ 与 $4q^3$ 因此可以改为 $q^3$。

**数值**（`round11c_planar.py`）：对 $q=2,3,4,5,7,8,9$，回溯枚举 $AG(2,q)$ 中**全部**无四边形的非竖直线集，个数分别为 15、202、1917、12406、256082、938489、3142702。检查项与结果：
- 网格、情形 I、情形 II（任一 $\alpha$ 取法，非星线 $\le1$）、"任一重数最大点均可"、射影形式：违例全为 0。
- 情形 II 中非星线的最大值是 1，确实可以取到。
- 四条两两不平行且无三线共点的线必含四边形：$q=4,\dots,9$ 全部这样的四元组都成立，0 例外。

### 3.4 退化构形

| 构形 | 处理 |
|---|---|
| 平行线 | 网格引理、情形 I；$S'$ 中由 $u_2\le1$ 无平行 |
| 共点线 | 情形 II 的星；三线共点使四边形不可能，这正是原文缺口的来源（§3.2） |
| 一线在两平面中 | 不可能（§1） |
| $u_1=0$ | 空平面，$\alpha(\tau)$ 任取 |
| $u_1=1$ | $\alpha$ 取任一条线的斜率，该线进入 $\mathcal L_{\rm par}$；其余 $S'$ 照常处理 |
| $u_1=2$ 且 $O$ 在一条 $\alpha$ 线上 | 无影响：$\alpha$ 线已进入 $\mathcal L_{\rm par}$，星只由 $S'$ 构成 |
| $\lvert S'\rvert=1$ | $O_\tau$ 取该线上任一点，贡献 $q-1$ 条边 |

## 4. 全局组装

### 4.1 $\alpha$ 与 $\mathcal L_{\rm par}$：正确

$\alpha(\tau)$ 对每个 $\tau\in K^3$ 取一个值（最大类的斜率；空平面任取），所以 $\alpha:K^3\to K$ 良定义。$\mathcal F_\alpha$ 对每个 $(a,b,d,e)$ 恰有一条线。按构造 $\mathcal L_{\rm par}=\{L\in\mathcal L:c(L)=\alpha(\tau(L))\}=\mathcal L\cap\mathcal F_\alpha$，它是无四边形族的子族，所以 $\lvert\mathcal L_{\rm par}\rvert\le M_4(\mathcal F_\alpha)\le\max_\alpha M_4(\mathcal F_\alpha)$。遗留族确实是某个 $\mathcal F_\alpha$ 的子族，并且无四边形。

$\mathcal L=\mathcal L_{\rm par}\sqcup\mathcal L^{\rm star}\sqcup\mathcal D$，丢弃集满足 $\lvert\mathcal D\rvert\le q^3$。

### 4.2 $\mathcal G_{\rm star}$ 无 $C_4$：正确

边为 $(\tau,Y)$，其中 $Y\ne O_\tau$ 且 $Y$ 在 $\tau$ 的某条星线上。

- 同一 $\tau$ 的两条星线只交于 $O_\tau$，所以每条星线贡献 $q-1$ 条互不相同的边，$\lvert E\rvert=(q-1)\lvert\mathcal L^{\rm star}\rvert$。
- 设 $\tau_1\ne\tau_2$ 共有邻点 $Y\ne Y'$。令 $L_i=O_{\tau_i}Y$，$L_i'=O_{\tau_i}Y'$。
  - 若 $L_1=L_1'$：$L_2\ne L_2'$，否则 $L_2\ni Y,Y'$，从而 $L_2=L_1$，与标签不同矛盾。于是 $L_1,L_2,L_2'$ 两两交于互异的 $Y,Y',O_{\tau_2}$，是一个跨平面三角形，与引理 1.1 矛盾。对称地 $L_2\ne L_2'$。
  - $O_{\tau_1}\ne O_{\tau_2}$：否则 $L_1,L_2$ 都过 $O$ 与 $Y$，从而相等。
  - 所以 $(L_1,L_2,L_2',L_1')$ 是交于 $O_{\tau_1},Y,O_{\tau_2},Y'$ 的四边形，矛盾。

逐步无误。

### 4.3 按纤维分块与 Reiman 界：正确，且不损失

- 若 $\Pi_\tau$ 与纤维 $F_{x,y,w}$ 相交，则 $\Pi_\tau\supseteq F$，且 $b=y-ax$、$e=w-bx$。所以恰有 $q$ 个标签 $T_F$。每条边 $(\tau,Y)$ 属于唯一的块 $T_F\times F$，其中 $F\ni Y$，因此 $\lvert E\rvert=\sum_F e(T_F\cap\widetilde{\mathcal O},F)$。
- **补充（原文未说）。** 若 $\tau_1\ne\tau_2$ 共有 $Y,Y'$，则两张平面都包含 $Y$ 与 $Y'$ 的纤维。而两张不同的平面至多共一条纤维，所以 $Y,Y'$ 在同一纤维中。因此 $\mathcal G_{\rm star}$ 无 $C_4$ 恰好等价于每个纤维块无 $C_4$，分块是无损的。
- 对左 $m$ 右 $n$ 的无 $C_4$ 二部图，Reiman 界为 $e\le\frac n2\bigl(1+\sqrt{1+4m(m-1)/n}\bigr)$。证明：$\sum_{v}\binom{d_v}2\le\binom m2$，再用凸性。取 $m=n=q$ 得 $\frac q2(1+\sqrt{4q-3})$。所以
 $$\lvert\mathcal L^{\rm star}\rvert\le\frac{q^4(1+\sqrt{4q-3})}{2(q-1)}=:\sigma(q).$$

### 4.4 数值：在生成的族上逐字执行约化（`round11c_global.py`）

**生成器**，都是贪心插入得到的极大无四边形族，插入次序决定族的形状：
- 随机次序；
- 星优先：每张平面随机取一个中心，先插过中心的线；
- $\mathcal F_\alpha$ 优先；
- $\mathcal F_\alpha$ 后接星；
- 每平面两个斜率类优先，用来试探网格；
- 情形 II 陷阱：每平面取共点于 $Q$ 的 $\ge3$ 条线，再加 1 条外线；
- 局部搜索：最大化"超出量" $\lvert\mathcal L\rvert-\max_\alpha\lvert\mathcal L\cap\mathcal F_\alpha\rvert$，也就是不能放进单个 $\mathcal F_\alpha$ 的线数。

每个族先用一个与贪心无关的完整检测器复核无四边形，再按两种 $\alpha$ 并列规则（最小斜率、随机）执行约化。逐项断言：
- 网格、情形 I；$S'$ 两两不平行；
- 修补后每平面丢弃 $\le1$；
- $\mathcal L_{\rm par}=\mathcal L\cap\mathcal F_\alpha$；
- $\lvert E\rvert=(q-1)\lvert\mathcal L^{\rm star}\rvert$；$\mathcal G_{\rm star}$ 无 $C_4$；
- 每条纤维至多 $q$ 个标签；每块边数不超过 Reiman 界；
- $\lvert\mathcal L^{\rm star}\rvert\le\sigma(q)$，$\lvert\mathcal D\rvert\le q^3$，以及原文的中间不等式。

| $q$ | 族数（×2 规则） | 最大 $\lvert\mathcal L\rvert$ | 最大超出量 | 最大 $\lvert\mathcal L^{\rm star}\rvert$ / $\sigma(q)$ | 最大丢弃 / 每平面 | 纤维块最大边数 / Reiman |
|---|---|---|---|---|---|---|
| 3 | 76 | 81 | 54 | 54 / 81.0 | 7 / 1 | 6 / 6.00 |
| 4 | 50 | 170 | 102 | 97 / 196.5 | 11 / 1 | 8 / 9.21 |
| 5 | 38 | 304 | 173 | 169 / 400.2 | 17 / 1 | 9 / 12.81 |
| 7 | 8 | 739 | 356 | 351 / 1200.5 | 23 / 1 | 12 / 21.0 |

$q=7$ 的族里还出现了原文缺口的全局实例：有 4 张平面，按原文取中心（$S'$ 中前两条线的交点）会有 $>3$ 条线不过中心，而修补后的中心在这些平面上至多丢 1 条。

**全部断言通过，0 例外。** $q=3$ 时纤维块达到 Reiman 界 6，局部搜索找到 $\lvert\mathcal L\rvert=81=q^4$ 的族，其中 27 条在 $\mathcal F_\alpha$ 中、54 条是星线。这说明在小 $q$ 上星部分可以是族的主体，但它被 $\sigma(q)$ 控制。

**对照**（`round11c_controls.py`）：
- 三种四边形检测器（成对公共邻线搜索、循环计数、增量检测）在 800 个随机族上结论一致。
- 对 400 个**非**无四边形的随机族，约化断言在 291 个上报错。这说明检查不是空的。

### 4.5 能否破界？

在小 $q$ 上，约化右端大于平凡上界（$q=5$ 时 $q^{7/2}+6q^3\approx1030>q^4$），所以直接比较 $M_4(\mathcal K_q)$ 与右端没有信息量。有信息量的是逐族的精确不等式
$$\lvert\mathcal L\rvert=\lvert\mathcal L\cap\mathcal F_\alpha\rvert+\lvert\mathcal L^{\rm star}\rvert+\lvert\mathcal D\rvert,\qquad\lvert\mathcal L^{\rm star}\rvert\le\sigma(q),\qquad\lvert\mathcal D\rvert\le q^3 .$$
包括专门最大化超出量的局部搜索在内，所有族都满足它。我没有找到能打破任何一步的构造，§3.3 的穷举也排除了平面内的反例。

## 5. 常数

原文的中间式是 $\lvert\mathcal L\rvert\le\lvert\mathcal L_{\rm par}\rvert+\sigma(q)+4q^3$，再放大为 $q^{7/2}+6q^3$。需要验证 $\sigma(q)\le q^{7/2}+2q^3$。

- 先有 $\sigma(q)/q^3=\frac q{q-1}\cdot\frac{1+\sqrt{4q-3}}2\le\bigl(1+\frac1{q-1}\bigr)\bigl(\frac12+\sqrt q\bigr)=\sqrt q+\frac12+\frac{1/2+\sqrt q}{q-1}$。
- 最后一项随 $q$ 递减，$q=3$ 时为 $1.116\le\frac32$。$q=2$ 直接算：$\sigma(2)/8=3.236\le\sqrt2+2$。所以 $\sigma(q)\le q^{7/2}+2q^3$ 对一切 $q\ge2$ 成立。
- 渐近地 $\sigma(q)=q^{7/2}+\frac12q^3+O(q^{5/2})$。

**数值**：对 $q\in[2,2\times10^6]$ 的全部整数核对，$(\sigma-q^{7/2})/q^3$ 的最大值是 1.822（$q=2$）。原文的放大有余量，修补后的 $\sigma+q^3\le q^{7/2}+3q^3$ 也成立。

## 6. 干净的重述与完整证明

**定理（接触超平面约化）。** 设 $q$ 为任意素数幂，$\mathcal L\subseteq\mathcal K_q$ 无四边形。则存在 $\alpha:K^3\to K$，使
$$\lvert\mathcal L\rvert\le\lvert\mathcal L\cap\mathcal F_\alpha\rvert+\frac{q^4(1+\sqrt{4q-3})}{2(q-1)}+q^3 .$$
因此
$$\max_\alpha M_4(\mathcal F_\alpha)\ \le\ M_4(\mathcal K_q)\ \le\ \max_\alpha M_4(\mathcal F_\alpha)+q^{7/2}+3q^3,$$
特别地 $M_4(\mathcal K_q)=o(q^4)\iff\max_\alpha M_4(\mathcal F_\alpha)=o(q^4)$。原文的 $+q^{7/2}+6q^3$ 是它的弱化，也成立。

*证明。*
1. **几何事实（§1）。** 每条 $\mathcal K_q$ 线恰在一张 $\Pi_\tau$ 中，并且 $\Pi_\tau$ 中的族线恰为平面上的全部非竖直线。两张不同的 $\Pi$ 至多共一条竖直纤维。每条纤维恰在 $q$ 张 $\Pi$ 中，且被这些平面整个包含。
2. **引理 1.1（§2.2）。** $\mathcal K_q$ 中两两交于互异点的三条线必有相同的标签。
3. **平面分解。** 对每个 $\tau$，令 $S_\tau=\mathcal L\cap\mathcal K_\tau$，取 $\alpha(\tau)$ 为最大斜率类的斜率（空平面任取）。
   - 若 $u_1\ge3$，由 §3.1，类外至多 1 条线，放入 $\mathcal D$。
   - 若 $u_1\le2$，由网格引理，$S_\tau'=S_\tau\setminus(\alpha\text{ 类})$ 两两不平行；由引理 A，取点 $O_\tau$，使 $S'_\tau$ 中至多 1 条线不过 $O_\tau$，放入 $\mathcal D$，其余记为 $\mathcal L^{\rm star}_\tau$。
   - 于是 $\lvert\mathcal D\rvert\le q^3$，且 $\mathcal L\setminus(\mathcal D\cup\mathcal L^{\rm star})=\mathcal L\cap\mathcal F_\alpha$。
4. **星界。** 按 §4.2，由步骤 2 与 $\mathcal L$ 无四边形，$\mathcal G_{\rm star}$ 无 $C_4$。按 §4.3，边按纤维分块，每块左侧至多 $q$ 个标签、右侧 $q$ 个点，用 Reiman 界求和，得 $(q-1)\lvert\mathcal L^{\rm star}\rvert\le q^3\cdot\frac q2(1+\sqrt{4q-3})$。
5. **常数（§5）。** $\sigma(q)\le q^{7/2}+2q^3$。由 $\mathcal L\cap\mathcal F_\alpha\subseteq\mathcal F_\alpha$ 无四边形，得 $\lvert\mathcal L\cap\mathcal F_\alpha\rvert\le M_4(\mathcal F_\alpha)$。下界方向由 $\mathcal F_\alpha\subseteq\mathcal K_q$ 得到。$\square$

## 7. 未核对与适用范围

1. **星项是否紧。** $\sigma(q)\sim q^{7/2}$ 只是 Reiman 上界。真实的星部分最大值，即满足"每平面一个星且整体无四边形"的最大规模，没有确定。$q\le7$ 时数值最大值约为 $\sigma(q)$ 的 29%–67%，比例随 $q$ 下降。这不影响 $o(q^4)$ 问题。
2. **只针对单色 $M_4$。** 约化不能直接用于 2+2 染色的 $\iota^{2+2}$：平面内的单色网格是允许的，round8 复核稿 §5.2 已指出这一点。本稿没有处理。
3. **$\max_\alpha M_4(\mathcal F_\alpha)=o(q^4)$** 是约化之后剩下的真正问题，本稿没有涉及。round8 原稿的定理 2–4 也不在审稿范围内。
4. **数值的范围。** 全局逐字执行做了 $q=3,4,5,7$（$q=7$ 只有 8 个族）。贪心或局部搜索得到的族不是穷举，不能代表最坏情形。约化的正确性由 §6 的证明保证，数值只用来查错。平面引理在 $q\le9$ 上做了穷举。
5. **Reiman 界**是标准结果，我给出了推导（§4.3），没有查阅原始文献。
