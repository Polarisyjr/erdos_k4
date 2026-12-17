# Conlon 第十轮 C · 独立审稿报告（round8 引理 2.1、round9a、round9b、round6 v5、Behrend 定理 2.1）

2026-12-17。身份：独立、对抗性审稿人。方法：逐行重推每一步；凡能在小域上穷举的，都用**从头写的**脚本核对（没有 import 作者的任何脚本，也没有用作者的输出）。脚本：`experiments/round10c_common.py`（有限域表、抽象线族、按定义枚举四边形、贪心 2+2 自由染色）、`round10c_wenger.py`、`round10c_slope.py`、`round10c_v5.py`、`round10c_v5deg.py`。输出：[2026-12-17-round10c.txt](../notes/checks/2026-12-17-round10c.txt)。没有修改任何证明文件，没有 git commit。

**四边形的判定在我的脚本里只用定义**：四条互异的线 $l_1,\dots,l_4$，$l_i\cap l_{i+1}=\{P_i\}$，四个 $P_i$ 互异（`Family.all_quadrilaterals` / `is_quadrilateral`），不依赖任何待审引理。"2+2 自由"的染色由贪心生成，并对完整四边形表复核为 0 个恰两红两蓝的四边形。

## 0. 判决表

| # | 对象 | 判决 | 要点 |
|---|---|---|---|
| 1 | round8 §2 引理 2.1（每端点对至多一条混色两步路） | **正确** | 退化情形全部排除；文字有两处省略（§1.2），不影响结论。无三角形假设是必要的（反例对照见 §1.3） |
| 2 | round9a 定理 3.2（$|S_\varepsilon|\le12q/\varepsilon^3$）及推论 3.3、3.4、命题 1.1 | **正确** | 引理 2.2 的谱（含 $\xi_3\ne0$）、引理 3.1 的单射、(a)(b)(c) 三类划分、常数链全部复核无误；一处记号笔误（§2.5） |
| 3 | round9b 定理 C(b)、命题 C1、命题 A3、定理 D、推论 A1（另核定理 A） | **正确** | 标号模型确实覆盖一切 $\alpha$；$v\mapsto\bar L(v)$ 单射（只对"LL 不是高估"有用，上界方向不需要）；C1 对"三时刻四边形不存在"的引用可换成自含论证（§3.2） |
| 4 | round6 v5：$I_{RB}<q^{11/2}$ | **正确** | Schmidt 2G 的前提成立，根数 $m=2$、$n=1$，界 $2\sqrt q$ 与 $2\sqrt q+1$ 正确；Hoffman 应用正确；$q=3$ 平凡成立。引用页码本人无法查证 |
| 5 | Behrend 探针定理 2.1 | **正确** | 三步 (a)(b)(c) 逐步核对；$q=3$ 上 9 组无四边形族全部满足 |

**没有发现错误或需要修补的实质性缺口。** 下面列出的都是文字层面的省略或可改进之处，均附修补。

## 1. round8 §2 引理 2.1

### 1.1 逐步重推

设 $(\mathcal R,\mathcal B)$ 不交，族无三角形，每线 $k$ 点。

1. **计数对象。** 元组 $(Y,\ell\in\mathcal R,m\in\mathcal B,X\in\ell\setminus Y,Z\in m\setminus Y)$ 共 $(k-1)^2I_{RB}$ 个。元组由有序三元组 $(X,Y,Z)$ 决定（$\ell=XY$，$m=YZ$）。
2. **$X\ne Z$。** 否则 $\ell,m$ 共有 $X,Y$ 两点，$\ell=m$，与 $\mathcal R\cap\mathcal B=\varnothing$ 矛盾。
3. **同一无序对、同一中点 $Y$ 的两个元组相同。** 若一个是 $(X,Y,Z)$、另一个是 $(Z,Y,X)$，则 $XY$ 既红又蓝，矛盾。所以不同元组若端点对相同，则 $Y\ne Y'$。
4. **四线互异。** 设两条路 $X\!-\!Y\!-\!Z$、$X\!-\!Y'\!-\!Z$。
   - $XY=XY'$：先有 $Z\notin XY$（否则 $Z\in XY\cap YZ=\{Y\}$）。于是 $XY$（含 $Y,Y'$）、$YZ$、$Y'Z$ 三线两两交于 $Y,Z,Y'$。$YZ\ne Y'Z$（否则 $YZ\ni Y,Y'$，即 $YZ=XY$），三点互异，构成三角形，矛盾。
   - $XY=ZY'$：该线含 $X,Y,Z$，于是 $XY=YZ$，矛盾。
   - $YZ=ZY'$、$YZ=Y'X$ 与上两条对称。$XY\ne YZ$、$ZY'\ne Y'X$ 由两步路定义。
5. **四点互异**：$X\ne Z$（第 2 步），$Y\ne Y'$（第 3 步），其余由"中点不是端点"。相邻两线恰交于所列的点。
6. **颜色**：每条路一红一蓝，合计两红两蓝。同型（都在 $X$ 端红）给 RBBR，即成对型；异型给 RBRB，即交替型。所以 2+2 自由（两型都禁）给出"至多一条"。

所以 $(k-1)^2I_{RB}\le N_2$。$N_2=\frac12q^3(q+1)(q-1)^2$ 的计数我按 $x_X\ne x_Z$ 不共线（$W=q-2$）、$x_X=x_Z$ 且 $y$ 不同（$W\in\{0,q\}$，比例 $(q-1)/q$）重算，一致。

### 1.2 文字缺口（均不影响结论）

- **G1-1（round8 第 56 行）。** "$XY=Y'X$ 会使 $Y,Y',Z$ 构成三角形"省略了 $Z\notin XY$ 与 $YZ\ne Y'Z$ 两句。round9a 引理 2.3 补上了前一句。修补见 1.1 第 4 步。
- **G1-2。** "共 $(k-1)^2I_{RB}$ 条"到"每对至多一条 ⇒ 不等式"之间需要"不同元组给出不同的路"，即 1.1 第 3 步，用到 $\mathcal R\cap\mathcal B=\varnothing$。原文没有写出。

### 1.3 独立核对

- Wenger $q=3,5$、随机 $\alpha$ 的 $\mathcal F_\alpha$（$q=3$）：按定义枚举全部四边形（$q=5$ Wenger 12500 个），生成 34 个贪心 2+2 自由染色，每个端点对的混色两步路数最大值都是 1；恒等式"混色两步路总数 $=(k-1)^2I_{RB}$"逐个成立。
- 逆否方向：随机（非自由）染色中，共 2459 对"同端点的两条混色路"，全部按定义构成真正的两红两蓝四边形，0 例外。
- $\mathcal F_\alpha$（$q=5$，$a^2$/随机/两值）另做了 6 个染色，最大值也是 1（见 §3.3）。
- **反例对照**：$AG(2,3)$（有 72 个三角形）的 2+2 自由染色中，某端点对有 2 条混色路。所以无三角形假设不能去掉。round8、round9a、round9b 用到该引理的宿主（Wenger 单份、$\mathcal F_\alpha$）都无三角形；$\mathcal F_\alpha$ 我在 $q=5$（三种 $\alpha$）、$q=7$（随机 $\alpha$）穷举，三角形数为 0。理由：$\mathcal K_q$ 的三角形都在某个 $\Pi_{a,b,e}$ 中，而 $\mathcal F_\alpha$ 中 $(a,b,e)$ 相同的线 $c$ 也相同，互相平行。
- $N_2$：$q=3,5,7$ 穷举为 216、6000、49392，与公式一致。

## 2. round9a 定理 3.2

### 2.1 引理 2.1、2.2（Cayley 结构与谱）

- $|Q|=q(q-1)$，$Q=-Q$。相交 ⇔ 差属于 $Q$：$q=3,5,7$ 全部线对 0 处不一致。
- **$\xi_3\ne0$ 的情形，重推**：对固定 $\alpha\ne0$，$\sum_\beta\psi(\xi_2\beta+\xi_3\beta^2/\alpha)=\eta(\xi_3/\alpha)\,\psi\!\big(-\xi_2^2\alpha/(4\xi_3)\big)\,G$。由 $\eta(\xi_3/\alpha)=\eta(\xi_3)\eta(\alpha)$，得 $\widehat{1_Q}(\xi)=\eta(\xi_3)G\sum_{\alpha\ne0}\eta(\alpha)\psi(\lambda\alpha)$。$\lambda\ne0$ 时这个和为 $\eta(\lambda)G$，$\lambda=0$ 时为 $\sum\eta=0$。所以值为 $\eta(\xi_3\lambda)G^2=\eta(-\xi_3\lambda)q$，模为 $q$。正确。用到 $q$ 奇（$4\xi_3$ 可逆、Gauss 和）。
- **数值**：$q=3,5,7,9,11,13$（$q=9$ 用自建的 $\mathbb F_3[i]$ 表与迹），对每个 $\xi\in K^3$ 直接算 $\widehat{1_Q}(\xi)$，与引理 2.2 的逐情形公式（含符号 $\eta(\xi_3\lambda)G^2$）比较，最大误差 $<4\times10^{-14}$，非平凡最大模恰为 $q$。
- (2.1)：主项 $q^{-3}\cdot q(q-1)\sum f\sum g$，误差 $\le q^{-3}\cdot q\sum_\xi|\hat f||\hat g|\le q\|f\|\|g\|$（Cauchy–Schwarz 与 Parseval $\sum|\hat f|^2=q^3\|f\|^2$）。正确。

### 2.2 引理 3.1 的单射

三元组 $(X,Y,Z)$：$Y\in S$，$X\in S\setminus Y$ 与 $Y$ 同在红线 $\ell$ 上，$Z\ne Y$ 在过 $Y$ 的蓝线上。三元组决定路 $X\!-\!Y\!-\!Z$，且红端是 $X$。若两个三元组给出同一无序对 $\{X,Z\}$：中点相同时，由 §1.1 第 3 步，它们相同（否则 $XY$ 既红又蓝）；中点不同时是两条混色路，违反引理 2.3。注意 $(X,Y,Z)$ 与 $(Z,Y',X)$ 这种"红端互换"的情形也被引理 2.3 排除，因为引理 2.3 对两型混色路一起计数。所以每个无序对至多被一个三元组命中。含 $S$ 中一点的无序对 $\le|S|q^3$，$d_B(Y)\ge\varepsilon q$，得 $\sum n_R\le|S|q^2/(\varepsilon(q-1))$。恒等式 $\|f_R\|^2=\sum_Sd_R+\sum_Sn_R$ 成立（两点至多共一线）。$\Lambda$ 的界用 $d_R+d_B\le q$。**正确。**

### 2.3 $T$ 的上界：三类划分

$T$ 计数 $(X,\ell,Z,m)$，$\ell\cap m=\{Y\}$。按 $Y$ 分：$Y\notin\{X,Z\}$ / $Y=X$ / $Y=Z$。**穷尽**；$X=Y=Z$ 在 (b)(c) 中各计一次，是重复计数，只放大上界，无害。
- (a)：$X\ne Z$（否则 $\ell,m$ 交于两点）。$X,Z\in S$，至多一条混色路，所以 $\le\binom{|S|}2$。
- (b)：$\sum_{X\in S}d_R(X)\sum_{m\ni X,\,m\in\mathcal B}|m\cap S|\le q\sum_{m\in\mathcal B}|m\cap S|^2=q\|f_B\|^2$。(c) 同理。

数值（$q=5,7$，12 个带线上星/纤维星种子的 2+2 自由染色，$\theta=1,2,3$，共 25 组）：直接计数的 $T$ 等于谱形式 $\sum f_Rf_B1_Q$；(a) 类每对至多 1、总数 $\le\binom{|S|}2$；(b)(c) 的界；引理 3.1 的恒等式、三元组计数、$\Lambda$ 界；"谱下界 $\le T\le$ 上界"。全部成立。和作者说的一样，这些 $q$ 上定理本身是空的（下界为负），数值只核对每个不等式。

### 2.4 常数与合并

$(\varepsilon^2(q-1)-\frac12)|S|^2\le\frac32q\Lambda\le\frac32q^2|S|\big(1+\frac{2q}{\varepsilon(q-1)}\big)$，得第一式。$q-1\ge\varepsilon^{-2}$ 时分母 $2\varepsilon^2(q-1)-1\ge\varepsilon^2(q-1)$，$\frac q{q-1}\le1+\varepsilon^2\le\frac54$，$1+\frac5{2\varepsilon}\le\frac3\varepsilon$（用 $\varepsilon\le\frac12$），得 $\frac{45}4q/\varepsilon^3\le12q/\varepsilon^3$。推论 3.3：层饼公式需 $\mu\le\frac12$（$d_R+d_B\le q$），$d_Rd_B\le q^2\mu$，$12q/\varepsilon^2+\int_\varepsilon^{1/2}12q\theta^{-3}d\theta\le18q/\varepsilon^2$；$\theta\ge\varepsilon$ 时 $q\ge1+\theta^{-2}$ 自动成立。推论 3.4：$36^{1/3}+18\cdot36^{-2/3}=3.302+1.651=4.953<5$；$\varepsilon\le\frac12\iff K_0q\ge288$；$\varepsilon^{-2}\le q/36^{2/3}\le q-1$ 用 $K_0\le q^{1/2}$。**全部正确。**

### 2.5 §1 的归约（命题 1.1）与一处笔误

$\min(d^c_R,d^c_B)<\varepsilon q$ 时 $d^c_Rd^c_B\le\varepsilon q(d^c_R+d^c_B)$，对 $c$ 求和 $\le\varepsilon q\,d(X)\le\varepsilon K_0q^2$（这里用截断），乘 $q^4$ 个点。富项按份归类，每份不超过 $M_\varepsilon$（限制到一份的染色仍 2+2 自由，因为份内四边形就是 $K^4$ 的四边形；单份 Wenger 无三角形，所以份内可以用引理 2.3），共 $q^2$ 份。正确，对随 $q$ 变化的 $\varepsilon$ 也成立。
- **G2-1（round9a 第 30 行、round8 第 134 行，记号）。** 分解式右端写成 $\sum_X$，应为 $\sum_{X:\,d(X)\le K_0q}$。证明中的确只对低度点用了截断，所以只是笔误。

## 3. round9b

### 3.1 定理 C(b)：退化排除

设 $v=(\ell_1,P_1,L_1)$、$v'=(\ell_2,P_2,L_2)$，$\ell_1\ne\ell_2$，远端集交于 $X_3$。
- $P_1\ne P_2$：否则 $\ell_1,\ell_2$ 共有 $X_0,P_1$。
- $L_1\ne L_2$：否则 $\ell_1,\ell_2,L$ 两两交于互异的 $X_0,P_1,P_2$，构成三角形。
- $X_3\ne X_0$：若 $X_3=X_0$，则 $L_1$ 含 $X_0,P_1$，$L_1=\ell_1$。原文说"同理"，其实这一步不用三角形，是直接矛盾（**G3-1，文字**）。$X_3\ne P_i$ 由远端集定义。
- $L_1\ne\ell_2$：否则 $L_1\ni P_1,X_0$，$L_1=\ell_1$。$L_2\ne\ell_1$ 同理。
- 颜色：$(\ell_1,L_1,L_2,\ell_2)$ 为 $c_1\bar c_1\bar c_2c_2$，同色时成对，异色时交替。

**正确。** 数值：$q=5$ 三种 $\alpha$、6 个 2+2 自由染色，对全部 625 个基点直接在 $K^4$ 中构造 $G_{X_0}$：$\sum|U_{X_0}|=2(q-1)I_{RB}$ 精确成立，$U_{X_0}$ 内部 0 条边。

### 3.2 命题 C1

重推：顶点 $v$ 的线 $\bar L(v)$ 在时刻 0 恰有一点 $\bar X=(0,(s-m)x_4,-(s-m)x_4^2)$，$y\ne0$，故 $W(O,\bar X)=q$，团划分成立。两团点 $\bar X,\bar X'$（同在时刻 0）之间 $W\in\{0,q\}$，中间点同在一个时刻 $x^{**}\ne0$。$W=q$ 时，过 $\bar X$ 的每条线恰在一条两步路中，给出 $C_{\bar X}\to C_{\bar X'}$ 的双射。$x^{**}=u$ 时 $\bar L(v)$ 在时刻 $u$ 的点就是 $P$，所有候选边都退化。匹配边 $\ell\ne\ell'$ 由 Wenger 无三角形保证。

- **G3-2（引用可换成自含论证）。** "同星时刻的团之间无边"引用了 red-team round8b 定理 2（Wenger 无三时刻四边形）。自含论证：若 $u=u'$，则 $P,P'$ 同时刻，由 round8 §1.1，它们的全部公共邻点在同一时刻。$O$（时刻 0）与 $X_3$ 都是公共邻点，所以 $x_3=0$，与四时刻边矛盾。

数值（$q=5,7,11$，从 Wenger 几何直接构造 $\bar G$）：$v\mapsto\bar L(v)$ 单射，与星线不交，公式 $\bar L(v)=W(m,(s-m)x_4,-(s-m)x_4^2)$ 成立；$(q-1)^2$ 个团，大小都是 $q$，团内完全、$x_4$ 恒定、$s$ 互异；总边数 $\frac12q(q-1)^2(q^2-4q+5)$，两时刻边与四时刻边数都与公式一致；有边的团对数 $\frac12(q-1)^2(q-2)(q-3)$，每对恰为完美匹配；同星时刻团对之间 0 条边；占比 $(q-3)/(q-1)$。**正确。**

### 3.3 命题 A3、定理 A、推论 A1

- **A3**：同行两线差为 $v(t)$ 的倍数，同列为 $v(u)$ 的倍数，块平面方向 $\mathrm{span}(v(t),v(u))$，可分 ⇔ $\Delta_{\lambda v(t)}\Delta_{\mu v(u)}\alpha\equiv0$。四个时刻、任意三个 $v(t_i)$ 为基、$v(t_4)=\sum c_iv(t_i)$ 且 $c_i$ 全非零（否则三个向量线性相关）。三对混合差分为零给出 $\alpha=\sum F_i(\lambda_i)$。用 $(t_4,t_1)$ 时 $G(\lambda_1)=F_1(\lambda_1+\lambda')-F_1(\lambda_1)$ 在平移 $\kappa c_1$ 下不变，$c_1\ne0$，所以 $G$ 为常数，$F_1-F_1(0)$ 可加，即 $\mathbb F_p$ 线性。**从四次到可加的这一步正确。** 数值：$q=5,7$ 时可分方程组（只用 $\lambda=\mu=1$ 已足够，因为解空间 $\supseteq$ 全条件解空间，而后者含 4 维的 $\mathbb F_p$ 仿射函数）在 $\mathbb F_p$ 上的解空间维数为 4。（作者 $q=9$ 的"7"是 $K$ 维数 $3r+1$，与 $\mathbb F_p$ 仿射映射 $K^3\to K$ 的 $K$ 维数一致；我没有重算 $q=9$。）
- **定理 A**：对 $q=5$ 的三种 $\alpha$，我对每对 $t\ne u$ 用几何直接数"时刻 $u$ 上有时刻 $t$ 公共邻点的无序点对"，结果都等于按块公式算的 $qS(t,u)$；6 个染色上 $I_{RB}(t)\le qS(t,u)$ 0 处违例。
- **推论 A1**：重推 $u=u_0$（$t\ne u_0$）时 $F$ 项只依赖列，$\lambda$ 项可分，$\beta$ 项列差在 $A-A$ 中；$t=u_0$ 时 $F$ 项只依赖行，在列差中抵消。数值：$q=5,7$ 各 3 个随机构造（随机 $F$、随机 $\mathbb F_p$ 仿射 $\lambda$、两值 $\beta$），所用块的 $\max|D|=3=|A-A|$。**正确。**

### 3.4 定理 D：单射与标号模型

- 上界方向只需要"每个 $G_{X_0}$ 同构于某个 $G[b_0,B]$"。Heisenberg 平移 $T(x,y,w)=(x-x_0,\ y-y_0,\ w-y_0x+x_0y-w_0)$ 保斜率、保时刻差、把 Wenger 线映为 Wenger 线；提升到 $\mathcal F_\alpha$ 时 $z$ 沿线仍按 $\alpha(\ell)\,dx$ 变化，所以 $\mathcal F_\alpha\mapsto\mathcal F_{\alpha\circ T^{-1}}$。$G_{X_0}$ 中的边 ⇔ Wenger 层边 + 时刻 $x_3$ 处高度相等 $h_{v_1}(x_3)=h_{v_2}(x_3)$，这正是 $H=0$，且与 $z_0$ 无关。**所以标号模型覆盖一切 $\alpha$。**
- 单射 $v\mapsto\bar L(v)$（$\bar L(v)$ 不过原点、与接触平面 $\pi_0$ 只交于 $P$，由 $P$ 读出 $(s,x_4)$，由斜率读出 $m$），以及 $\bar L(v)$ 与星线 $\ell(s)$ 不同，只用于反方向：任何标号 $(b_0,B)$ 都由某个 $\alpha$ 实现，所以 $\mathrm{LL}(q)=\max_\alpha\max_{X_0}\alpha(G_{X_0})$，不是高估。这一点也成立。
- **数值**：$q=5$（$a^2$、两值、两个随机 $\alpha$，各 40 个随机基点）与 $q=7$（三种 $\alpha$，各 15 个基点），在 $K^4$ 中直接构造的 $G_{X_0}$ 与"$\bar G$ 的 $H=0$ 子图，标号取 $\alpha\circ T^{-1}$"逐边相同，0 处不一致；同时核对 C(d) 的 $e(G_{X_0})=\sum\binom W2$。另核对 v5 时 $G_{X_0}$ 是 $(q-3)$ 正则（$q=5,7$）。
- **G3-3（注释，非错误）。** 定理 D 对各基点分别取最大值，丢掉了基点间的耦合，所以"$\mathrm{LL}=o(q^3)$"是充分条件而非必要条件。$\mathrm{LL}(5)=80=|V|$ 时界为 $10q^4>q^6/4$，是空的。作者在 §7.4 已说明。另外 $\alpha$ 同时表示斜率场与独立数，建议改记号。

## 4. round6 v5：$I_{RB}<q^{11/2}$

### 4.1 引理 3.1 的 Weil 步

- 代换 $v=(1-\delta)/2$：$\frac{1+\delta}{1-\delta}=\frac{1-v}v$，$\psi(a\delta)=\psi(a)\psi(-2av)$；被排除的 $\delta=0$ 对应 $v=\frac12$，该项值为 1，所以 (3.2) 末尾是 $-1$。正确。
- Schmidt 2G 的前提：$\psi$ 非平凡；$\chi$ 阶 $d\ge2$；$f(v)=-2av$，$n=1$，$p\nmid n$，所以 $f\ne h^p-h+c$；$g(v)=(1-v)v^{d-1}$ 在 $\bar K$ 中的**互异根恰为 $0,1$，$m=2$**，且 $g$ 不是常数乘 $d$ 次幂（根 1 的重数为 $1<d$）。$\chi(g(v))=\chi(1-v)\bar\chi(v)$ 对 $v\ne0$ 成立，$v=0,1$ 时两边按约定都为 0。界 $(m+n-1)\sqrt q=2\sqrt q$，于是 $|\lambda|\le2\sqrt q+1$。**前提全部成立，根数与界都对。** 这个界就是标准的 Weil 混合和界（L 函数次数 $m+n-1=2$）。我没有原书，无法核对"p.45、Theorem 2G"的页码与编号。
- 边界值：$\lambda_{a,\chi_0}=-1-\psi(a)-\psi(-a)\in[-3,1]$；$\lambda_{0,\chi}=-1-\chi(-1)$，因为 Möbius 映射把 $K\setminus\{0,\pm1\}$ 映到 $K^\times\setminus\{\pm1\}$（$z=-1$ 无原像）。都正确，且 $\le3<2\sqrt q+1$。
- **数值**（22 个 $q$：5 到 73 的全部奇素数，以及 $q=9,25,27$，用自建域表与迹）：全部非平凡特征 $(a,\chi)$ 的 $\lambda$ 为实数；$\max|\lambda|\le2\sqrt q+1$；$\max|S_{a,\chi}|\le2\sqrt q$；(3.2) 误差 $<10^{-12}$；边界公式误差 $<10^{-12}$。界几乎是紧的（$q=31$：$|S|_{\max}=11.112$，$2\sqrt q=11.136$；$q=61$：$15.577$ 对 $15.620$）。

### 4.2 比值（Hoffman）界

$0=\sum1_A1_A1_\Gamma=N^{-1}\sum_\gamma\lambda_\gamma|\widehat{1_A}(\gamma)|^2$；分离平凡特征，用 $\lambda_\gamma\ge-\Lambda$ 与 Parseval，得 $(d+\Lambda)|A|\le\Lambda N$。这里只需要下界 $\lambda_{\min}\ge-\Lambda$，用 $|\lambda|$ 也对。$|\Gamma_q|=q-3$（$\delta\mapsto$ 生成元单射），$\Gamma_q=\Gamma_q^{-1}$，无自环。$<2q^{3/2}$ 的代数差 $3q-2\sqrt q+1>0$ 正确。数值：$q=5,7,11,13$ 邻接矩阵的特征值下端为 $-2,-3.44,-6.49,-7.12$，都 $\ge-(2\sqrt q+1)$；精确谱 Hoffman 为 $10,19.43,49.25,64.87$；分支定界重算 $\alpha(\mathcal G_5)=10$、$\alpha(\mathcal G_7)=16$。

### 4.3 主定理组装与 $q=3$

$2(q-1)I_{RB}=\sum_{X_0}\sum_k|A^{(k)}|\le q^4(q-1)\alpha(\mathcal G_q)$，于是 $I_{RB}\le\frac12q^4\alpha(\mathcal G_q)<q^{11/2}$。$q=3$：点度 3，$d_Rd_B\le2$，$I_{RB}\le162<3^{5.5}\approx420.9$，正确。（附注：$q<16$ 时平凡界 $q^6/4$ 已小于 $q^{11/2}$，小 $q$ 的情形本来就是平凡的。）推论 2 的 Cauchy–Schwarz 与解二次不等式正确。

独立数值：$q=5,7,11$ 的全部闭合四元组 $(s_1,s_2,x_4,m)$（160、1008、8800 组）在 $K^4$ 中按定义构成四边形，0 例外；$q=5$ 的 3 个一般（非斜率、含留白）2+2 自由染色上，$\sum|A^{(k)}(X_0)|=2(q-1)I_{RB}$ 精确成立，切片内部 0 条 $\mathcal G_q$ 边。我的切片直接按"过 $X_0$ 斜率 $s$ 的线在相对时刻 $x$ 处的点，过该点斜率 $m$ 的线是否异色"构造，没有用 $\Phi_{X_0}$ 的公式。

**判决：正确。**

## 5. Behrend 探针定理 2.1

(a) $Q-P\in R_u\setminus0$ 与 $h\in R_t\setminus0$ 给出 $P,P+h,Q+h,Q$，时间模式 $(t,u,t,u)$。由 $R_t\cap R_u=0$，四线互异；由引理 1.2 的反向构成四边形。所以 $E_u$ 在 $B_h$ 上单射，$|B_h|\le q^3$。(b) 同纤维有序对 $=|S|+\sum_{h\ne0}|B_h|$，配合 Cauchy–Schwarz。(c) $(a,y)\mapsto a+s_y$ 的单射，因为 $E_t(a+s_y)=y$。合并后 $|S|-|E_t(S)|\le q^3|S-S+S|/|S|-q^3|E_t(S)|/|S|$，丢掉最后一项。引理 1.1（四边形 ⇔ 闭四步游走且相邻时刻不同）的证明也复核无误。推论 2.3、2.4 的包含关系与计数正确。**正确。**

数值：$q=3$ 全部 729 条非竖直线，按定义枚举 1080378 个四边形；9 个贪心无四边形族（全空间、随机 4 维与 5 维陪集各 3 个），对每个 $t$ 都满足定理 2.1，且对每个 $h\in R_t\setminus0$、$u\ne t$，$E_u$ 在 $B_h$ 上单射。

## 6. 没有检查的部分

- round8：§3 命题 3.3、3.4、推论 3.2，§4.2 命题 4.2（K2），§5，§6 命题 6.1，以及全部搜索数值。
- round9a：§4 的平移解释（只核对了命题 4.1 的证明），§5 与 route1_3d 的比较，§6 搜索。
- round9b：命题 A4、推论 A5（候选证明）、定理 B 的数值、§4.4 局部退火数值（含 $\mathrm{LL}(5)=80$ 的构造）、§5 只禁 RRBB 的数值、§6 搜索表；命题 C2 的"团内 $\kappa$ 值集即块矩阵行差集"只看了思路。A3 的 $q=9$ 维数没有重算。
- round6 v5：Schmidt 2G 的页码与编号（无原书）；$\alpha(\mathcal G_9)=27$、$\alpha(\mathcal G_{11})=39$ 没有重算。
- Behrend：§3–§5（命题 3.2、引理 4.1、4.2、§5 分层论证）。
- 所有引用的前序稿件（round6 B1、round7 §9.1 命题 9.1、red-team round8b 等）本身没有审。
