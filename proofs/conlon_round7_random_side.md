# Conlon 第七轮 · 随机侧：$K^6$ 上的 Fourier 分解、Moore 临界，以及 v5 宿主一般染色的幂次界

2026-12-16。目标仍是 $\mathbb F_q^4$ 中无直线四边形的线族为 $O(q^{4-c})$。标记：**已证**（本稿给出完整证明，待独立复核）、**已证·引用**（依赖标准定理或仓库中的已有稿件）、**数值**（小域精确计算，不作渐近依据）、**启发/猜测**。脚本 [round7_random_side.py](../experiments/round7_random_side.py)，搜索核心 [round7_hq_search.cpp](../experiments/round7_hq_search.cpp)，输出 [2026-12-16-round7.txt](../notes/checks/2026-12-16-round7.txt)，全程约 7 分钟。记号沿用 [behrend_probe](conlon_behrend_probe.md) §1 与 [round6](conlon_round6_three_constraints.md) §1：$P=(\sigma,\beta)\in K^6$，$E_t(P)=\beta+t\sigma$，$R_t=\ker E_t$，$K=\mathbb F_q$，$q$ 奇。

## 0. 结论

1. **观察正确（已证，§1）。** $\mathrm{Cay}(K^6,\bigcup_tR_t\setminus0)$ 的特征值为：$\xi=0$ 时 $q^4-q$；$\xi\in\Lambda\setminus0$ 时 $q^3-q$，其中 $\Lambda=\bigcup_t\Lambda_t$，$\Lambda_t=\{(tb,b)\}$，共 $q(q^3-1)$ 个；其余为 $-q$。$\xi=(tb,b)$ 时 $\xi\cdot P=b\cdot E_t(P)$，故 $\hat 1_S$ 在 $\Lambda_t$ 上恰为点度函数 $n_t$ 的 Fourier 变换。
2. **精确分解（已证，§2）。** 有序四边形数
 $$Q_4=\operatorname{tr}A^4-\mathrm{Back}-\mathrm{Coll}-\mathrm{Tri},\qquad \operatorname{tr}A^4=\mathrm{main}+V+C+H,$$
 各项都有闭式。$V\ge0$ 只依赖点度，$C$ 是点度偏差沿线的相关，$H$ 由各时刻对的"片矩阵"$G_{t,u}$ 的四循环迹给出。
3. **主项压不过退化项（已证，§2.3）。** $|S|=\delta q^4$ 时 $\mathrm{main}\approx\delta^4q^8$，$\mathrm{Coll}\approx\delta q^8$，$\mathrm{Back}\ge(2\delta^2-o(1))q^8$。退化项恰好可以精确扣除，剩下的高阶项 $H^\circ$ 满足 $Q_4=\mathrm{main}+V+C+H^\circ$。不过 $H^\circ$ 的一切 Cauchy–Schwarz/谱型上界都至少是退化项的量级，所以"高阶范数小 ⇒ 四边形多"这一形式在此密度下无法用范数控制得到。
4. **方向反了（已证，§2.4）。** $Q_4$ 等于两步路数函数 $W$ 的"超出 Poisson 的方差"加主项。无四边形（且无三角形）恰好意味着 $W$ 是 0/1 值，方差取最小值，非平凡谱的四阶矩**比随机族还小**。伪随机性假设（非零频能量的上界）只会把下界往错误方向推。随机侧需要的是**方差下界**。
5. **染色版（已证，§3）。** $N_{\rm alt}=\operatorname{tr}((A_RA_B)^2)$ 与 $N_{\rm pair}=\sum_{X\ne Z}W_RW_B$ 都没有退化项。但 Cauchy–Schwarz 误差与主项同为 $q^8$，只差常数因子（临界）。A2 以精确正则的点度达到 $N_{\rm alt}=0$。**新例 A3q**（Wenger 宿主，方向按二次剩余染色）满足：无成对型、点度精确正则、两色类在 $K^6$ 上 Fourier 一致（偏差 $\le5q^{-1/2}$），且处于 $|S-S+S|/|S|\asymp q^2$ 的"加性随机"带。所以对成对型这一半，任何 $U^2(K^6)$ 加点度正则的随机侧都是假的。
6. **v5 宿主的一般染色（已证，§5，本轮主结果）。** 设 $q$ 的特征 $>3$。v5 宿主的任何子族、任何红蓝染色，只要没有成对型（RRBB）四边形，就有
 $$I_{RB}\le(2\varphi+o(1))\,q^{11/2},\qquad\varphi=\tfrac{1+\sqrt5}2 .$$
 因而 $\iota^{2+2}$（及 §9.1 的截断版本）限制在 v5 宿主上为 $O(q^{11/2})$，已知下界为 $q^4(q-1)$。证明的要点是：v5 的每个四边形都落在某一"片" $H_{\Pi,\kappa}$ 中，而每一片同构于 Cayley 图 $\mathrm{Cay}(K^2,\{(u,-u^3/3)\})$，四边形在其中恰为平行四边形。连接集是三次曲线，由 Weil 界知它是伪随机的；成对型计数在稠密模型中是正定型 $\sum_\xi|\hat 1_R|^2|\hat 1_B|^2$。这正是**宿主内部**的随机侧计数引理。它只用到成对型一半；单用交替型一半时 A2 给出 $q^6$。
7. **$K$ 带（§4）与定义修复（§9）。** 无限制的 $\iota^{2+2}\ge q^6$（红队反例），需改用 §9.1 的度数截断定义 $\iota^{2+2}_{K_0}$，它保留了到猜想的归约。只加 $|R|+|B|\le2q^4$ 或 $I\le Cq^6$ 都不够：过一点的线束就是反例。定理 2.1 只覆盖 $K=|S-S+S|/|S|=o(q)$。本轮的一般 $K^6$ 结论在任何带上都没有给出上界。§5 的定理覆盖 v5 宿主（$K\asymp q$ 带中的具体宿主），但不覆盖整个接触超平面 $\{\sigma_3=\beta_1\}$。

## 1. 观察的核对（已证）

$1_{R_t}(h)=q^{-3}\sum_{b\in K^3}e(b\cdot E_t h)$，而 $b\cdot E_t(h)=(tb,b)\cdot h$，故 $\hat 1_{R_t}=q^3\,1_{\Lambda_t}$。连接集 $\Gamma=\bigcup_t(R_t\setminus0)$ 是不交并（$R_t\cap R_u=0$），特征值为
$$\lambda(\xi)=\sum_t\big(q^3\,1[\xi\in\Lambda_t]-1\big).$$
$\Lambda_t\cap\Lambda_u=0$（$t\ne u$），所以 $\xi\ne0$ 至多属于一个 $\Lambda_t$，三类取值如 §0 所述【数值 A0：$q=5,7$ 全部 $q^6$ 个特征值逐一吻合】。对 $\xi=(tb,b)$，$\hat 1_S(\xi)=\sum_{P\in S}e(-b\cdot E_tP)=\hat n_t(b)$，其中 $n_t(y)=|\{P\in S:E_tP=y\}|$ 就是点 $(t,y)$ 的度数 $d(t,y)$。$|S|=\delta q^4$ 时，$S$ 内每条线的邻线数为 $\sum_{X\in P}(d(X)-1)\approx\delta q^2$，远小于 $q^3$。所以宿主谱隙在这一密度下不起作用。

## 2. 未染色计数的精确分解

### 2.1 点游走与退化项（已证）

设 $S$ 由非竖直线组成。$A$ 为点邻接矩阵（$X\sim Y$ 当且仅当直线 $XY\in S$），$d(X)$ 为点度，$N(X)=(q-1)d(X)$ 为邻点数。$Q_4$ 为有序四边形数（每个无序四边形计 8 次）。$\Delta$ 为三角形数（三条 $S$ 中的线两两交于三个不同点）。

**命题 2.1.**
$$Q_4=\operatorname{tr}A^4-\mathrm{Back}-\mathrm{Coll}-\mathrm{Tri},$$
$$\mathrm{Back}=2\sum_XN(X)^2-\sum_XN(X),\quad \mathrm{Coll}=q(q-1)(q-2)(q-3)|S|,\quad \mathrm{Tri}=24(q-2)\Delta,$$
且 $6\Delta=\operatorname{tr}A^3-q(q-1)(q-2)|S|$。

*证明。* $\operatorname{tr}A^4$ 计闭游走 $X_1X_2X_3X_4$，相邻点由 $S$ 中的线相连，相邻点自动异时刻。真四边形恰为四点互异、且无三个相邻点共线的游走。退化游走分三类。(a) 折返 $X_1=X_3$ 或 $X_2=X_4$：容斥得 $2\sum N^2-\sum N$。(b) 四点互异且全在一条线上：每条线给出 $q(q-1)(q-2)(q-3)$ 个。(c) 四点互异，恰有一组三个相邻点共线：若 $X_1X_2X_3$ 在线 $M$ 上，则 $X_4\notin M$，$X_3X_4,X_4X_1,M$ 构成三角形。共线组的位置有 4 种，三角形顶点的有序选取有 6 种，中间点 $X_2$ 有 $q-2$ 种选择，合计 $24(q-2)\Delta$。两组不交的相邻三点同时共线会迫使四点共线，已归入 (b)。$\square$

**方差形式（已证）。** 令 $W(X,Z)=|\{Y:XY,YZ\in S,\ XY\ne YZ\}|$（$X\ne Z$），即 $W=A^2-(q-2)A$ 的非对角部分；$N'=q^4(q^4-1)$，$\mu=\sum W/N'$。则
$$Q_4=\sum_{X\ne Z}W(W-1)-12(q-2)\Delta=\frac{(\sum W)^2}{N'}+\Big[\sum_{X\ne Z}(W-\mu)^2-\sum W\Big]-12(q-2)\Delta, \tag{2.1}$$
且 $\sum W=(q-1)^2\sum_Xd(d-1)$。第一个等号：同端点的两条不同两步路要么构成四边形，要么共用一条线，后者对应三角形加一点，每个三角形贡献 $12(q-2)$。将 $W=A^2-(q-2)A$ 展开，与命题 2.1 逐项一致。【数值 A1：$q=5$ 随机族，暴力枚举、命题 2.1、(2.1) 三者相等】

### 2.2 时刻模式分解与多线性展开（已证）

对 $t\ne u$，$\Phi_{t,u}=(E_t,E_u):K^6\to K^3\times K^3$ 是双射。令 $G_{t,u}(y,z)=1_S(\Phi_{t,u}^{-1}(y,z))$，这是 $S$ 作为两张时刻片之间的二部图。由于相邻点必异时刻，
$$\operatorname{tr}A^4=\sum_{\tau\text{ proper}}\Lambda_\tau,\qquad \Lambda_\tau=\operatorname{tr}(G_{\tau_1\tau_2}G_{\tau_2\tau_3}G_{\tau_3\tau_4}G_{\tau_4\tau_1}),$$
求和遍历 $\tau\in K^4$ 中循环相邻互异者，共 $P_4(q)=(q-1)^4+(q-1)$ 个。令 $\alpha=|S|/q^6$，$g=1_S-\alpha$，$\tilde n_t=n_t-\alpha q^3$。将四个因子都写成 $\alpha+g$ 展开，有：

- 恰含一个 $g$ 的项为 0，因为 $\sum_Pg(P)=0$；
- 两个 $g$ 落在对边的项为 0，因为两和分离；
- 两个 $g$ 落在共顶点 $X_i$ 的邻边上，给出 $\alpha^2q^3V(\tau_i)$，其中 $V(t)=\sum_y\tilde n_t(y)^2$；
- 三个 $g$ 给出 $\alpha\,C(\tau_i,\tau_{i+1})$，其中 $C(t,u)=\sum_{P\in S}\tilde n_t(E_tP)\tilde n_u(E_uP)$（这里用到 $\sum_P\tilde n_t(E_tP)\tilde n_u(E_uP)=0$）；
- 四个 $g$ 给出 $H_\tau=\operatorname{tr}(\hat G\hat G\hat G\hat G)$，$\hat G=G-\alpha J$。

对模式求和（固定一个 $\tau_i$ 的合法模式数为 $(q-1)(q^2-3q+3)$，固定相邻一对的为 $q^2-3q+3$）：
$$\operatorname{tr}A^4=\underbrace{P_4(q)\frac{|S|^4}{q^{12}}}_{\rm main}+\underbrace{4(q-1)(q^2-3q+3)\alpha^2q^3\sum_X\tilde n(X)^2}_{V\ \ge0}+\underbrace{4(q^2-3q+3)\alpha\sum_{P\in S}\Big[\big(\textstyle\sum_{X\in P}\tilde n\big)^2-\sum_{X\in P}\tilde n^2\Big]}_{C}+\underbrace{\sum_\tau H_\tau}_{H}.$$
【数值 A2：$q=5$，$H$ 由 625 个模式的片矩阵独立算出，等式精确成立】

**Fourier 形式。** $\hat G_{t,u}(b,c)=\hat 1_S(\chi_{t,b}+\chi_{u,c})$，$\chi_{t,b}=(tb,b)\in\Lambda_t$。故
$$\Lambda_\tau=q^{-12}\sum_{\eta_i\in\Lambda_{\tau_i}}\prod_i\hat 1_S(\eta_i-\eta_{i+1}).$$
计数的"顶点"全在锥 $\Lambda$ 上，"边权"是 $\hat 1_S$ 在锥上两点之差处的值，而 $K^6$ 中每个非零频率都以这种方式出现（$t\ne u$ 时分解唯一）。某个 $\eta_i=0$ 的项只涉及 $\hat n_t$，即点度部分；其余项都牵涉一般频率。

### 2.3 主项与退化项（已证）

设 $|S|=\delta q^4$，$\delta<1$。由 Cauchy–Schwarz，$\sum N^2\ge(q-1)^2(q|S|)^2/q^4$，故
$$\mathrm{main}=(1+O(q^{-1}))\delta^4q^8,\quad \mathrm{Coll}=(1+O(q^{-1}))\delta q^8,\quad \mathrm{Back}\ge(2\delta^2-O(q^{-1}))q^8 .$$
三项都是 $q^8$ 量级，主项最小。因此"$Q_4\ge c\delta^4q^8-$退化项"的形式是空的。退化项可以精确扣除：令 $H^\circ:=H-\mathrm{Back}-\mathrm{Coll}-\mathrm{Tri}$，则
$$Q_4=\mathrm{main}+V+C+H^\circ\quad\text{（恒等式）}. \tag{2.2}$$
若 $\sum_X\tilde n(X)^2=o(q^6)$ 且 $\sum_X d(X)\tilde n(X)^2=o(q^7)$（例如最大度 $O(q)$），则 $V,C=o(q^8)$，$Q_4=\mathrm{main}+H^\circ+o(q^8)$。无四边形等价于 $H^\circ=-\mathrm{main}-V-C$。

问题在于 $H^\circ$ 不能被任何自然范数以 $o(\mathrm{main})$ 控制：

- **逐模式 Cauchy–Schwarz。** $|H_\tau|\le\|\hat G_{\tau_1\tau_2}\hat G_{\tau_2\tau_3}\|_{HS}\|\hat G_{\tau_3\tau_4}\hat G_{\tau_4\tau_1}\|_{HS}$。其中 $\|\hat G_{tu}\hat G_{uv}\|_{HS}^2$ 含对角项 $\sum_y((1-2\alpha)n_u(y)+\alpha^2q^3)^2\approx\delta^2q^5$，而单模式主项只有 $(\delta q)^4$。片图每侧 $q^3$ 个顶点、度数 $\delta q\ll q^{3/2}$，处于平方根以下的稀疏区，每个模式损失 $q/\delta^2$。
- **整体谱。** 点图有 $n=q^4$ 个顶点、度数约 $\delta q^2\asymp\sqrt n$，正是 Moore 区。度数正则时 $\operatorname{tr}A^4=\lambda_1^4+\sum_{i\ge2}\lambda_i^4$，$\lambda_1^4\approx\mathrm{main}$，故 $Q_4=0$ 等价于 $\sum_{i\ge2}\lambda_i^4=\mathrm{Back}+\mathrm{Coll}+\mathrm{Tri}-\lambda_1^4$。对随机族，$\sum_{i\ge2}\lambda_i^4\approx\mathrm{Back}+\mathrm{Coll}+\mathrm{Tri}$。

### 2.4 方向反转（已证 + 启发）

整数 $W\ge0$ 满足 $(W-\mu)^2\ge(1-2\mu)W+\mu^2$（逐点验证 $W=0,1,\ge2$），故
$$\sum_{X\ne Z}(W-\mu)^2\ \ge\ N'\mu(1-\mu),$$
等号当且仅当 $W\in\{0,1\}$。代入 (2.1)：三角形为零时，$Q_4=0$ 当且仅当 $W$ 是 0/1 值，此时 (2.1) 的方括号取最小值 $-(\sum W)^2/N'$。**【已证】**

**含义（启发）。** 随机侧要证的是 $W$ 的方差**至少**达到 Poisson 水平，也就是非零频能量的**下界**。任何"一致性范数小"的假设都是非零频能量的**上界**，只会削弱 $Q_4$ 的下界。这与图中的 Moore 现象一致：度数 $\sqrt n$ 的无 $C_4$ 图（极图）谱最平坦，比随机图还"随机"。Sidon 集同理。所以在 $K^6$ 上用"结构 vs 伪随机"二分直接证明猜想，伪随机一侧在原理上需要非范数型输入。

【数值 A3】$q=5,7$ 的表格见输出。要点：随机族的 $\mathrm{Back}+\mathrm{Coll}$ 在 $\delta\approx0.5$ 时约为主项的 20 倍，在 $\delta\approx0.2$ 时约为 200 倍；无四边形的 v5-Sidon 族 $H^\circ=-\mathrm{main}$（精确），超额方差 $=-\mathrm{main}_W$；Wenger、Monster A、$\mathbb F_{q^3}$ 族的 $Q_4=q^5(q-1)^3$ 都略高于主项，v5 宿主的 $Q_4=q^5(q-1)^2(q-3)$ 略低于主项。

## 3. 染色版本

### 3.1 没有退化项（已证）

**命题 3.1.** $N_{\rm alt}:=\operatorname{tr}((A_RA_B)^2)$ 恰等于颜色依次为 $(R,B,R,B)$ 的有序四边形 $(L_1,\dots,L_4)$ 的个数。$N_{\rm pair}:=\sum_{X\ne Z}W_R(X,Z)W_B(X,Z)$ 恰等于颜色依次为 $(R,R,B,B)$ 的有序四边形个数。这里 $W_c$ 是经两条不同的 $c$ 色线的两步路数。

*证明。* 交替：折返要求同一条线既红又蓝；三个相邻点共线要求相邻两线同色；两者都不可能。成对：$X\ne Z$ 排除红段折返，蓝段折返要求同线异色；红红两步不共线由 $W_R$ 的定义保证；红蓝相接处两线异色，不可能共线；$X_2=X_4$ 要求同线异色。路径对与有序四边形一一对应。$\square$【数值 A4：$q=5$ 随机族逐项与暴力计数相等】

所以 2+2 染色确实消去了 §2.3 的退化项，主项为 $N'\mu_F^2$ 与 $N'\mu_{W_R}\mu_{W_B}$。但
$$|\langle F-\mu,F^{T}-\mu\rangle|\le\|F-\mu\|_2^2,\qquad \|F-\mu\|_2^2\ge\textstyle\sum F-N'\mu^2,$$
主项与误差之比为 $\mu_F\asymp I_{RB}/q^6$，是常数（临界）。成对型同理。

### 3.2 两半各自的稠密伪随机障碍（已证）

- **交替型：A2**（round6 定理 A2）。$d_R\equiv d_B\equiv m$ 精确正则，故 $V=C=0$，且 $N_{\rm alt}=0$。所以在交替型计数中，$H$ 部分恰等于 $-\mathrm{main}$。A2 的色类在 $K^6$ 中关于线性相位 $e(k\sigma_1)$ 有大偏差，因此不构成对 $U^2(K^6)$ 型随机侧的反例。
- **成对型：A3q（新）。** Wenger 宿主（方向 $(1,t,t^2,t^3)$），红线 $t\in\mathrm{QR}$，蓝线 $t\in\mathrm{NQR}$。

 **命题 3.2.** 设 $p>3$。A3q 满足：(i) 无成对型四边形；(ii) 每点 $d_R=d_B=(q-1)/2$；(iii) 对每个 $\xi\ne0$，$|\hat 1_R(\xi)|\le\frac{5\sqrt q+1}{q-1}|R|$，蓝色同；(iv) $I_{RB}=q^4((q-1)/2)^2$；(v) 宿主的 $|S-S+S|/|S|\asymp q^2$。

 *证明。* (i) Wenger 的四边形都是平面平行四边形，对边同向从而同色（round6 定理 A3）。(ii) 每点每方向恰一条线。(iii) $R=\gamma(\mathrm{QR})\times K^3$，$\gamma(t)=(t,t^2,t^3)$。$\hat 1_R(a,b)=[b=0]\,q^3\sum_{t\in\mathrm{QR}}e(a\cdot\gamma(t))$，且 $\sum_{t\in\mathrm{QR}}=\frac12\sum_{t\ne0}(1+\chi(t))e(a\cdot\gamma(t))$。$a\ne0$ 时 $a\cdot\gamma$ 是次数 $1\le d\le3<p$ 的多项式，由 Weil 界，加性和 $\le2\sqrt q+1$，混合和 $\le3\sqrt q$【已证·引用】。(v) $|\gamma-\gamma+\gamma|\asymp q^3$【数值 A5：$q=7,11,13$ 时约 $0.45$–$0.47\,q^3$】。$\square$

 【数值 A5】偏差实测约 $3.7q^{-1/2}$（$q=53$ 时 0.52）。

**结论。** 成对型这一半，在点度正则、$K^6$ 一致、加性随机（$K\asymp q^2$）的条件下仍可为零，而 $I_{RB}\asymp q^6$。交替型这一半的已知零例都是 Fourier 结构化的（§6.2 在斜率染色类中证明这是必然的）。所以：**2+2 的任何随机侧都必须同时使用两半；单独的成对型计数引理在 $K^6$ 的一致性范数下不成立。**

### 3.3 候选高阶范数在障碍上的取值

| 候选 | 随机族 | A1 / Monster A / $\mathbb F_{q^3}$ | A2 / v5 | A3q / Wenger | 能否区分 |
|---|---|---|---|---|---|
| 点度方差 $\sum\tilde n^2/q^6$ | $O(\delta/q)$ | 0 | 0 | 0 | 否 |
| $K^6$ 一般频率偏差 | 未证（数值 0.09–0.27） | 1（子空间） | 1（超平面 $\sigma_3=\beta_1$） | $\le5q^{-1/2}$ | Wenger 型不可区分 |
| $\Lambda$ 上（点度）偏差 | 小 | 宿主 0；A1 红类 $\approx1$ | 0 | 0 | 否 |
| 片图盒范数（$(t,u,t,u)$ 型） | 小 | 极大（全部四边形） | 0（C3$_x$） | 小 | 只看一类模式 |
| $H^\circ$ 本身 | $\approx0$ | $>0$ | $<0$ | $>0$ | 同义反复 |

（第二行"随机族"一列的渐近阶未在本稿证明，只给数值。）

## 4. $K=|S-S+S|/|S|$ 的分带

| 带 | 已知 | 本轮 |
|---|---|---|
| $K=o(q)$ | 定理 2.1：$|S|\le q^3(1+K)=o(q^4)$；$K=O(q^{1-\varepsilon})$ 给出幂次节省 | — |
| $K\asymp q$ | 定理 2.1 失效（v5 宿主 $|S-S+S|=q^5$；接触超平面 $\{\sigma_3=\beta_1\}$ 为五维子空间，陪集引理只给 $q^3+q^4$） | v5 宿主的任意子族、任意染色：成对型自由 ⇒ $I_{RB}=O(q^{11/2})$（§5）。接触超平面整体**未覆盖** |
| $K\asymp q^2$ | 无 | 成对型一半：A3q 说明 $U^2(K^6)$ 随机侧为假；交替型、2+2 联合：未知 |

两侧之间的 $K\asymp q$ 带，正是已知最大构造（v5 即 $\mathcal W_q$ 宿主上的 Sidon 全纤维）所在之处。本轮在这一带只处理了 v5 宿主。

## 5. v5 宿主的一般染色

宿主为 $L(a,b,d,e)=\{(x,ax+b,a^2x+d,bx+e)\}$，$(a,b,d,e)\in K^4$。称 $P(L)=(a,b)$ 为 $L$ 的**对偶点**。以下设 $\mathrm{char}K>3$。

### 5.1 相交与抛物线（已证）

**引理 5.1.** (i) $L\ne L'$ 相交，当且仅当 $a\ne a'$，$d-d'=(a+a')(b-b')$，且 $e-e'=(b-b')^2/(a-a')$。交点时刻为 $x=-(b-b')/(a-a')$。

(ii) 给定抛物线 $\Pi:\ b=\alpha a^2+\beta a+\gamma$（$\alpha\ne0$），对对偶点在 $\Pi$ 上的线定义
$$s_\Pi=\frac{d-\alpha a^3-\beta a^2}{\alpha},\qquad \kappa_\Pi=e-\alpha d-\alpha\beta a^2-\beta^2a,\qquad t_\Pi=s_\Pi-\frac{a^3}3 .$$
对偶点都在 $\Pi$ 上的两条线 $L,L'$ 相交，当且仅当 $a\ne a'$、$\kappa_\Pi(L)=\kappa_\Pi(L')$，且 $t_\Pi(L')-t_\Pi(L)=-(a'-a)^3/3$。

(iii) v5 的每个四边形 $(L_1,\dots,L_4)$ 的四个对偶点都在同一条 $\alpha\ne0$ 的抛物线 $\Pi$ 上，满足 $a_1+a_3=a_2+a_4$，且四线 $\kappa_\Pi$ 相同。

*证明。* (i) 逐坐标解方程。(ii) 在 $\Pi$ 上 $b-b'=(a-a')(\alpha(a+a')+\beta)$。代入 (i)，并利用 $(a+a')(a^2-a'^2)=a^3-a'^3+aa'(a-a')$，得
$$d-d'=[g(a)-g(a')]+\alpha aa'(a-a'),\qquad e-e'=[h(a)-h(a')]+\alpha^2aa'(a-a'),$$
其中 $g=\alpha a^3+\beta a^2$，$h=\alpha^2a^3+2\alpha\beta a^2+\beta^2a$。第二式减去第一式的 $\alpha$ 倍，得 $\kappa$ 相等；第一式除以 $\alpha$，得 $s'-s=aa'(a'-a)$；再减去 $(a'^3-a^3)/3$，得 $t'-t=aa'(a'-a)-(a'^3-a^3)/3=-(a'-a)^3/3$。反之，两条件合起来恢复 (i) 的两个等式。(iii) 由 [v5 §3](routeA_v5_multicoord_obstruction.md)【已证·引用】：四边形的四个斜率互异，$a_1+a_3=a_2+a_4$，四个顶点时刻满足 $x_1+x_3=x_2+x_4$。对偶点 $P_iP_{i+1}$ 连线的斜率为 $-x_i$（由 (i)），故对偶四边形的边斜率交错和为零。在对偶平面 $(a,y)$ 中作变换 $y\mapsto y+\lambda a+\mu a^2+\nu$。它不改变横坐标，使每条边的斜率增加 $\lambda+\mu(a_i+a_{i+1})$，从而保持边斜率的交错和。取 $\lambda,\mu,\nu$ 把 $P_1,P_2,P_4$ 移到 $y=0$（三个横坐标互异，Vandermonde 可解）。记 $l=a_2-a_1$，$l'=a_4-a_1$，则 $a_3=a_2+a_4-a_1$，四边斜率依次为 $0,\ y_3/l',\ y_3/l,\ 0$，交错和 $y_3(1/l-1/l')=0$。因 $a_2\ne a_4$，得 $y_3=0$。所以原来的四点在 $y=-(\lambda a+\mu a^2+\nu)$ 上。若 $\mu=0$，四点共线，四边斜率相等，四个顶点时刻相同，矛盾。最后，$\kappa$ 的相同由 (ii) 沿四边形传递得到。$\square$

【数值 B1】$q=5$ 全部、$q=7$ 抽样 40 个基点：每个基点的有序四边形数为 $q(q-1)^2(q-3)$，全部闭合，全部满足共抛物线与可加条件。

### 5.2 片图（已证）

对 $\Pi$（$q^2(q-1)$ 个）与 $\kappa\in K$，令片 $H_{\Pi,\kappa}$ 为对偶点在 $\Pi$ 上、$\kappa_\Pi=\kappa$ 的 $q^2$ 条线。映射 $L\mapsto(a,t_\Pi(L))\in K^2$ 是双射。由引理 5.1(ii)：

**命题 5.2.** $H_{\Pi,\kappa}$ 的相交图同构于 Cayley 图 $\mathrm{Cay}(K^2,\mathcal C)$，$\mathcal C=\{(u,-u^3/3):u\in K^*\}$。对 $a,b\in\mathcal C$，$b\ne\pm a$，平行四边形 $(v,v+a,v+a+b,v+b)$ 按此循环次序是 v5 的四边形。v5 的每个四边形恰好落在一个片中（由 5.1(iii)，且三点确定抛物线）。每对相交线恰好同属 $q-1$ 个片（经过两个横坐标不同的点、$\alpha\ne0$ 的抛物线有 $q-1$ 条，$\kappa$ 由线决定）。

*证明。* 平行四边形四顶点的横坐标为 $x,x+u,x+u+w,x+w$。四个交点时刻为 $-(\alpha(x_i+x_{i+1})+\beta)$，在 $u,w\ne0$、$u\ne\pm w$ 时两两不同，故四点互异，四线互异。$\square$【数值 B2：$q=7,11,13$ 各 3 个随机片，全部线对的实际相交与 Cayley 预测一致，0 例外】

$\mathcal C$ 是伪随机的：令 $M(q)=\max_{\xi\ne0}|\hat 1_{\mathcal C}(\xi)|$。$\xi_2\ne0$ 时由 Weil 界（三次多项式，$p>3$），$|\sum_{u\in K}e(\xi_1u-\xi_2u^3/3)|\le2\sqrt q$；$\xi_2=0$ 时和为 $-1$。故 $M(q)\le2\sqrt q+1$【已证·引用；数值 B3：$q\le101$ 时 $M/(2\sqrt q+1)\in[0.59,0.995]$】。

### 5.3 主定理（已证）

**定理 5.3.** 设 $\mathrm{char}K>3$。对 v5 宿主的任意子族及任意红蓝染色，若不含成对型（循环颜色 RRBB）四边形，则
$$I_{RB}=\sum_Xd_R(X)d_B(X)\le\varphi M(q)\,q^5+O(q^{21/4})\le(2\varphi+o(1))q^{11/2}.$$

*证明。* 固定一个片，记其红、蓝顶点集为 $R,B\subset G=K^2$，$\nu=|\mathcal C|/q^2$，$M=M(q)$。

**第一步：成对型计数的分解。** 对 $a\in\mathcal C$，令 $F_a=1_R\cdot1_R(\cdot+a)$，$H_a=1_B\cdot1_B(\cdot+a)$，
$$T_a:=\sum_v\sum_{b\in\mathcal C}F_a(v)H_a(v+b)$$
为第一边方向为 $a$ 的成对型平行四边形 $(v,v+a\in R;\ v+b,v+a+b\in B)$ 的个数。$b=\pm a$ 的项因 $R\cap B=\varnothing$ 自动为零，所以每一项都是 v5 的成对型四边形。由假设，对所有 $a\in\mathcal C$ 有 $T_a=0$。

**第二步：每个方向的上界。** Fourier 展开 $T_a=q^{-2}\sum_\xi\hat H_a(\xi)\overline{\hat F_a(\xi)\hat 1_{\mathcal C}(\xi)}$，主项 $\xi=0$，其余用 Parseval：
$$T_a\ \ge\ \nu|F_a||H_a|-M\sqrt{|F_a||H_a|}.$$
故 $X_a:=|F_a||H_a|=r_R(a)r_B(a)\le(M/\nu)^2$，其中 $r_R(a)=|R\cap(R-a)|$。

**第三步：对方向求和的下界。** 令 $\mathcal P(a)=r_R(a)r_B(a)$。$\hat r_R=|\hat 1_R|^2\ge0$，故
$$\sum_{a\in G}\mathcal P(a)=q^{-2}\sum_\xi|\hat 1_R(\xi)|^2|\hat 1_B(\xi)|^2\ \ge\ \frac{|R|^2|B|^2}{q^2},$$
且 $\sum_\xi|\hat{\mathcal P}(\xi)|\le q^{-2}\|\hat r_R\|_1\|\hat r_B\|_1=q^2|R||B|$。于是
$$\sum_{a\in\mathcal C}\mathcal P(a)\ \ge\ \nu\sum_{a\in G}\mathcal P(a)-Mq^{-2}\sum_\xi|\hat{\mathcal P}(\xi)|\ \ge\ (q-1)\frac{|R|^2|B|^2}{q^4}-M|R||B|.$$

**第四步：合并。** 令 $\pi=|R||B|/q^4$。合并两步得 $(q-1)\pi^2-M\pi-M^2/(q-1)\le0$，即
$$\pi\le\varphi M/(q-1).$$
片内红蓝边数（同样由 Fourier）满足
$$E_{RB}\le\nu|R||B|+M\sqrt{|R||B|}\le\varphi Mq^2+M^{3/2}\varphi^{1/2}q^2(q-1)^{-1/2}.$$

**第五步：汇总到宿主。** 由命题 5.2，$(q-1)I_{RB}=\sum_{\Pi,\kappa}E_{RB}(\Pi,\kappa)$，片数为 $q^3(q-1)$。所以 $I_{RB}\le q^3\max E_{RB}$。$\square$

**推论 5.4.**
1. v5 宿主上 $\iota^{2+2}\le(2\varphi+o(1))q^{11/2}$。下界为 $q^4(q-1)$：一个斜率全红、其余斜率全蓝；红线两两不交，没有成对型；交替型要求两条红线斜率相等，而四边形的四个斜率互异。
2. **颜色只依赖对偶点 $(a,b)$**（等价于在平移 $(z,w)\mapsto(z+c_1,w+c_2)$ 下不变）的染色，若不含成对型，则 $I_{RB}\le q^5$。片中的染色只依赖横坐标，$R=A\times K$，$B=A'\times K$；成对型自由迫使 $(A-A)\cap(A'-A')=\{0\}$，即 $(r,b)\mapsto r+b$ 单射，$|A||A'|\le q$；于是 $E_{RB}\le q|A||A'|\le q^2$。这推广了 round6 命题 B4（斜率染色）。

**注 5.5.**
1. **只用到成对型一半。** 交替型一半在片中允许稠密染色（A2 就是只依赖横坐标、满足 $(A\hat+A)\cap(A'\hat+A')=\varnothing$ 的情形），与 A2 的 $I_{RB}\asymp q^6$ 一致。机制是：在稠密模型中，成对型计数 $\sum_\xi|\hat 1_R|^2|\hat 1_B|^2$ 是正定型；交替型计数 $\sum_\xi\hat 1_R^2\overline{\hat 1_B}^2$ 不是。
2. **这是宿主内部的随机侧。** 每一片的连接集是 Weil 伪随机的三次曲线，因此相对误差为 $q^{-1/2}$ 的计数引理成立，不需要任何逆定理。按带划分，v5 宿主在 $K^6$ 中处于 $K\asymp q$；在片坐标 $K^2$ 中，片图的"宿主"是 Cayley 图，因而稠密。
3. **为何不能直接搬到一般 $K^6$（启发）。** 一般线族对应的"片"是 $R_t$ 的陪集，即线性子空间，其指示函数的 Fourier 集中在 $\Lambda_t$ 上，不是伪随机的。正定性只在 $(t,u,t,u)$ 型（平行四边形）上保留，而这一部分已由定理 2.1 处理。
4. **与未染色界的关系。** 对 v5 子族用 round6 命题 1.3 的随机染色，得到无四边形子族至多 $O(q^{15/4})$ 条线，弱于 v7 已有的 $(1+o(1))q^{7/2}$。定理 5.3 的价值在染色版：它是 v5 宿主上第一个对**任意**染色成立的 $o(q^6)$ 界，round6 中这一情形未证。

**【数值 B4】** 在 $q=11,13,17$ 的随机染色上逐方向检查：第二步的不等式全部成立（最小余量 $\ge0$），第三步的不等式也成立，但小 $q$ 时其右端为负，只说明无矛盾。$N_{\rm pair}$ 与稠密模型值 $\nu^2\sum_ar_Rr_B$ 同阶（例如 $q=17$、密度 0.3 时为 712 对 807）。**【数值 B5】** 片图 $H_q$ 的局部搜索（模拟退火加贪心修复，最终染色重新全量核对）：无成对型时 $E_{RB}/q^2\approx2.3$–$3.3$（$q=7,\dots,23$），无 2+2 时 $\approx1.2$–$1.3$。$E/q^{5/2}$ 随 $q$ 下降，定理上界 $2\varphi q^{5/2}$ 比搜索值大 1–2 个数量级。数值与"片中最优为 $\Theta(q^2)$"相容。若成立，则 v5 上 $\iota^{\rm pair}=\Theta(q^5)$；但片之间的相容性没有用到，所以片中最优只是上界工具。

## 6. 逆定理与密度增量

1. **片中不需要逆定理（已证）。** 定理 5.3 第三步说明：片中稠密的红蓝对必然产生成对型四边形，结构化或随机化都一样，因为主项是正定型。在 v5 宿主上，"结构 vs 随机"二分被一个无条件计数取代。
2. **斜率染色中交替型自由 ⇒ Fourier 偏差（已证·引用）。** 设 $q=p$，v5 或 Monster A 宿主上的斜率（线性型）染色 $T_R,T_B$ 无交替型，即 $(T_R\hat+T_R)\cap(T_B\hat+T_B)=\varnothing$，且 $|T_R|,|T_B|\ge cp$。由 Dias da Silva–Hamidoune，$|T\hat+T|\ge\min(p,2|T|-3)$，故某个色类 $T$ 满足 $|T\hat+T|\le p/2$，于是 $|T+T|\le(1+\frac1{2\tau})|T|$，$\tau=|T|/p\le\frac12-c+O(1/p)$。由能量与 Parseval，
 $$\max_{k\ne0}|\hat 1_T(k)|\ge|T|\sqrt{\tau(1-2\tau)/(1+2\tau)}\ge c'(c)|T|.$$
 在 $K^6$ 中这就是色类在一般频率 $(ke_1,0)$ 处的偏差 $\ge c'|R|$。这是交替型一半在受限类中的逆定理。成对型一半没有对应的逆定理（A3q）。
3. **$K^6$ 中的 Roth 式增量（启发）。** $K^6$ 只有 6 维，按线性型陪集的 $(1+\eta)$ 倍增量走两步就进入四维陪集，而那里推论 2.3 只给 $q^{7/2}$，与增量后的规模 $\gg\delta q^2$ 不矛盾。Bohr 集版本：若 $S$ 在秩 $d$、相对密度 $\theta$ 的 Bohr 集中稠密，定理 2.1 给出 $|S|\le q^3\,3^{O(d)}/\theta$，所以结构侧能吸收秩 $c\log q$ 的 Bohr 集。缺口在于与之配套的计数引理：§2.4 表明它不能是范数型的。

## 7. 下一步

1. **把 v5 的 $q^{11/2}$ 推到 $q^5$。** 片中问题是自含的加性组合问题：$R,B\subset\mathbb F_p^2$，在 $\mathrm{Cay}(\mathbb F_p^2,\{(u,u^3)\})$ 中没有 RRBB 平行四边形，问红蓝边数是 $O(q^2)$ 还是可达 $q^{5/2}$。数值支持 $O(q^2)$。可用的额外信息：第二步对**每个**方向都成立，以及片之间的相容性（同一条线属于 $q(q-1)$ 个片）。
2. **接触超平面 $\{\sigma_3=\beta_1\}$（五维，$K\asymp q$）。** 其中的线 $(x,ax+b,cx+d,bx+e)$ 的 $e$ 坐标传递与 v5 相同，只依赖对偶点 $(a,b)$；$c$ 自由。下一步检验：它的四边形是否也分解为若干伪随机 Cayley 片的平行四边形，比如按 $(a,b,c)$ 的某个二次曲面分片。若是，§5 的论证可以直接推广到整个 $K\asymp q$ 带中的这个宿主。
3. **一般 $\mathcal W_f$ 宿主**（Behrend 稿 §3.3）：检验 $f\ne m^2$ 时片是否仍是 Cayley 图、连接集是否仍是 Weil 伪随机曲线。
4. **2+2 的联合随机侧。** 一般情形中必须同时使用两半（A2 与 A3q）。可检验的候选是：$N_{\rm alt}+N_{\rm pair}$ 能否在点图层面写成某个正定型加上可控误差。

## 8. 核验记录

| 段 | 内容 |
|---|---|
| A0 | $q=5,7$ 宿主 Cayley 图全部特征值的三类取值 |
| A1 | $q=5$ 随机族：暴力枚举、命题 2.1、(2.1) 三者一致 |
| A2 | $q=5$：$\operatorname{tr}A^4=\mathrm{main}+V+C+H$，$H$ 由片矩阵独立计算 |
| A3 | $q=5,7$：随机族、Wenger、v5、Monster A、$\mathbb F_{q^3}$、v5-Sidon 的分解表与 Fourier 偏差 |
| A4 | 命题 3.1 的暴力核对；A1/A2/A3/A3r 与随机染色的比值。注意 $q\le7$ 时 $\le3$ 个方向必然仿射相关，色类 Fourier 偏差平凡地为 1 |
| A5 | A3q 色类的 $K^6$ Fourier 偏差（$q=11$–$53$）；Wenger 宿主的三倍集比 |
| B1–B3 | 引理 5.1(iii) 与计数；片图的 Cayley 同构；Weil 常数 |
| B4 | 定理 5.3 第二、三步的不等式在随机染色上的逐项检查 |
| B5 | 片图局部搜索（`round7_hq_search.cpp`） |

优先复核：引理 5.1(ii) 的两个余边界计算；命题 5.2 中"每个四边形恰在一个片中、每对相交线恰在 $q-1$ 个片中"；定理 5.3 第三步对 $\sum|\hat{\mathcal P}|$ 的估计；第五步的计数。

## 9. 补充：$\iota^{2+2}$ 的修复定义、守恒量陷阱、与另一份 v5 证明的比较

### 9.1 修复定义（已证 + 已证·引用）

round6 定义的无限制 $\iota^{2+2}(q)\ge q^6$（协调者转述的红队反例：$H_0=\{w=0\}$ 中一个平行类 $q^2$ 条红线，所有不平行于 $H_0$ 的线为蓝线，$I_{RB}=q^6$）。因此 round6 命题 1.3 的前提为假，需要修复。

**仅加线数上限不够。** 取过一点 $O$ 的全部 $\approx q^3$ 条线，一半红一半蓝。共点线之间不存在四边形（任两条只交于 $O$），于是 $|R|+|B|\approx q^3\le2q^4$，$I(R\cup B)\approx q^6$，而 $I_{RB}\approx q^6/4$。所以 $|R|+|B|\le2q^4$ 与 $I(R\cup B)\le Cq^6$ 两个条件都排除不了它。病根在高度点：两个反例的全部贡献都来自度数 $\gg q$ 的点。

**修复定义。** 对常数 $K_0\ge1$，令
$$\iota^{2+2}_{K_0}(q)=\sup\Big\{\sum_{X:\ d_R(X)+d_B(X)\le K_0q}d_R(X)d_B(X)\ :\ (\mathcal R,\mathcal B)\ \text{为 }K^4\text{ 中真实直线的 2+2 无四边形二染色}\Big\}.$$
上述两个反例在此定义下的值为 0。

**命题 9.1（归约保留）。** 若 $\mathcal L$ 无四边形且 $|\mathcal L|=M\ge\varepsilon q^4$，取 $K_0=2/\varepsilon$，则存在染色使截断和 $\ge(\varepsilon^2/16-o(1))q^6$。因而：若对每个固定的 $K_0$ 都有 $\iota^{2+2}_{K_0}=o(q^6)$，则 $M_4(q)=o(q^4)$。定量地，若 $\iota^{2+2}_{K_0}\le CK_0^{A}q^{6-\eta}$，则 $M_4(q)=O(q^{4-\eta/(A+2)})$。

*证明。* 由[折线界](conlon_path_bounds.md) §2【已证·引用】，$I=\sum_X d(d-1)\le(\tfrac12+o(1))q^6$。故
$$\sum_{d(X)>K_0q}d(X)\le\frac{I}{K_0q-1}\le\Big(\frac{1}{2K_0}+o(1)\Big)q^5\le\frac{qM}{4}.$$
于是低度点上的关联数 $\ge\frac34qM\ge\frac34\varepsilon q^5$。由 Cauchy–Schwarz，$\sum_{\rm low}d(d-1)\ge(\frac34\varepsilon q^5)^2/q^4-q^5$。独立均匀染色下 $\mathbb E[d_Rd_B]=d(d-1)/4$，而截断只依赖总度数，与染色无关。定量部分同理，取 $K_0\asymp1/\varepsilon$。$\square$

v5 宿主的点度恒为 $q$，所以 §5 的定理直接是 $\iota^{2+2}_{K_0}$ 在 v5 上的界，不受影响。

### 9.2 守恒量陷阱的核对

对固定的斜率对 $(s_1,s_2)$，$d-(s_1+s_2)b$ 在交点处守恒（引理 5.1(i) 的第二式）。任何在斜率四元组固定的条件下做的估计都无法相消。定理 5.3 没有落入这个陷阱：第二步固定的是第一边的片内方向 $a=(u,-u^3/3)$，求和与 Weil 相消发生在第二边方向 $b\in\mathcal C$ 上，即斜率增量 $w$ 遍历 $K^*$；第三步再对 $a\in\mathcal C$ 求和。所以 $s_1+s_2$ 在两步中都在变化。片内与上述守恒量对应的是"固定横坐标对 $(x,y)$ 时 $t$ 的平移为常数"，这正是 Cayley 结构本身，并不进入误差项。数值 B4 逐方向验证了第二步的不等式。

### 9.3 与 `round6_v5_general_2plus2_power_saving.md` 的比较

该稿的路线是：用点传递自同构把基点移到原点，按斜率作闭合映射 $\Psi$，同时使用交替与成对两半，用相对斜率不变量把问题切成 Cayley 图 $\mathrm{Cay}(K\times K^\times,\Gamma_q)$ 的独立集，最后用 Weil 混合和加 Hoffman 比值界，得到 $I_{RB}<q^{11/2}$。§5 的路线是：按抛物线与 $\kappa$ 分片，每片是 $\mathrm{Cay}(K^2,\{(u,-u^3/3)\})$，只使用成对型一半，靠正定性与 Weil 加性和，得到 $(2\varphi+o(1))q^{11/2}$。两者指数相同，互相独立。§5 的假设更弱（只禁 RRBB），因此也给出 $\iota^{\rm pair}_{v5}=O(q^{11/2})$。顺带：该稿推论 2 的 $q^{15/4}$ 弱于 v7 已有的 $(1+o(1))q^{7/2}$（与注 5.5.4 同）。

**哪些成分能离开宿主对称性存活。**

| 成分 | 一般（点正则）线族 | 说明 |
|---|---|---|
| 基点双计数 $\sum_{X_0}\sum_{\ell\ni X_0}\#\{\text{与 }\ell\text{ 相交的异色线}\}=2(q-1)I_{RB}$ | 存活 | 纯计数 |
| 颜色分情形：同色角 ⇒ 成对型，异色角 ⇒ 交替型 | 存活 | 纯组合 |
| "$S_{s_1}$ 中的线与 $S_{s_2}$ 中的线在 $\ell(s_1)\cup\ell(s_2)$ 之外不相交" | 存活（作为关系） | 由 2+2 自由直接得到 |
| $\Psi$ 是单值的（每条两步路恰有一个闭合伙伴，$W\le2$） | **失效** | 全空间中与 $m$、$\ell_2$ 都相交的线组成平面线束，闭合关系的度数约为 $q$ |
| 闭合图是固定的伪随机 Cayley 图（Hoffman 或正定性需要） | **失效** | 无宿主时，闭合图只能取在族本身上，而 2+2 自由正好说明它有大独立集，论证是循环的；若取全空间为宿主，§9.1 的反例就是全空间闭合图的大独立集 |
| Weil 界 | 只在代数宿主上可用 | |

**障碍的名称。** 这类论证需要宿主同时满足 (a) **闭合唯一**：任意两点间的两步路至多成对出现，等价于宿主自身的四边形与两步路对一一对应；(b) **闭合图伪随机**：独立数或正定型由特征和控制。点正则本身两条都不提供。

**其他宿主。**
- **Monster A、$\mathbb F_{q^3}$ 族（$K\asymp1$，四维子空间）。** 闭合是 $K_{q,q}$ 网格型，(b) 不成立，但 round6 B1' 的直接打包已给出精确的 $\tfrac12q^4(q-1)$，不需要 Weil。
- **接触超平面 $\{\sigma_3=\beta_1\}$（$q^5$ 条线，$K\asymp q$）。** 它包含 $q$ 个平行三维空间 $\{z-c_0x=d\}$，每个都是一份三维 Wenger（广义四边形型）几何。其中两点间的两步路可多达约 $q$ 条，所以 (a) 失效。在度数截断定义下，这一宿主上的 2+2 问题至少包含"三维 Wenger 几何中的 2+2 染色"，后者是否允许每份 $\asymp q^5$（合计 $q^6$）尚不清楚。**这是 $K\asymp q$ 带中下一个具体的检验对象，§7 第 2 条相应地改为先做这个三维子问题。**
- **$\mathcal W_f$（$f\ne m^2$）。** 未检验 (a)、(b)。
