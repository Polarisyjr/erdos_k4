# 路线 C · 组合方法：局部到整体的归约，以及局部稳定性在小域上的失败

2026-12-17。本文件由协调者保存。代理写入时被运行环境拦截，协调者按代理回复原文写入。脚本在 `scripts/`，输出在 `checks/`。

**目标：** 在斜率场 $\mathcal F_\alpha$ 上证明 Conlon 猜想 1，其中 $\alpha:K^3\to K$ 是任意查表函数，不作多项式假设。**一般证明未完成。**

每条结论只带一个标记：
- **已证**：本稿给出完整证明，待独立复核。
- **候选证明**：论证完整，但有一步只给了要点。
- **数值**：小域计算，不作渐近依据。
- **猜测**。

## 记号

沿用 round10a/11a。$K=\mathbb F_q$，$q$ 奇。$\mathcal F_\alpha=\{L(a,b,\alpha(a,b,e),d,e)\}$。$\mathcal L\subseteq\mathcal F_\alpha$ 是无四边形子族，$d(P)$ 是点度。

对点 $X$：
- $S_X$ 为过 $X$ 的 $\mathcal L$ 线的斜率集，$|S_X|=d(X)$；
- $U_X=\{(\ell,P,L):X\in\ell\in\mathcal L,\ P\in\ell\setminus X,\ P\in L\in\mathcal L,\ L\ne\ell\}$；
- $m_X=\max_{\Pi\ni X}\#\{L\in\mathcal L:X\in L\subset\Pi\}$，$\Pi$ 取遍过 $X$ 的 2-平面。

局部模型 $G[b_0,\lambda]$：
- 顶点为 $(u,r,s)$，团为 $C_{u,r}$，团与团之间是平移匹配 $s\mapsto s+\delta$。
- 保留规则见 10a 引理 1.2：团边保留当且仅当 $\lambda_v=\lambda_{v'}$；匹配边保留当且仅当 $\lambda_v-\lambda_{v'}=\gamma\big(b_0(s')-b_0(s)\big)$，其中 $\gamma\delta=1/u-1/u'$。
- $V_S$ 是星斜率落在 $S$ 中的顶点，$|V_S|=|S|(q-1)^2$。
- $A(b_0|_S)$ 是 $b_0|_S$ 与某个仿射函数吻合的最大点数；$|S|\ge2$ 时至少为 2。

## 0. 结论

1. **主定理（定理 R，已证；依赖已复核的 v10 平面集中定理）。** 定义局部量
   $$\theta(\varepsilon,q)=\max\Big\{\tfrac{|U|}{|S|(q-1)^2}:\ S\subseteq K,\ A(b_0|_S)\le\varepsilon|S|,\ \lambda\text{ 任意},\ U\subseteq V_S\text{ 在 }G[b_0,\lambda]\text{ 中独立}\Big\}.$$
   则对一切 $\alpha$、一切 $\varepsilon\in(0,1]$，有
   $$M(\mathcal F_\alpha)\le\Big(\theta(\varepsilon,q)+\tfrac1q+C\varepsilon^{-1/2}q^{-1/3200}\Big)q^4 .$$
   由此得到两个推论：
   - 若**局部稳定性 LS** 成立（对每个 $\eta>0$ 都有 $\varepsilon>0$，使 $\limsup_q\theta(\varepsilon,q)\le\eta$），则对一切 $\alpha$ 有 $M(\mathcal F_\alpha)=o(q^4)$，再由 11c 得 $M(\mathcal K_q)=o(q^4)$。
   - 若存在 $\varepsilon,c>0$，使大 $q$ 时 $\theta(\varepsilon,q)\le1-c$，则 $M(\mathcal F_\alpha)\le(1-c+o(1))q^4$。

   协调者方案中的第 (ii) 步（曲线低次检验）和路线 B 都不在这条链上。整体一步由 v10 完成：v10 对任意直线族成立，不要求各点的平面拼成一个整体多项式。所以需要的逆定理是**纯局部**的："星不平面集中 ⟹ 局部独立集小"。
2. **加权与鲁棒性（已证）。** 协调者的两条鲁棒性断言都成立（§3.1）。$\mathcal L$ 的富集度在各时刻片上近乎均分（引理 T），所以 $-ab$ 型的"单片集中"在加权版本中不会出现。
3. **局部稳定性在小域上失败（已证，有计算证书）。**
   - 11a 的猜测 5.3（"空局部图 ⟹ 星平坦"）在 $q=7$ 与 $q=11$ 都不成立。$b_0=s^2$ 存在满标号，并且所有星点 $P$ 的星也是弧（没有三线共面）。因此 $\theta(2/q,q)=1$ 对 $q=5,7,11$ 成立，带 $P$ 见证的加强版 LS2 在这些 $q$ 上也不成立。
   - 具体例子都是闭式有理函数：$q=11$ 时 $\alpha=a^2-2(b^2/e)^2$，$q=7$ 时 $\alpha=a^2-3(b^2/e)^2$。两者都在 $K^4$ 中独立核对过，过原点的各提升点上没有四边形。
   - 机制见引理 4.2（已证）：二次星只差一个上边缘，就化为"团上常值"的问题，条件 $t_{u,r}-t_{u',r'}\ne\delta(1/u+1/u')$ 化为一条曲线上的有理点问题。对 $t=r/u^2$ 这一族，大 $q$ 时由 Weil 估计必然失败（候选证明）；闭式族只在 $q=7,11$ 成立（数值，$q\le19$）。
   - 因此 LS 只可能是**渐近**命题。$q\le11$ 的任何精确计算都不能支持它，10a 的退火"证据"也作废。
4. **目标 2（已证的约化）。** 若 $\alpha(\mathcal G_\alpha)\ge\varepsilon q^6$，则至少 $\frac\varepsilon2q^4$ 条线上有一半的点满足 $\alpha(G_X)\ge\frac\varepsilon4|V|$（重线引理 5.1）。$-ab$ 的好点每条线上恰好 1 个，这解释了它在 $\mathcal G$ 中为什么损失 55%。
5. **目标 1、2、3 都没有达到。** 本稿的实质进展有三点：
   - 把整个问题化为单基点上的 LS（定理 R）；
   - 证明 LS 在 $q\le11$ 为假，只能是渐近命题；
   - 给出二次星情形的精确化归（引理 4.2）。

## 1. 已用的输入

- **(P6.1)** 11a 命题 6.1（已证，11a）：$U_X$ 在 $G_X$ 中独立，且 $\sum_X|U_X|=(q-1)\sum_Pd(P)(d(P)-1)$。
- **(H)** 9b、10a（已证）：$G_X$ 经 Heisenberg 平移与 $z$ 平移同构于 $G[b_0,\lambda]$，其中 $b_0$ 是 $X$ 处的星标号。这些变换都是 $K^4$ 的仿射变换。
- **(v10)** routeA_v10 平面集中定理，已由 notes/v10_audit.md 独立复核：对 $K^4$ 中任意无四边形直线族，$\sum_X m_X\le Cq^{5-1/1600}$。这是纯渐近陈述，复核指出需要 $\log_2q>2234$。
- **(11c)** $M(\mathcal K_q)\le\max_\alpha M(\mathcal F_\alpha)+O(q^{7/2})$（已复核）。

## 2. 主定理：局部到整体

**引理 2.1（共面 ⟺ 仿射，已证）。** 设 $T\subseteq K$，$|T|\ge2$。过 $X$ 的 $\mathcal F_\alpha$ 线中，斜率属于 $T$ 的那些落在同一个 2-平面内，当且仅当 $b_0|_T$ 是仿射函数。因此 $d(X)\ge2$ 时 $m_X=A(b_0|_{S_X})$。

*证明。* 经 (H) 的仿射变换把 $X$ 移到原点，提升后星线的方向为 $(1,s,b_0(s),0)$。这些方向张成的空间维数 $\le2$，当且仅当诸点 $(s,b_0(s))$ 共线。斜率互异，所以这条直线不竖直，即 $b_0|_T$ 是仿射的。仿射变换保持共面。$\square$

**定理 R（已证，以 v10 为输入）。** 对一切 $\alpha$、一切无四边形 $\mathcal L\subseteq\mathcal F_\alpha$ 与 $\varepsilon\in(0,1]$：
$$(q-1)\sum_Pd(P)(d(P)-1)\ \le\ \theta(\varepsilon,q)(q-1)^2q|\mathcal L|+\varepsilon^{-1}(q-1)^2\sum_Xm_X .$$
由此 $|\mathcal L|\le\big(\theta(\varepsilon,q)+\frac1q+\sqrt{C\varepsilon^{-1}q^{-1/1600}}\big)q^4$。

*证明。*
1. 由 (P6.1)、(H)，$U_X$ 对应 $V_{S_X}$ 中的一个独立集，且 $|S_X|=d(X)$。
2. 逐点估计 $|U_X|$：
   - 若 $m_X\le\varepsilon d(X)$：由引理 2.1，$A(b_0|_{S_X})\le\varepsilon|S_X|$，按 $\theta$ 的定义 $|U_X|\le\theta\,d(X)(q-1)^2$。
   - 否则：$|U_X|\le|V_{S_X}|=d(X)(q-1)^2<\varepsilon^{-1}m_X(q-1)^2$。
   - $d(X)\le1$ 时 $m_X=d(X)$，落入第二种情形。

   两种情形合起来：$|U_X|\le\theta\,d(X)(q-1)^2+\varepsilon^{-1}m_X(q-1)^2$。
3. 对 $X$ 求和，并用 $\sum_Xd(X)=q|\mathcal L|$，即得第一式。
4. 记 $|\mathcal L|=\delta q^4$。由 Cauchy–Schwarz，$\sum d(d-1)\ge\delta^2q^6-\delta q^5$；由 v10，$\sum m_X\le Cq^{5-1/1600}$。代入第一式，两边除以 $(q-1)q^6$，得
   $$\delta^2-\tfrac\delta q\le\theta\delta+C\varepsilon^{-1}q^{-1/1600},$$
   所以 $\delta\le\theta+\frac1q+\sqrt{C\varepsilon^{-1}q^{-1/1600}}$。$\square$

**推论 2.2（已证）。**
- LS 推出：对一切 $\alpha$ 一致地 $M(\mathcal F_\alpha)=o(q^4)$；再由 11c 得 $M(\mathcal K_q)=o(q^4)$。
- $\theta(\varepsilon,q)\le1-c$ 推出 $M(\mathcal F_\alpha)\le(1-c+o(1))q^4$，即第十二轮常数改进目标在 $\mathcal F_\alpha$ 上的版本。

**定理 R′（带星点见证，已证）。** 可以把 $\theta$ 换成更小的 $\theta_2$。做法是在局部构型中另外记下每个星点 $P=(s,u)$ 处选中的第二斜率集 $M_P$，并要求"不平面集中"同时满足两条：
- $A(b_0|_S)\le\varepsilon|S|$；
- $\sum_PA_P\le\varepsilon|U|$，其中 $A_P$ 是 $P$ 的星在 $\{s\}\cup M_P$ 上的仿射吻合数。

结论仍成立，只是误差项多出一项
$$\varepsilon^{-1}\sum_X\sum_{P\in\mathrm{star}_{\mathcal L}(X)}m_P=\varepsilon^{-1}(q-1)\sum_Pd(P)m_P\le\varepsilon^{-1}q^2\sum_Pm_P,$$
它仍由 v10 控制。证明与定理 R 相同：$P$ 处平面集中的部分满足 $\sum_P(d(P)-1)\le\varepsilon^{-1}\sum_Pm_P$。

**这正是协调者要求的逆定理（陈述）。**
- 需要的逆定理是 **LS**（或更弱的 LS2）。它是单基点上的命题，对第二线标号一致成立，结论是"$X$ 的 $\mathcal L$-星，或其星点的星，在正比例上平面集中"。
- 结构类不必包含有理函数或 Heisenberg 陪集上的分段函数，因为 v10 不要求各点的平面来自同一个整体对象。$\alpha_0=-ab+b^3/e$ 的空基点星是平坦的，$-ab$ 的空片星也是平坦的，两者都自动落入 v10 项。

## 3. 协调者的加权方案：核对与第 (ii) 步

### 3.1 鲁棒性（已证）

设 $\alpha$ 与 $\beta$ 在 $r$ 个 Wenger 参数上不同。

- **$M$ 的差。** 删去这些参数上至多 $qr$ 条提升线后，剩下的线同时属于两族，所以 $|M(\mathcal F_\alpha)-M(\mathcal F_\beta)|\le qr$。
- **$\mathrm{CL}$ 的差。** 改动一个参数 $\tau$ 时，受影响的顶点有两类：
  - $\tau$ 作为星线时：涉及 $q$ 个 Wenger 基点，每个基点 $(q-1)^2$ 个顶点；
  - $\tau$ 作为第二线时：涉及 $q(q-1)^2$ 个 Wenger 基点，每个基点 1 个顶点。

  改动一个顶点的标号，独立数至多变化 1。所以 $|\Delta\mathrm{CL}|\le q^{-3}\cdot2q(q-1)^2\,r<2r$。
- **加权一致。** 若 $\sum_{\alpha(\tau)=\beta(\tau)}w(\tau)\ge cq^3$，则 $\mathcal L\cap\mathcal F_\beta$ 无四边形，且至少有 $cq^4$ 条线。

### 3.2 加权富集度在时刻片上均分

**引理 T（已证）。** 对任意 $\mathcal L\subseteq\mathcal F_\alpha$ 与任意时刻 $t$：
$$\sum_{x(X)=t}|U_X|=\sum_{x(P)\ne t}d(P)(d(P)-1)\ \ge\ \sum_Pd(P)(d(P)-1)-(q-1)|\mathcal L| .$$

*证明。* 每条 $\mathcal L$ 线在时刻 $t$ 恰有一点 $X$，它对 $|U_X|$ 的贡献是 $\sum_{P\in\ell,\,x(P)\ne t}(d(P)-1)$。对所有线求和即得等式。由于 $d\le q$，且每条线在片 $t$ 中恰有一点，所以 $\sum_{x(P)=t}d(d-1)\le(q-1)\sum_{x(P)=t}d(P)=(q-1)|\mathcal L|$。$\square$

$|\mathcal L|=\delta q^4$ 时，每片所得份额与平均份额的相对差至多 $1/(\delta q)$。所以 $-ab$ 型"一片好点"在加权版本中只占 $O(1/q)$ 的质量，协调者第 (ii) 步所需的"各方向都有权重"自动成立。

### 3.3 星曲线族

基点 $(x_0,y_0,w_0)$ 的星在参数空间 $K^3$ 中是一条仿射直线，方向为 $v(x_0)=(1,-x_0,x_0^2)$。这些方向都在一条二次曲线上。每个参数点 $\tau$ 恰好在 $q$ 条星线上，每个方向一条（已证，可直接由 11a §5.1 得到）。

这组星线与参数点的关联矩阵就是 Wenger 关联矩阵。数值上（`star_family_spectrum.py`），$q=5,7$ 时奇异值的平方为 $q^2,2q,q,0$，所以混合性很好（$\sigma_2/\sigma_1=\sqrt{2/q}$）。

精确的刚性结果已有：11a 定理 5.1 表明，若在 5 个方向上处处平坦，则 $\alpha\in\mathrm{span}\{1,a,b,e,b^2-ae\}$。

本稿**没有证明**低一致度的鲁棒版本，原因有二：
- 只有 $q$ 个二次曲线方向时，现成的 Raz–Safra / Arora–Sudan 论证不能直接套用（猜测）。
- 更重要的是，这一步**不需要**：由 §3.1 第 3 条和定理 R，v10 直接处理"多数点的星平面集中"，不要求整体一致。

**给路线 B 的接口。**
- 若仍走协调者原来的链（加权一致 ⟹ 多项式 $\beta$ ⟹ P2），路线 B 需要对次数 $\le D$ 的全体 $\beta$ **一致**地证出 $M(\mathcal F_\beta)=o(q^4)$。对 $o(q^3)$ 个参数的扰动，鲁棒性由 §3.1 自动得到。
- 在定理 R 的链上，路线 B 的工具更适合用来证明 LS 的代数子情形，例如 §4.2 的曲线计数。

## 4. 局部稳定性 LS 的现状

### 4.1 必要的下界（已证）

$\theta$ 只能用仿射吻合度来控制，不能再强。10a 命题 3.2 给出
$$\max_\lambda\alpha\big(G[b_0,\lambda]|_{V_S}\big)\ge A(b_0|_S)(q-1)^2 .$$

另外，对非仿射的 $b_0$，Lovász $\vartheta$ 和 LP 都等于 $|V|$（10a，数值）。所以 LS 不可能用谱、SDP 或 LP 证明，必须用到域的算术结构。

### 4.2 二次星：上边缘化归

**引理 4.2（已证）。** 设 $b_0(s)=s^2$（经 $b_0\mapsto b_0+$仿射函数，这等价于任意非退化二次星）。取 $\lambda(u,r,s)=2s/u+t_{u,r}$。则：
- 团边从不保留；
- 匹配 $C_{u,r}\leftrightarrow C_{u',r'}$ 要么整条保留，要么整条不保留；整条保留当且仅当 $t_{u,r}-t_{u',r'}=\delta\,(1/u+1/u')$。

*证明。*
- 团内 $u$ 相同、$s$ 互异，所以 $2s/u$ 互异，团边不保留。
- 匹配边右边：$b_0(s+\delta)-b_0(s)=\delta(2s+\delta)$，再由 $\gamma\delta=1/u-1/u'$，右边等于 $(1/u-1/u')(2s+\delta)$。
- 左边：$\lambda_v-\lambda_{v'}=2s(1/u-1/u')-2\delta/u'+t-t'$。
- 两边的 $s$ 项相消，剩下 $t-t'=\delta(1/u-1/u')+2\delta/u'=\delta(1/u+1/u')$。$\square$

作为对照，仿射星 $b_0=\beta s$ 时取 $\lambda=ks+\beta/u+t$，保留当且仅当 $t-t'=k\delta$。由于没有三角形，$\delta\ne0$，所以 $t\equiv0$ 就给出满标号（10a 定理 1）。

二次星与仿射星的唯一差别在于：$\delta(1/u+1/u')$ 在 $u'=-u$ 时为 0，所以 $t\equiv0$ 恰好在这些团对上失败。于是满标号问题化为团图 $H$ 上的一个问题：$H$ 有 $(q-1)^2$ 个顶点，度约为 $q^2$，要做带平移 $c(e)=\delta(1/u+1/u')$ 的 $q$ 色 DP 染色。

**命题 4.3（已证，计算证书；`verify_full_K4.py`、`rational_alpha_check.py`）。**
- **$q=11$：** $t=r/u^2$ 满足引理 4.2 的条件。对应的整体斜率场为
  $$\alpha=a^2-2(b^2/e)^2\quad(be\ne0),\qquad\text{其余取 }a^2 .$$
  在 $K^4$ 中，过原点各提升点没有四边形。原点的星 $s^2$ 没有三线共面，110 个星点 $P$ 的星也都没有三线共面。
- **$q=7$：** $\alpha=a^2-(1+\kappa)(b^2/e)^2$ 在 $\kappa\in\{2,3,5\}$ 时原点为空。$q=7$ 的另一个 CP-SAT 解（`fullsol_q7_P_sq.npy`）在 42 个星点上也都是弧。
- 这些结果都在 11a 的独立 $K^4$ 代码中核对过。

由此得到：
- 11a 猜测 5.3 的第一句在 $q=7,11$ 为假（$q=5$ 时已知为假）；
- $\theta(2/q,q)=\theta_2(2/q,q)=1$ 对 $q\in\{5,7,11\}$ 成立；
- 第二线标号的推导：$B=s^2-r\lambda$ 在 $r=(s-m)u$ 下与 $u$ 无关，所以得到闭式的 $\alpha$。

**命题 4.4（候选证明）。** 取 $t=\kappa r/u^2$ 且 $\kappa=1$，则 $q$ 充分大时条件必然失败。

*证明要点。*
1. 条件关于 $(r,r')$ 和 $(\mu,\mu')=(1/u,1/u')$ 双齐次，可令 $r'=\mu'=1$。
2. 等号化为 $\mu^2r^2-P(\mu)r+\mu=0$，其中 $P=2\mu^3-\mu^2-\mu+2=(\mu+1)(2\mu^2-3\mu+2)$。
3. 判别式 $P^2-4\mu^3$ 在 $\bar K$ 上不是常数倍平方。否则 $(P-Q)(P+Q)=4\mu^3$ 会迫使 $P$ 至多两项，而 $P$ 有四项。
4. 由超椭圆曲线的 Weil 界，解数为 $q-O(\sqrt q)$；而排除集（$r\in\{0,1\}$、$\mu\in\{0,1\}$、$r=\mu$）只含 $O(1)$ 个点。

尚未逐一核对 $p$ 整除系数时的小特征例外。数值上：$t=\kappa u^ir$（$i\in[-2,2]$）只在 $q=7,11$ 有解，$q=13,17,19$ 无解（`sq_formula_scan.py`）；$\kappa=1$ 在 $q=13$ 的 $K^4$ 直接计数为 3744 个碰撞。

**猜测 4.5。** 当 $q\ge q_0$ 时，二次星（以及一切 $A(b_0)\le\varepsilon q$ 的 $b_0$）没有满标号；更强的 LS 也成立。
- 支持的证据只有两条：上述机制在大 $q$ 时失效（命题 4.4）；一阶矩启发（随机标号下每对团冲突的概率约为 $1/q$，团对数约为 $q^4$）。
- 反面：$q\le11$ 全部失败，而且没有任何 $q\ge13$ 的精确数据。CP-SAT 在 $q=13,17$ 上限时 280 秒，结果为 UNKNOWN（数值，无结论）。

### 4.3 平面型标号（已证 + 数值）

**引理 4.6（已证）。** 在星点 $P=(s,u)$ 处，把全部第二线放进 2-平面
$$\Pi_{s,u}=\mathrm{span}\big((1,s,b_0(s),0),(0,1,\zeta,-u)\big),$$
并令 $Z(s,\mu)=\zeta\mu$。则对 $s\ne s'$，$\Pi_{s,u}\cap\Pi_{s',u'}=\{O\}$ 当且仅当
$$Z(s',\mu')-Z(s,\mu)\ne\beta_{ss'}(\mu'-\mu),$$
其中 $\beta_{ss'}$ 是 $b_0$ 在 $s,s'$ 两点间的弦斜率。满足这个条件的星点集给出一个大小为 $(q-1)\cdot\#$ 的独立集。

*证明。* 四个向量组成的行列式化为 $(s'-s)\big[\beta(u-u')+\zeta u'-\zeta'u\big]$，除以 $uu'$ 即得。远端集落在 $\Pi\setminus\ell_s$ 中，而两个平面只交于 $O$，所以远端集互不相交。$\square$

这类独立集在每个 $P$ 处都是平面集中的，所以由定理 R′ 归入 v10 项。

数值（`plane_type.py`）：$b_0\in\{s^2,s^3,\text{随机}\}$ 时，$q=5$ 得到 $0.80$–$0.85|V|$（精确），$q=7$ 得到 $0.69$–$0.76|V|$（100 秒求得的下界）。

### 4.4 启发式下界不可信（数值）

| 情形 | 启发式下界 | 真值 |
|---|---|---|
| $q=7$，$b_0=s^2$，CP-SAT 60 秒 | 216 | 252（满标号存在） |
| $q=11$，$b_0=s^2$，CP-SAT 120 秒 | 679（$0.62|V|$） | 1100（$=|V|$） |
| $q=11$，$b_0=0$（校准），CP-SAT 120 秒 | 1097 | 1100 |

所以 10a 表 1 中"非仿射 $b_0$ 约为 $6$–$7.6(q-1)^2$"的退火数字，不能作为猜测 3.3 的证据。

## 5. 目标 2：耦合对图的重线引理

**引理 5.1（已证）。** 设 $t,\theta\in(0,1)$。令 $\mathrm{Good}_t=\{X:\alpha(G_X)>t|V|\}$，$H_\theta$ 为满足 $|A\cap\mathrm{Good}_t|\ge\theta(q-1)$ 的线 $A$ 的集合。则
$$\alpha(\mathcal G_\alpha)\le\frac{t\,q^5(q-1)}{1-\theta}+q(q-1)|H_\theta| .$$

*证明。* 设 $S$ 是独立集。每个 $(A,B)\in S$ 在 $A\setminus P$ 的 $q-1$ 个基点上出现，限制到每个基点上仍是独立的。在不属于 $\mathrm{Good}_t$ 的基点上至多有 $t|V|$ 个，所以
$$\sum_{(A,B)\in S}\big(q-1-|A\cap\mathrm{Good}_t|\big)\le t|V|q^4 .$$
- $A\notin H_\theta$ 的对数至多 $t|V|q^4/\big((1-\theta)(q-1)\big)$；
- $A\in H_\theta$ 的对数至多 $q(q-1)|H_\theta|$。$\square$

推论：若 $\alpha(\mathcal G)\ge\varepsilon q^6$，取 $t=\varepsilon/4$、$\theta=1/2$，得 $|H_{1/2}|\ge\frac\varepsilon2q^4$。所以目标 2 只需排除"好点沿线稠密"，比目标 1 弱。$-ab$ 的好点每条线上恰好 1 个，所以 $H=\varnothing$。

## 6. 四个障碍如何避开

1. **单基点、对标号一致。** LS 正是单基点、对第二线标号一致的命题，但它的结论是"独立集小，**或者**星平面集中"。10a 中 $\mathrm{LL}(q)=|V|$ 的例子是平面集中的（$b_0$ 仿射），所以满足这个结论。跨基点的耦合全部由 v10 承担：v10 通过同一个无四边形族 $\mathcal L$ 把所有点联系起来。

   但命题 4.3 表明，"小或平面集中"本身在 $q\le11$ 也失败，所以 LS 必须利用 $q$ 大。
2. **$-ab$。** 定理 R 用的是按 $\mathcal L$ 加权的富集度，平坦的空基点进入 v10 项。引理 T 说明一片不能承载正比例的质量。
3. **超饱和。** 本稿未使用。
4. **Moore 区。** 本稿未使用范数或谱。v10 是多项式方法；§4.1 说明 LS 也必须用域结构。

## 7. 数值与核验记录

| 段 | 内容 | 脚本 → 输出 |
|---|---|---|
| K1 | 局部模型与 11a 的 $K^4$ 构造对比：$q=5,7,9$，5 类 $\alpha$，逐边对称差为 0 | `check_local_vs_K4.py` → `K1_local_vs_K4.txt` |
| E1 | $q=5$：$s^2$ 满标号与双层弧满标号均存在（精确） | `ls2_test.py` → `LS2_q5.txt` |
| E2 | $q=7$：双层弧满标号存在（13 秒）；只加 $X$ 约束时 280 秒为 UNKNOWN，这是求解器弱，不代表不可行 | `ls2_test.py` → `LS2_q7.txt`、`fullsol_q7_P_sq.npy` |
| E3 | $q=7$ 的解在 $K^4$ 中复核：0 个四边形，$X$ 与 42 个星点的星全为弧 | `verify_full_K4.py` → `verify_full_q7.txt` |
| E4 | $q=11$：$t=r/u^2$ 满标号，$K^4$ 复核同上（110 个星点） | `verify_full_q11.txt` |
| E5 | 闭式 $a^2-(1+\kappa)(b^2/e)^2$ 在 $q=7,11,13$ 的原点碰撞数 | `rational_alpha_check.py` → `rational_alpha_check.txt` |
| E6 | $t=\kappa u^ir$ 扫描，$q\le19$ | `sq_formula_scan.py` → `sq_formula_scan.txt` |
| E7 | 一般 $t$ 与 $t=A(u)r+C(u)$ 的 CP-SAT：$q=7,11$ 有解，$q=13,17$ 为 UNKNOWN | `sq_translation.py` → `sq_translation_*.txt` |
| E8 | 启发式 $\mathrm{LL}$ 下界（§4.4） | `ll_quick.py` → `LL_scan_q11.txt` |
| E9 | 平面型独立集 | `plane_type.py` → `plane_type_q5_7.txt` |
| E10 | 星曲线族的关联谱 | `star_family_spectrum.py` → `star_family_spectrum.txt` |

优先复核以下四处：
- 定理 R 第 2 步的分情形，以及引理 2.1 的 $m_X=A(b_0|_{S_X})$；
- 引理 4.2 中 $s$ 项的相消；
- 引理 4.6 的行列式；
- 命题 4.4 中判别式非平方的论证。

## 8. 下一步

1. **证明 LS 的二次情形（渐近）。** 由引理 4.2，团上常值的标号化为团图 $H$ 上带代数平移 $c(e)=\delta(1/u+1/u')$ 的 DP 问题，变量从 $q^3$ 个降到 $q^2$ 个。目标分两步：
   - 证明 $q\ge q_0$ 时不存在 $\eta$-稠密的可染子集。这是曲线计数问题，路线 B 的工具适用。
   - 再处理一般的 $\lambda$，即在团内加入非常值部分。
2. **一般 $b_0$。** 寻找引理 4.2 的推广：当 $b_0$ 与某个次数 $d$ 的多项式在正比例的点上吻合时，余循环能化为怎样的团层余循环。还要判断非多项式的 $b_0$ 是否总会产生 $\Omega(q)$ 次独立冲突。
3. **常数改进。** 只需证明 $\theta(\varepsilon,q)\le1-c$（推论 2.2），这比 LS 弱得多，可以与第十二轮对接。
4. **曲线低次检验 (ii) 不必做。** 若协调者仍需要把它作为一个独立结果，高一致度版本可以由张量积码的鲁棒可测性加上二次曲线五点刚性得到；本稿没有做。

## 给协调者的说明

- 遵守了新的算力规定：精确计算或计算证书只用于 $q\le7$，另外加上 $q=11$ 的一个显式例子；该例子已在 $K^4$ 中核对，可以直接验证。所有 CP-SAT 运行限时约 5 分钟。$q\ge13$ 的结果只有区间或 UNKNOWN，没有据此下任何结论。
- 没有修改任何已有文件，也没有 git commit。
