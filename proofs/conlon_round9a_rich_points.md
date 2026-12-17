# Conlon 第九轮 A · 单份 Wenger 中的线性富点：$M_\varepsilon(q)=\Theta_\varepsilon(q^3)$

2026-12-16。目标仍是 $\mathbb F_q^4$ 中无直线四边形的线族为 $o(q^4)$。本稿只处理[第八轮](conlon_round8_wenger3d_test.md) §4.1 留下的一步：单份三维 Wenger 中线性富点的贡献 $M_\varepsilon(q)$。标记：**已证**（本稿给出完整证明，待独立复核）、**候选证明**（论证完整但有一步只做了数值核对或依赖未复核的引用）、**数值**（小域精确计算或搜索，不作渐近依据）、**猜测**。$K=\mathbb F_q$，$q$ 奇。记号沿用 round8 §1、§4.1 与 [round7](conlon_round7_random_side.md) §9.1。脚本 `experiments/round9a_*`，输出 [2026-12-16-round9a.txt](../notes/checks/2026-12-16-round9a.txt)。

## 0. 结论

1. **精确目标（已证，§1）。** $M_\varepsilon(q)$ 是单份 2+2 无四边形染色中 $\sum_{X:\min(d_R,d_B)\ge\varepsilon q}d_Rd_B$ 的上确界。round8 命题 4.1 的归约复核无误：接触超平面 $\mathcal K_q$ 上截断和的同份部分 $\le\varepsilon K_0q^6+q^2M_\varepsilon(q)$。由 $\varepsilon^2q^2|S_\varepsilon|\le\sum_{S_\varepsilon}d_Rd_B\le\frac14q^2|S_\varepsilon|$，$M_\varepsilon=o(q^4)$ 等价于富点数 $|S_\varepsilon|=o(q^2)$。
2. **主定理：富点数 $O(q/\varepsilon^3)$（已证，§3 定理 3.2）。** 单份 Wenger 的任何 2+2 无四边形染色中，若 $q\ge1+\varepsilon^{-2}$，$0<\varepsilon\le\frac12$，则
 $$|S_\varepsilon|\le 12\,q/\varepsilon^3,\qquad M_\varepsilon(q)\le 18\,q^3/\varepsilon^2 .$$
 线上星构造给出 $q$ 个富点、$\sum d_Rd_B\approx q^3/4$，所以对固定 $\varepsilon<\frac12$，$M_\varepsilon(q)=\Theta_\varepsilon(q^3)$。这比目标 $o(q^4)$ 强一个整次幂。
3. **同份部分（已证，推论 3.4）。** 对 $q\ge\max(300,K_0^2)$，接触超平面 $\mathcal K_q$ 上截断和的同份部分 $\le5K_0^{2/3}q^{17/3}$。
4. **证明的关键（已证，§2）。** 一份中的线以 $(a,b,e)$ 为坐标构成群 $(K^3,+)$，两线相交当且仅当差落在锥 $Q=\{\alpha\gamma=\beta^2,\ \alpha\ne0\}$ 上。相交图是 Cayley 图 $\mathrm{Cay}(K^3,Q)$，度 $q(q-1)$，非平凡特征值恰为 $\pm q$ 与 $0$（Gauss 和）。证明把富点放在两步路的**端点**上：富点的红旗与蓝旗共 $\gtrsim\varepsilon^2q^2|S|^2$ 对，谱界迫使其中 $\approx\varepsilon^2q|S|^2$ 对相交，而 round8 引理 2.1 规定每个端点对至多一条混色两步路，只有 $|S|^2/2$ 个名额。富点在一条着色线上聚集的退化情形，再用一次同一鸽笼处理（引理 3.1）。
5. **$w$ 不变情形（已证，§4）。** 这时只剩平面零面积四边形，平移结构直接给出：两个不同平面点之间的平面混色两步路 $\le q-1$，故 $q\ge3.5/\varepsilon^2$ 时至多一个富平面点，富点 $\le q$ 个。一般情形里每个提升只看到一个平移，§3 用 Cayley 图的谱代替了"对全部平移取平均"。
6. **只用到成对型一半（已证，注 3.5）。** 只禁 RRBB 时每个端点对至多两条混色路，定理 3.2 的常数加倍后仍成立。所以 [红队 A4](redteam_round8b_three_var_alpha_and_k5_probe.md) 指出的"必须用 RBRB"全部落在跨份部分。A4 本身每份 $d^c_R=1$，没有富点，同份部分只有 $q^4(q-1)$。
7. **与 [round7_route1_3d](round7_route1_3d_2plus2_and_5d_contact.md) 定理 1 的关系（已证，§5）。** 其平面引理 1.1(1) 正确。【数值 V7：$q=5,7$ 穷举 1656 与 63168 个构型，0 例外】但在一份 Wenger 中任何平面都不含三角形，其定理 1(b) 退化为端点鸽笼 $I_{RB}\lesssim\frac12q^4$，正好卡在临界量级。损失的位置是：鸽笼把富点放在两步路的**中心**，与全部 $\binom{q^3}2$ 个端点对比较。本稿把富点放在**端点**，比较对象只有 $\binom{|S|}2$ 个，节省来自 $\mathrm{Cay}(K^3,Q)$ 的谱隙。
8. **数值（§6）。** $q=5,\dots,13$ 共 107 个 2+2 自由搜索解。门槛 $\theta\ge3$（线性富）时，最好富点数恰为 $q$，就是线上星或纤维星，从未被超过。常数门槛 $\theta=2$ 时最多 $4q$，这不是线性富。没有出现接近 $q^2$ 的计数。所有解上，定理 3.2 证明中的每个不等式都逐项核对成立。但在这些 $q$ 上定理本身是空的，数值只是旁证。
9. **判决与下一步（§7）。** 目标问题**已解决**，方向是"存活"。$\mathcal K_q$ 剩下的是跨份部分。端点谱计数在四维宿主上失效：$\mathcal F_\alpha$ 与跨份结构的相交密度是 $1/q^2$ 而不是 $1/q$，主项与鸽笼同阶。下一步建议见 §7。

## 1. 精确目标与归约复核

### 1.1 定义

一份 Wenger：点 $(x,y,w)\in K^3$，线 $W(a,b,e)=\{(x,ax+b,bx+e)\}$。$(\mathcal R,\mathcal B)$ 为两组不交的线（允许不染色的线）。2+2 无四边形：不存在四条互异线循环交于四个互异点、且恰两红两蓝（成对型 RRBB 与交替型 RBRB 都禁）。对 $0<\varepsilon\le\frac12$ 记
$$S_\varepsilon=\{X:\ \min(d_R(X),d_B(X))\ge\varepsilon q\},\qquad M_\varepsilon(q)=\sup_{(\mathcal R,\mathcal B)}\sum_{X\in S_\varepsilon}d_R(X)d_B(X),$$
上确界取遍单份的 2+2 无四边形染色。这与 round8 命题 4.1 的定义相同。

### 1.2 归约（已证，复核 round8 命题 4.1）

设 $(\mathcal R,\mathcal B)\subseteq\mathcal K_q$ 2+2 无四边形，$K_0\ge1$。$\mathcal K_q$ 按 $(c,d)$ 分成 $q^2$ 份，每点恰在 $q$ 份中（每个 $c$ 一份），$d^c_R,d^c_B$ 为点在第 $c$ 份中的色度。截断和
$$\sum_{X:\,d(X)\le K_0q}d_Rd_B=\sum_X\sum_cd^c_Rd^c_B+\sum_X\sum_{c\ne c'}d^c_Rd^{c'}_B .$$
**命题 1.1。** 同份部分 $\le\varepsilon K_0q^6+q^2M_\varepsilon(q)$，对任意 $\varepsilon=\varepsilon(q)\in(0,\frac12]$。

*证明。* 限制到一份仍是 2+2 无四边形的（份内四边形就是 $K^4$ 中的四边形）。$\min(d^c_R,d^c_B)<\varepsilon q$ 的项满足 $d^c_Rd^c_B\le\varepsilon q(d^c_R+d^c_B)$，对 $c$ 求和 $\le\varepsilon q\,d(X)\le\varepsilon K_0q^2$，再乘 $q^4$ 个点。其余项都是某一份的富点项，每份 $\le M_\varepsilon(q)$，共 $q^2$ 份。这里截断只用来控制非富项；富项直接放大到整份的上确界，因为各项非负。$\square$

我逐步核对了 round8 的原证明，没有发现问题。它对随 $q$ 变化的 $\varepsilon$ 也成立，推论 3.4 要用到这一点。

**等价形式（已证）。** $\varepsilon^2q^2|S_\varepsilon|\le\sum_{S_\varepsilon}d_Rd_B\le\frac14q^2|S_\varepsilon|$。所以对固定 $\varepsilon$，$M_\varepsilon=o(q^4)$ 当且仅当 2+2 染色中 $|S_\varepsilon|=o(q^2)$ 一致成立。round8 §7 提出的中间命题"富点数 $O_\varepsilon(q^{2-c})$"就是这个。

**它在整体中的位置。** round7 §9.1 命题 9.1：若 $K^4$ 全体直线上 $\iota^{2+2}_{K_0}=o(q^6)$，则猜想成立。$\mathcal K_q$ 是 $K\asymp q$ 带中的检验宿主。本稿解决的是 $\mathcal K_q$ 截断和的同份部分，跨份部分与一般宿主不在本稿范围内（斜率场 $\mathcal F_\alpha$ 由 round9b 处理）。

## 2. 工具

### 2.1 Cayley 结构（已证）

**引理 2.1。** 把线 $W(a,b,e)$ 记作 $(a,b,e)\in K^3$。两条不同的线相交当且仅当它们的差属于
$$Q=\{(\alpha,\beta,\gamma)\in K^3:\ \alpha\ne0,\ \alpha\gamma=\beta^2\},\qquad |Q|=q(q-1).$$
*证明。* 由 $ax+b=a'x+b'$、$bx+e=b'x+e'$ 消去 $x$（round8 §1.1）：$a\ne a'$ 时相交当且仅当 $(e-e')(a-a')=(b-b')^2$；$a=a'$ 时只有 $b=b'$、$e=e'$ 才相交，即同一条线。$Q=-Q$。$\square$【数值 V1：$q=3,5,7$ 全部线对，与实际相交 0 处不一致，度数恒为 $q(q-1)$】

所以相交图是 $\mathrm{Cay}(K^3,Q)$，点度 $q$ 的几何对应于 Cayley 图度 $q(q-1)$。

### 2.2 谱（已证）

**引理 2.2。** 设 $\psi$ 为 $K$ 的非平凡加法特征，$\eta$ 为二次特征，$G=\sum_x\psi(x^2)$，$|G|^2=q$。对 $\xi\in K^3$ 令 $\widehat{1_Q}(\xi)=\sum_{v\in Q}\psi(\xi\cdot v)$，则
- $\xi=0$：$q(q-1)$；
- $\xi_3=\xi_2=0\ne\xi_1$：$-q$；
- $\xi_3=0\ne\xi_2$：$0$；
- $\xi_3\ne0$：令 $\lambda=\xi_1-\xi_2^2/(4\xi_3)$。$\lambda=0$ 时为 $0$，否则为 $\eta(\xi_3\lambda)G^2=\pm q$。

因此对任意实函数 $f,g:K^3\to\mathbb R$，
$$\Big|\sum_{\ell,m}f(\ell)g(m)1_Q(\ell-m)-\frac{q-1}{q^2}\Big(\sum f\Big)\Big(\sum g\Big)\Big|\le q\,\|f\|_2\|g\|_2 . \tag{2.1}$$

*证明。* $\xi_3=0$ 的情形直接求和。$\xi_3\ne0$ 时，对固定 $\alpha\ne0$，$\sum_\beta\psi(\xi_2\beta+\xi_3\beta^2/\alpha)=\eta(\xi_3/\alpha)\psi(-\xi_2^2\alpha/(4\xi_3))G$（配方）。于是 $\widehat{1_Q}(\xi)=\eta(\xi_3)G\sum_{\alpha\ne0}\eta(\alpha)\psi(\lambda\alpha)$，最后一个和在 $\lambda\ne0$ 时为 $\eta(\lambda)G$，$\lambda=0$ 时为 $0$。(2.1)：$\sum f(\ell)g(m)1_Q(\ell-m)=q^{-3}\sum_\xi\widehat{1_Q}(\xi)\widehat f(\xi)\overline{\widehat g(\xi)}$，$\xi=0$ 项是主项。其余项用 $|\widehat{1_Q}|\le q$、Cauchy–Schwarz 与 Parseval $\sum_\xi|\widehat f|^2=q^3\|f\|_2^2$。$\square$

【数值 V2：$q=3,5,7,9,11,13$ 相交图邻接矩阵的全部特征值恰为 $\{q(q-1)^1,\ q,\ 0,\ -q\}$，重数与上式一致（例如 $q=13$：$-13^{948},0^{312},13^{936},156^1$）】

这只是 $W(q)$ 广义四边形对偶的线图谱的仿射版本。它在 §5 中是区分本稿与一般三维论证的那一点。

### 2.3 端点鸽笼（已证）

**引理 2.3（即 round8 引理 2.1，本稿重新证明）。** 一份 Wenger 无三角形。2+2 无四边形染色中，每个无序点对 $\{X,Z\}$ 至多有一条混色两步路（一红一蓝两条线经过一个中间点 $Y\notin\{X,Z\}$）。

*证明。* 无三角形：三条两两交于不同点的线共面，该平面含过某顶点的两条族线，故为该点的接触平面，而接触平面只含过该点的族线，矛盾（round8 §1.1）。设 $X\!-\!Y\!-\!Z$、$X\!-\!Y'\!-\!Z$ 为两条不同的混色路，则 $Y\ne Y'$。若 $XY=XY'$，则 $Z\notin XY$（否则 $YZ=XY$），于是 $XY$、$YZ$、$Y'Z$ 是三条互异的线，两两交于互异的 $Y,Y',Z$，构成三角形，矛盾。$XY=Y'Z$ 时 $X,Y,Y',Z$ 共线，同样矛盾。所以四线 $XY,YZ,ZY',Y'X$ 互异，四点互异，颜色两红两蓝，是 2+2 四边形。$\square$

两条同型混色路（都是 $X$ 处红、$Z$ 处蓝）构成 RBBR，即成对型。两条异型混色路构成交替型。所以只禁成对型时每对至多两条（每型一条）。

## 3. 主定理

固定一个 2+2 无四边形染色，$S=S_\varepsilon$。对线 $\ell$ 令
$$f_R(\ell)=|\ell\cap S|\cdot1[\ell\in\mathcal R],\qquad f_B(\ell)=|\ell\cap S|\cdot1[\ell\in\mathcal B].$$
则 $F_R:=\sum f_R=\sum_{X\in S}d_R(X)\ge\varepsilon q|S|$，$F_B$ 同理。

### 3.1 富点不在着色线上聚集（已证）

**引理 3.1。** 记 $n_R(Y)=\#\{X\in S\setminus\{Y\}:\ X,Y\text{ 在同一条红线上}\}$。则
$$\sum_{\ell\in\mathcal R}|\ell\cap S|(|\ell\cap S|-1)=\sum_{Y\in S}n_R(Y)\le\frac{|S|\,q^2}{\varepsilon(q-1)},$$
蓝色同理。从而
$$\Lambda:=\|f_R\|_2^2+\|f_B\|_2^2\le q|S|\Big(1+\frac{2q}{\varepsilon(q-1)}\Big).$$

*证明。* 第一个等式是按有序点对计数。考虑三元组 $(X,Y,Z)$：$Y\in S$，$X\in S\setminus\{Y\}$ 与 $Y$ 在一条红线 $\ell$ 上，$Z\ne Y$ 在过 $Y$ 的某条蓝线 $m$ 上。共 $\sum_{Y\in S}n_R(Y)\,d_B(Y)(q-1)$ 个。$X\ne Z$，否则 $\ell,m$ 有两个公共点。$X\!-\!Y\!-\!Z$ 是端点对 $\{X,Z\}$ 的一条混色两步路，红端 $X\in S$。不同三元组给出不同的路，由引理 2.3，每个无序对至多出现一次。含 $S$ 中一点的无序对不超过 $|S|q^3$ 个。又 $d_B(Y)\ge\varepsilon q$，故 $\sum_{Y\in S}n_R(Y)\le|S|q^3/(\varepsilon q(q-1))$。最后 $\|f_R\|^2=\sum_{\ell\in\mathcal R}|\ell\cap S|+\sum_{\ell\in\mathcal R}|\ell\cap S|(|\ell\cap S|-1)=\sum_{X\in S}d_R(X)+\sum_{Y\in S}n_R(Y)$，再用 $d_R+d_B\le q$。$\square$

【数值 V5：恒等式 $\|f_R\|^2=\sum_Sd_R+\sum_Sn_R$ 与 $\sum_{Y\in S}n_R(Y)d_B(Y)(q-1)\le|S|q^3$ 在全部搜索解上成立】

### 3.2 定理（已证）

**定理 3.2。** 设 $q$ 奇，$0<\varepsilon\le\frac12$，$\varepsilon^2(q-1)>\frac12$。单份 Wenger 的任何 2+2 无四边形染色满足
$$|S_\varepsilon|\le\frac{3q^2\big(1+2q/(\varepsilon(q-1))\big)}{2\varepsilon^2(q-1)-1}.$$
特别地，$q\ge1+\varepsilon^{-2}$ 时 $|S_\varepsilon|\le12\,q/\varepsilon^3$。

*证明。* 令
$$T=\sum_{\ell,m}f_R(\ell)f_B(m)1_Q(\ell-m)=\#\{(X,\ell,Z,m):\ \ell\in\mathcal R,\ m\in\mathcal B,\ X\in\ell\cap S,\ Z\in m\cap S,\ \ell\cap m=\{Y\}\}.$$

*下界。* 由 (2.1) 与 $\|f_R\|\|f_B\|\le\Lambda/2$：
$$T\ge\frac{q-1}{q^2}F_RF_B-\frac q2\Lambda\ge\varepsilon^2(q-1)|S|^2-\frac q2\Lambda .$$

*上界。* 按 $Y$ 的位置分三类。
- (a) $Y\ne X$ 且 $Y\ne Z$：$X\!-\!Y\!-\!Z$ 是混色两步路，且 $X\ne Z$。由引理 2.3，这类 $\le\binom{|S|}2$。
- (b) $Y=X$：$m$ 是过 $X$ 的蓝线，$Z\in m\cap S$。这类 $\le\sum_{X\in S}d_R(X)\sum_{m\in\mathcal B,\,m\ni X}|m\cap S|\le q\|f_B\|^2$。
- (c) $Y=Z$：同理 $\le q\|f_R\|^2$。

所以 $T\le\frac12|S|^2+q\Lambda$。与下界合并：$(\varepsilon^2(q-1)-\frac12)|S|^2\le\frac32q\Lambda$，代入引理 3.1 即得第一式。

若 $q-1\ge\varepsilon^{-2}$，则分母 $\ge\varepsilon^2(q-1)$，$q/(q-1)\le1+\varepsilon^2\le\frac54$，$1+\frac{5}{2\varepsilon}\le\frac3\varepsilon$，故 $|S_\varepsilon|\le3q\cdot\frac54\cdot\frac3\varepsilon\cdot\varepsilon^{-2}=\frac{45}4q/\varepsilon^3$。$\square$

【数值 V5：全部搜索解（含构造）上，$T$ 的直接计数都落在 $[\text{下界},\text{上界}]$ 内】

**推论 3.3（已证）。** $q\ge1+\varepsilon^{-2}$ 时 $M_\varepsilon(q)\le18\,q^3/\varepsilon^2$。

*证明。* 对 $X\in S_\varepsilon$，令 $\mu(X)=\min(d_R,d_B)/q\in[\varepsilon,\frac12]$，则 $d_Rd_B\le q^2\mu(X)$。分层求和：
$$\sum_{X\in S_\varepsilon}\mu(X)=\int_0^{1/2}|\{X\in S_\varepsilon:\mu(X)\ge\theta\}|\,d\theta\le\varepsilon|S_\varepsilon|+\int_\varepsilon^{1/2}|S_\theta|\,d\theta\le\frac{12q}{\varepsilon^2}+\frac{6q}{\varepsilon^2}.$$
对 $\theta\ge\varepsilon$，$q\ge1+\theta^{-2}$ 自动成立。$\square$

**推论 3.4（同份部分，已证）。** 设 $K_0\ge1$，$q\ge\max(300,K_0^2)$。$\mathcal K_q$ 上任何 2+2 无四边形染色的截断和的同份部分 $\le5K_0^{2/3}q^{17/3}$。

*证明。* 命题 1.1 与推论 3.3，取 $\varepsilon=(36/(K_0q))^{1/3}$：$\varepsilon K_0q^6+18q^5/\varepsilon^2=(36^{1/3}+18\cdot36^{-2/3})K_0^{2/3}q^{17/3}<5K_0^{2/3}q^{17/3}$。条件 $\varepsilon\le\frac12$ 由 $K_0q\ge288$ 保证；$\varepsilon^{-2}=(K_0q/36)^{2/3}\le q/36^{2/3}\le q-1$ 由 $K_0\le q^{1/2}$ 保证。$\square$

**注 3.5（只用成对型，已证）。** 整个证明只在两处用到 2+2 条件，即 (a) 与引理 3.1，都只用"每对混色路数有界"。只禁 RRBB 时每对至多两条，(a) 变为 $\le|S|^2$，引理 3.1 的右端加倍，结论变为 $|S_\varepsilon|\le C\,q/\varepsilon^3$（$C$ 为绝对常数），$q\ge C'\varepsilon^{-2}$。所以同份部分对 $\iota^{\rm pair}$ 同样是 $O(K_0^{2/3}q^{17/3})$。A4 的 $q^5(q-1)$ 来自跨份项：A4 中每点每份 $d^c_R=1$，同份部分恰为 $q^4(q-1)$。

**注 3.6（量级是对的，已证）。** 线上星（线 $L_0$ 上每点的其余 $q-1$ 条线按斜率奇偶交替染色）2+2 自由，有 $q$ 个点满足 $d_R=d_B=\frac{q-1}2$。所以对固定 $\varepsilon<\frac12$ 与大 $q$，$|S_\varepsilon|\ge q$，$M_\varepsilon(q)\ge q(q-1)^2/4$。定理 3.2 在 $q$ 上是紧的，$\varepsilon$ 的幂次未优化。【数值 V4：线上星、纤维星、两斜率在 $q=3,\dots,13$ 用独立矩阵计数核对 0 个 2+2 四边形；$q\le5$ 另用直接枚举核对】

## 4. $w$ 不变染色与平移结构（已证）

设染色只依赖 $(a,b)$，即来自平面线 $y=ax+b$ 的染色。点 $X$ 的色度只依赖投影 $p=(x,y)$，记 $R_p,B_p$ 为过 $p$ 的红、蓝平面线集。

**命题 4.1。** 对平面上两点 $p\ne p'$，平面混色两步路（$r$ 过 $p$、$m$ 过 $p'$、颜色不同、交于 $P\notin\{p,p'\}$）的条数 $\le q-1$。因此
$$|R_p||B_{p'}|+|B_p||R_{p'}|<7q,$$
$q\ge3.5/\varepsilon^2$ 时至多一个平面点富，$|S_\varepsilon|\le q$。

*证明。* 取 $p$ 的一个提升 $X$。每条平面两步路 $p\!-\!P\!-\!p'$ 唯一地提升为从 $X$ 出发的两步路：过 $X$ 斜率为 $pP$ 的线唯一，其上横坐标为 $x_P$ 的点 $Y$ 唯一，过 $Y$ 斜率为 $p'P$ 的线唯一，终点是 $p'$ 的某个提升 $Z$。颜色由 $(a,b)$ 决定，与提升无关。反之，从 $X$ 到 $p'$ 某提升的两步路投影为平面两步路。两步路的终点 $Z$ 不与 $X$ 共线，且 $W(X,Z)\ge1$。$p'$ 的 $q$ 个提升中至少一个不合格：$x_p\ne x_{p'}$ 时有一个与 $X$ 共线，$x_p=x_{p'}$ 时有一个 $W=0$（round8 §1.1）。由引理 2.3，每个提升至多一条混色路，故平面混色两步路 $\le q-1$。另一方面，$(r,m)\in R_p\times B_{p'}$ 不构成两步路，只可能是三种情形：$r\parallel m$（每个 $r$ 至多一个 $m$）；$m$ 过 $p$（则 $m$ 是直线 $pp'$）；$r$ 过 $p'$。每种 $\le q$ 对，两种颜色方向合计 $\le6q$。$\square$

**平移的解释。** 以 $pp'$ 方向为无穷远点，在 $p,p'$ 的线束上取仿射坐标 $u=1/(a-s)$（$s$ 为 $pp'$ 的斜率）。经提升 $Z$ 的透视是平移 $u\mapsto u-\tau_Z$，其中 $\tau_Z=D^2/\kappa$，$D=x_Z-x_X$，$\kappa=w_Z-w_X+x_Xy_Z-x_Zy_X$（$\kappa=0$ 即共线；$x_p=x_{p'}$ 时 $pp'$ 竖直，取 $u=a$，透视同样是平移）。$Z$ 取遍 $p'$ 的 $W\ge1$ 提升时，$\tau_Z$ 恰取遍 $K^\*$。$w$ 不变时各提升的颜色相同，所以混色路总数为
$$\sum_{\tau\ne0}\big(|(R+\tau)\cap B'|+|(B+\tau)\cap R'|\big)=|R||B'|+|B||R'|-|R\cap B'|-|B\cap R'|,$$
其中 $R,B,R',B'$ 是 $p,p'$ 处红、蓝线的斜率在 $u$ 坐标下的集合。命题 4.1 就是"所有平移的平均"。【数值 V3：$q=5,7,11,13$ 共 9127 条两步路，公式 $a(v)=s+\kappa/(D(v-x_X))$、$a'(v)=s+\kappa/(D(v-x_Z))$ 及平移 $u'=u-D^2/\kappa$ 0 例外】

一般染色中每个提升只对应一个 $\tau$，颜色也随提升改变，上面的平均不可用。定理 3.2 的证明用 Cayley 图的谱代替了它：$\widehat{1_Q}$ 的平坦性就是这些透视平移在 $K^3$ 中均匀分布的定量形式。

【数值 V6：$w$ 不变搜索解上，所有平面点对的平面混色两步路最大值 $\le q-1$】

## 5. 与 round7_route1_3d 定理 1 的比较

协调者转来的 [round7_route1_3d_2plus2_and_5d_contact.md](round7_route1_3d_2plus2_and_5d_contact.md) 定理 1 对一般三维 2+2 族给出 $I_{RB}\le\frac98q^4+\frac8{q^2}(|\mathcal R|^2+|\mathcal B|^2)+8q(|\mathcal R|+|\mathcal B|)$。本稿没有编辑该文件。

- **平面引理 1.1(1)：正确（已证）。** 情形 A（两条平行蓝线）取过 $P_0$ 且不平行于蓝线的两条红线，得 RBRB。情形 B（两条相交蓝线，交点 $W$）去掉平行于两条蓝线及过 $W$ 的至多三条红线，剩下两条，得 RRBB。我逐句核对无误。【数值 V7：$P_0$ 为原点，过 $P_0$ 的 5 条红线 × 不过 $P_0$ 的 2 条蓝线，全部构型，$q=5$：1656 个，$q=7$：63168 个，都含 2+2 四边形】
- **在一份 Wenger 中它退化为鸽笼（已证）。** 一份中两条相交的线 $\ell,m$（交于 $X$）张成接触平面 $\pi_X$，而 $\pi_X$ 只含过 $X$ 的族线（round8 §1.1）。所以任何平面中的族线要么共点，要么两两不交，没有三角形，$T_{RRB}=T_{RBB}=0$。其不等式 (1.5) 变为 $(q-1)^2I_{RB}\le\binom{q^3}2$，即 round8 定理 2.2 的鸽笼。它给出 $M_\varepsilon\le I_{RB}\lesssim\frac12q^4$，正好差一个 $o(1)$。
- **损失在哪里。** 鸽笼把富点放在两步路的**中心**。$\delta q^2$ 个富点产生约 $\varepsilon^2\delta q^6$ 条混色两步路，它们可以分散到全部 $\frac12q^6$ 个端点对上，没有矛盾。本稿把富点放在**端点**：$|S|$ 个富点的红旗、蓝旗各 $\ge\varepsilon q|S|$ 面，$\mathrm{Cay}(K^3,Q)$ 的相交密度为 $(q-1)/q^2\approx1/q$，谱误差只有 $q$ 倍范数，于是被迫相交的旗对数 $\approx\varepsilon^2q|S|^2$。但端点对只有 $\frac12|S|^2$ 个，每对至多一条混色路，这一步赢回因子 $\varepsilon^2q$。Wenger 特有的输入只有两条：引理 2.1–2.2（等价于透视平移的均匀分布），以及无三角形（使引理 2.3 成立）。round7_route1_3d 的平面引理在一份中不起作用，因为一份中没有平面三角形。
- **其截断版 $18K_0^{7/3}q^{14/3}$** 是一般三维空间的 $o(q^5)$ 界。逐份使用只给出同份部分 $q^2\cdot q^{14/3}=q^{20/3}$，比 $q^6$ 还大，不能代替推论 3.4。

## 6. 数值

**设置。** [round9a_rich_search.cpp](../experiments/round9a_rich_search.cpp) 在单份 Wenger 上最大化 $\sum_X\big[\min(\min(d_R,d_B),\theta)+2\cdot1(\min(d_R,d_B)\ge\theta)\big]-\lambda\cdot\#(\text{2+2 四边形})$。2+2 计数用端点对的 $(\text{mix},rr,bb)$ 增量维护，与 round8 相同。两批运行：
- 批 1（`round9a_run_batch.sh`）：$\lambda$ 递增退火 → 贪心修复到可行 → 可行爬山，3–5 分钟；
- 批 2（`round9a_run_batch2.sh`）：$\lambda=10^4$，即只接受不产生 2+2 四边形的移动，4–10 分钟。

初值有三种：空、线上星、纤维星。模式有两种：自由、$w$ 不变（颜色只依赖 $(a,b)$）。$q=5,7,9,11,13$，$\theta\in\{2,3,4,5\}$（$\theta\le q/2$）。共 107 个解，全部经 [round9a_verify.py](../experiments/round9a_verify.py) V5 的独立矩阵计数（$C_RC_B$ 乘积）核对为 0 个 2+2 四边形，每对至多一条混色路。

【数值 V5：每个 $(q,\theta)$ 的最好富点数】

| $q$ | $\theta=2$ | $\theta=3$ | $\theta=4$ | $\theta=5$ |
|---|---|---|---|---|
| 5 | 10（$w$ 不变，2 个富平面点） | 0 | — | — |
| 7 | 14（$w$ 不变或自由） | 7（星） | — | — |
| 9 | 12（自由） | 9（星） | 9（星） | — |
| 11 | 44（$w$ 不变，4 个富平面点） | 11（星） | 11（星） | 11（星） |
| 13 | 16（自由，线上星初值） | 13（星） | 13（星） | 13（星） |

"星"指线上星或纤维星本身：以它们为初值的退火没有加出任何新富点，空初值在 $\theta\ge3$ 时一个富点也没找到。

- **线性门槛（$\theta\ge3$，$q\ge7$）：最好值恰为 $q$**，就是两种星构造。$q=9,11,13$ 时最好值为 $9,11,13$，拟合指数 $1.00$。没有出现接近 $q^2$ 的计数，与定理 3.2 一致。
- **常数门槛 $\theta=2$（$\varepsilon=2/q\to0$，不属于线性富）**：最多 $4q$（$q=11$，$w$ 不变，4 个富平面点）。命题 4.1 的条件是 $|R_p||B_{p'}|+|B_p||R_{p'}|<7q$，色度为 2 时恒满足，所以不禁止多个富平面点。这说明常数门槛的富点数可以超过 $q$，但它们对 $M_\varepsilon$（$\varepsilon$ 固定）没有贡献。
- **定理 3.2 在这些 $q$ 上是空的。** 例如 $q=13$、$\theta=4$ 时右端约为 3200，大于点数 $q^3=2197$。下界 $\varepsilon^2(q-1)|S|^2-\frac q2\Lambda$ 在全部解上都是负数。所以小域数值只能核对证明中每个不等式（V5：$T$ 落在 $[\text{下界},\text{上界}]$ 内；引理 3.1 的两式成立），不能检验常数。
- **$w$ 不变解（V6）。** 所有平面点对的平面混色两步路最大值：$q=5$ 为 4，$q=7$ 为 6，$q=11$ 为 8，$q=13$ 为 7。都 $\le q-1$，且 $q=5,7$ 时取到等号。

搜索强度有限：空初值的退火在 $\theta\ge3$ 时找不到任何可行富点。这里的数值只作为旁证，结论由 §3 的证明给出。

## 7. 判决与下一步

**判决：目标已解决（已证，待独立复核）。** $M_\varepsilon(q)=\Theta_\varepsilon(q^3)$，接触超平面 $\mathcal K_q$ 截断和的同份部分为 $O(K_0^{2/3}q^{17/3})=o(q^6)$。证明只用到 Gauss 和、Parseval 与 round8 引理 2.1，没有依赖数值。优先复核：引理 2.2 的 $\xi_3\ne0$ 情形；引理 3.1 中"不同三元组给出同一对的不同混色路"；定理 3.2 上界的三类划分是否穷尽，以及 (b)(c) 的计数。

**剩下的是什么。** $\mathcal K_q$ 上只剩跨份部分 $\sum_X\sum_{c\ne c'}d^c_Rd^{c'}_B$。A4 说明这里必须用交替型。端点谱计数不能直接搬过去，原因是维数：在 $\mathcal F_\alpha$ 或整个 $\mathcal K_q$ 中，线数为 $q^4$ 或 $q^5$，每线的相交度约 $q^2$，相交密度为 $1/q^2$（三维份中是 $1/q$）。主项 $\frac{\Delta}{N}F_RF_B\approx\varepsilon^2|S|^2$ 与端点鸽笼的 $|S|^2/2$ 同阶，不再产生矛盾。另外 $\mathcal K_q$ 有三角形，引理 2.3 本身也失效。

**下一步建议。**
1. **（最具体）跨份部分的端点计数需要多赢一个因子 $q$。** 在 $\mathcal K_q$ 中，两份 $c\ne c'$ 交于一张时刻片平面（round8 §1.2）。可以尝试只计"红线在份 $c$、蓝线在份 $c'$"的旗对，相交图限制为两份之间的二部图。它的相交密度和谱可以显式计算，因为差仍落在一个代数簇上（$\mathcal K_q$ 的相交关系 $\exists x:\ (a-a')x+(b-b')=(c-c')x+(d-d')=(b-b')x+(e-e')=0$ 在参数 $K^5$ 上平移不变，也是 Cayley 图；这一点已证，直接由坐标 $(x,ax+b,cx+d,bx+e)$ 读出）。需要检查的是：每对端点的混色路数在跨份情形下是否仍有界，以及交替型如何进入。A4 是这一步的试金石：它每点都"跨份富"。
2. **把本稿交给 round9b 对照。** $\mathcal F_\alpha$ 的相交图是 $\mathrm{Cay}(K^3,Q)$ 的 $(K,+)$ 电压提升。本稿的论证说明，提升后只要找回一个因子 $q$ 的节省就够了，例如来自电压和的平坦性。
3. **数值上**，§6 的搜索在 $q\le13$、$\theta\ge3$ 时没有发现富点多于 $q$ 的 2+2 染色，与定理一致。单份不需要更多搜索。

## 8. 核验记录

| 段 | 内容 | 脚本 |
|---|---|---|
| V1 | 相交 ⇔ 差在 $Q$（$q=3,5,7$ 全部线对） | `round9a_verify.py` |
| V2 | $\mathrm{Cay}(K^3,Q)$ 全谱（$q=3,\dots,13$，含 $q=9$） | 同上 |
| V3 | 透视公式与平移 $u'=u-D^2/\kappa$（9127 条两步路） | 同上 |
| V4 | 线上星、纤维星、两斜率：矩阵计数与直接枚举 | 同上 |
| V5 | 107 个搜索解的 2+2 核对，定理 3.2 与引理 3.1 的逐项不等式 | 同上；搜索 `round9a_rich_search.cpp`、`round9a_run_batch*.sh` |
| V6 | $w$ 不变解的平面混色两步路 $\le q-1$ | 同上 |
| V7 | round7_route1_3d 引理 1.1(1) 穷举（$q=5,7$） | 同上 |

输出见 [2026-12-16-round9a.txt](../notes/checks/2026-12-16-round9a.txt)，搜索解在 `experiments/round9a_out/`。
