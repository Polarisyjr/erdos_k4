# Conlon 第十轮 A · 局部引理 $\mathrm{LL}(q)$：精确定义、平凡性定理与耦合缺口

2026-12-17。目标仍为 $\mathbb F_q^4$ 中无直线四边形的线族为 $o(q^4)$。**一般证明未完成。** 本稿检验 [round9b](conlon_round9b_slope_fields.md) 定理 D 留下的局部引理 $\mathrm{LL}(q)=o(q^3)$。**结论是否定的：对一切奇 $q\ge5$，$\mathrm{LL}(q)=|V|=q(q-1)^2$**，并且有显式标号、可在 $K^4$ 中精确核对。因此定理 D 只给出比平凡界还差的 $q^5(q-1)/2$；"任意标号上的一致松弛"无论怎样加强都只能给 $|V|$，这不是松弛太弱，而是命题本身为假。2+2 路线本身没有被否定：缺口转移到"同一个 $\alpha$ 在不同基点上的标号耦合"。标记：**已证**（本稿给出完整证明，待独立复核）、**候选证明**（论证完整但有一步只做了数值核对或只给了要点）、**数值**（小域精确计算或搜索，不作渐近依据）、**猜测**。每条结论只带一个标记。

记号沿用 round8、round9b：$K=\mathbb F_q$，$q$ 奇，$q\ge5$；Wenger 线 $W(a,b,e)=\{(x,ax+b,bx+e)\}$；$\mathcal F_\alpha=\{L(a,b,\alpha(a,b,e),d,e)\}$，$L(a,b,c,d,e)=\{(x,ax+b,cx+d,bx+e)\}$。脚本 `experiments/round10a_*`，输出 [2026-12-17-round10a.txt](../notes/checks/2026-12-17-round10a.txt)。

## 0. 结论

1. **局部图的精确形式（已证，§1）。** 顶点写成 $(u,r,s)$，$u,r\in K^\times$，$s\in K$：$s$ 是星线斜率，$u$ 是离开星线的时刻，$r$ 是第二条线的 $b$ 坐标。团就是固定 $(u,r)$。两团 $(u,r),(u',r')$ 之间的完美匹配恰为平移 $s\mapsto s+\delta$，其中
   $$\delta=\frac{r'}{u'}-\frac ru+\frac{(r-r')^2}{ru-r'u'}.$$
   令 $\kappa_v=b_0(s)-B(v)$、$\lambda_v=\kappa_v/r$，保留规则变为：团内边保留 $\iff\lambda_v=\lambda_{v'}$；四时刻边保留 $\iff\lambda_v-\lambda_{v'}=\gamma\,(b_0(s')-b_0(s))$，其中 $\gamma=(u/r'-u'/r)/(u'-u)$。所以 $\mathrm{LL}(q)$ 是团–匹配图 $\bar G$ 上"平移型对应染色"（DP 染色）的最大可染诱导子图。【数值 K1–K3：与 9b 的图逐边一致；$q\le13$ 结构全部吻合】
2. **定理 1（已证，§2）。** 取 $b_0\equiv0$、$B(v)=-rs$，则没有任何边保留。所以对一切奇 $q\ge5$，$\mathrm{LL}(q)=q(q-1)^2$。
   - 对应的整体斜率场是 $\alpha_0(a,b,e)=-ab+b^3/e$（$be\ne0$）。$\mathcal F_{\alpha_0}$ 中没有经过原点任何提升的四边形。【数值 K4–K5：$q\le23$ 全部 0 条保留边；$q=5,7,9,11$ 用两套独立 $K^4$ 代码核对】
   - 几何证明：取 2-平面 $\Sigma=\{z=w=0\}$ 和超平面束 $H_s=\{z+sw=0\}\supset\Sigma$，把过星线 $\ell(s)$ 上点的线都放进 $H_s$。
   - 推论：定理 D 给出的 $\iota^{2+2}\le q^5(q-1)/2$ 劣于平凡界 $q^6/4$。round9b 的猜测 L 不成立。round9b §4.4 表中"自由 $\approx6(q-1)^2$"一行是退火失败。$q=5$ 的"退化"并不特殊。
3. **松弛（§3）。** 对一切标号一致成立的上界必须 $\ge|V|$（由定理 1，已证）。固定星标号 $b_0$ 后，带团约束的 LP 恒等于 $|V|$（已证）。Lovász $\vartheta$ 在 $q=5$（三种 $b_0$）与 $q=7$（$b_0=0,s^2$、随机）处都等于 $|V|$（$q=9$ 的 SDP 写稿时仍在后台运行）；Schrijver $\vartheta'$ 在 $q=5$ 与 $q=7$（$b_0=s^2$）处也等于 $|V|$（数值）。因此松弛随 $q$ 精确按 $q(q-1)^2\sim q^3$ 增长，给不出任何节省。
4. **固定非仿射 $b_0$（数值 + 猜测，§3）。** 已证下界：$\mathrm{LL}(q;b_0)\ge A(b_0)(q-1)^2$，$A(b_0)$ 是 $b_0$ 与仿射函数的最大吻合数（$\ge2$）。退火下界：$b_0\in\{s^2,s^3,\text{随机}\}$ 时约 $6.1,6.6,7.0,7.25,7.6\,(q-1)^2$（$q=7,9,11,13,17$），占 $|V|$ 的比例 $0.87\to0.48$。同一退火在 $b_0\equiv0$ 时只找到真值的 49–100%，所以这些数只是弱下界。$q=5$ 时任何 $b_0$ 都有满标号（ILP 精确）。
5. **耦合：真正需要的量（§4）。**
   - （数值）$\alpha_0$ 只在原点这一个 Wenger 基点上无四边形，其余基点的四边形密度与随机 $\alpha$ 相同。$\mathcal F_{\alpha_0}$ 上的 2+2 搜索得 $I/q^5=0.42,0.30,0.22,0.17$（$q=5,7,9,11$），与随机 $\alpha$ 同量级。没有 $q^6$ 迹象。
   - （已证，命题 4.2）齐次斜率场 $\alpha_Q=b^2-ae$ 的每个基点闭合图都同构于 $(q-1)^2K_{q-2}\sqcup 2(q-1)^2K_1$，独立数为 $3(q-1)^2$。所以 $\iota^{2+2}(\mathcal F_{\alpha_Q})\le\frac32q^4(q-1)$，$\iota^{\rm pair}(\mathcal F_{\alpha_Q})\le3q^4(q-1)$。$\alpha_Q$ 的每个两时刻块都有 $|D|\equiv q$，定理 A 对它完全无效。它在每个基点的星都是平面的（$b_0$ 仿射），所以固定 $b_0$ 的细化局部引理对它也无效：局部上定理 1 的束标号与它的星相容。但它的真实标号不是束标号，独立数只有 $3(q-1)^2$。这是新的一类高秩 $\alpha$，用定理 C 的真实标号得到 $O(q^5)$。
6. **判决。** （已证）定理 D 形式的局部引理为假，单基点论证不可能对一般 $\alpha$ 给出 $o(q^6)$。（猜测）2+2 路线仍可能成立，但证明必须利用：所有基点的标号来自同一个 $\alpha$。缺口重新表述为耦合量 $\mathrm{CL}(\alpha)=q^{-4}\sum_{X_0}\alpha(G_{X_0})=o(q^3)$。

## 1. 局部图与标号规则的精确定义

### 1.1 顶点、团与匹配

原点 $O$ 的 Wenger 星线为 $\ell(s)=W(s,0,0)$，$s\in K$，都在接触平面 $\pi_O=\{w=0\}$ 内。顶点 $v=(\ell(s),P,\bar L)$，其中 $P=\ell(s)(u)$，$u\ne0$；$\bar L\ni P$ 斜率 $m\ne s$。记 $r=(s-m)u$，则
$$\bar L(v)=W(m,\ r,\ -ru),\qquad m=s-r/u .$$
$(u,r,s)\in K^\times\times K^\times\times K$ 与 9b 的 $(s,x_4,m)$ 一一对应，$|V|=q(q-1)^2$。$v\mapsto\bar L(v)$ 是单射：由 $(m,r,-ru)$ 可读出 $r$、$u$、$s$。$\bar L(v)$ 也不是星线（$r\ne0$）。所以星标号 $b_0(s)=\alpha(\ell(s))$ 与 $B(v)=\alpha(\bar L(v))$ 合起来恰是 $K^q\times K^{|V|}$ 中任意一点，每一点都由某个 $\alpha$ 实现。**标号空间就是每条线一个任意域元。**

**引理 1.1（已证）。** $\bar G$ 的边（过 $O$ 的 Wenger 四边形，$s\ne s'$，远端集相交）如下。
1. **两时刻边**：$(u,r,s)\sim(u,r,s')$，$s\ne s'$。团 $C_{u,r}$ 由过时刻 0 的点 $\bar X(u,r)=(0,r,-ru)$ 的 $q$ 条线组成，团内 $s$ 取遍 $K$。
2. **四时刻边**：$(u,r,s)\sim(u',r',s+\delta)$，当且仅当 $u\ne u'$、$r\ne r'$、$ru\ne r'u'$，$\delta$ 由上式给出；此时 $\delta\ne0$ 自动成立。交点时刻为 $w=(ru-r'u')/(r-r')$。同时刻的团之间无边。有匹配的团对共 $\frac12(q-1)^2(q-2)(q-3)$ 个。

*证明。* $\bar L(v),\bar L(v')$ 相交于时刻 $w$，当且仅当 $(m-m')w=r'-r$ 且 $r(w-u)=r'(w-u')$。
- 第二式：$r=r'$ 时得 $u=u'$，此时两线同过 $\bar X(u,r)$，即同一团；且只交于时刻 0，故 $w=0$。$r\ne r'$ 时 $w=(ru-r'u')/(r-r')$。
- 若 $ru=r'u'$，则 $w=0$，第一式给出 $r=r'$，矛盾。
- 否则第一式给出 $m'=m+(r-r')^2/(ru-r'u')$。代入 $m=s-r/u$ 即得 $s'=s+\delta$，所以两团之间的边是 $s$ 的平移，即完美匹配或空集。
- $\delta\ne0$ 自动成立：$\delta=0$ 意味着两条线过同一星线上的两点并交于星外，与 Wenger 几何无三角形矛盾。
- $u=u'$、$r\ne r'$ 时 $w=u$，交点就是星点，不构成四边形。这对应 9b 中"同层团对无边"。

计数与 9b 命题 C1 一致。$\square$【数值 K1：独立暴力构造 $q=5,7,9$ 与 9b 的图对称差为 0；K2：$q=5,\dots,13$ 的团、匹配、平移公式与交点时刻全部吻合】

### 1.2 保留规则

9b §4.2：边 $(v_1,v_2)$ 在 $\mathcal F_\alpha$ 中保留，当且仅当
$$H=b_0(s_1)x_4-b_0(s_2)x_2+B(v_1)(x_3-x_4)+B(v_2)(x_2-x_3)=0 .$$

**引理 1.2（已证）。** 令 $\kappa_v=b_0(s)-B(v)$，$\lambda_v=\kappa_v/r_v$。
- 团内边保留 $\iff\lambda_{v_1}=\lambda_{v_2}$。
- 四时刻边 $v_1=(u,r,s)$、$v_2=(u',r',s')$ 保留 $\iff$
  $$\lambda_{v_1}-\lambda_{v_2}=\gamma\,\big(b_0(s')-b_0(s)\big)=:\varphi_e,\qquad\gamma=\frac{u/r'-u'/r}{u'-u}.$$
- 恒等式 $\gamma\delta=1/u-1/u'$ 成立。

*证明。* 代入 $B=b_0-\kappa$：
$$H=w\,(b_0(s)-b_0(s'))+\kappa_1(u-w)-\kappa_2(u'-w).$$
由 $w=(ru-r'u')/(r-r')$ 得 $u-w=r'(u'-u)/(r-r')$、$u'-w=r(u'-u)/(r-r')$。于是 $H=0$ 等价于 $r'\kappa_1-r\kappa_2=\frac{ru-r'u'}{u'-u}(b_0(s')-b_0(s))$，两边除以 $rr'$ 即得。团内边有 $w=0$、$u=u'$、$r=r'$，$H=u(\kappa_1-\kappa_2)$。

恒等式的证明：$K^4$ 的仿射变换 $\Phi_\beta:(x,y,z,w)\mapsto(x,y,z+\beta y,w)$ 把 $\mathcal F_\alpha$ 映为 $\mathcal F_{\alpha+\beta a}$，并固定原点的每个提升，所以保留集合不变。在标号上，它的作用是 $b_0\mapsto b_0+\beta s$、$B\mapsto B+\beta m$，从而 $\lambda\mapsto\lambda+\beta/u$。把这个变化代入保留条件，得到 $\gamma\beta\delta=\beta/u-\beta/u'$ 对一切 $\beta$ 成立。$\square$【数值 K3：$q=5,7,9,11$，随机标号上 $\lambda$ 形式与 $H$ 逐边一致；恒等式逐边成立】

**定义。** 对固定的 $b_0$，令 $\Lambda'_{b_0}$ 为标号提升图：顶点 $(v,\lambda)\in V\times K$；纤维边 $(v,\lambda)\sim(v,\lambda')$；团边 $(v,\lambda)\sim(v',\lambda)$；四时刻边 $(v_1,\lambda_1)\sim(v_2,\lambda_1-\varphi_e)$。令
$$\mathrm{LL}(q;b_0)=\alpha(\Lambda'_{b_0}),\qquad \mathrm{LL}(q)=\max_{b_0}\mathrm{LL}(q;b_0).$$
用 $\lambda$ 代替 $B$ 是双射（$r\ne0$），所以这与 9b 的定义 $\max_{b_0,B}\alpha(G[b_0,B])$ 相同。$\Lambda'_{b_0}$ 正是 $\bar G$ 的一个 DP 覆盖，其中团边是恒等对应、四时刻边是平移对应。$K$ 的加法群通过 $\lambda\mapsto\lambda+t$ 自由地作用在它上面。

## 2. 定理 1：局部引理为假

**定理 1（已证）。** 设 $q$ 为奇素数幂，$q\ge5$。取 $b_0\equiv0$、$B(v)=-r_vs_v$，则 $G[b_0,B]$ 没有边。因此 $\mathrm{LL}(q)=q(q-1)^2$。更一般地，任意仿射 $b_0(s)=\beta s+\beta_0$ 都有 $\mathrm{LL}(q;b_0)=|V|$。

*代数证明。* $\kappa=rs$，$\lambda_v=s_v$。
- 团内 $s$ 互不相同，所以团内边全部不保留。
- 四时刻边：$b_0\equiv0$ 时保留条件为 $\lambda_1=\lambda_2$，即 $s=s+\delta$，与 $\delta\ne0$ 矛盾。

仿射 $b_0$ 用引理 1.2 中的 $\Phi_\beta$ 与 $z\mapsto z+\beta_0x$ 化归到 $b_0\equiv0$。$\square$

*几何证明。* 取 $X_0=0\in K^4$，$b_0\equiv0$，则 $X_0$ 处的提升星线都在 2-平面 $\Sigma=\{z=w=0\}$ 中，并且铺满 $\Sigma$ 中 $x\ne0$ 的部分。对每个 $s$ 取超平面 $H_s=\{z+sw=0\}\supset\Sigma$。
- 若 $s\ne s'$，则 $H_s\cap H_{s'}=\Sigma$。
- 在 $\bar L(v)$ 上 $w=r(x-u)$。斜率 $c=-rs$ 的提升线是 $z=-rs(x-u)=-s\,w$，所以它整条落在 $H_{s}$ 中，并且过提升点 $P$（$z=0$）。
- 两条来自不同星线的提升线若交于 $X_3$，则 $X_3\in H_s\cap H_{s'}=\Sigma$。但不在 $\Sigma$ 中的直线与 $\Sigma$ 至多交于一点，对提升线 $L(v)$ 而言这一点就是 $P$。而 $X_3\ne P$，矛盾。

同一星线上的顶点之间本来就没有边。$\square$

这个证明说明：只要过 $X_0$ 的提升星落在一个 2-平面内（等价于 $b_0$ 仿射），沿星线逐条选择包含该平面的超平面束成员，就能让所有远端集两两不交。三角形自由与点数计数都不阻止这一点：$\sum_{X_3}W(X_0,X_3)=q(q-1)^3<q^4$。

**推论 2.1（已证）。** 定理 D 的两个上界变为 $\iota^{2+2}\le q^5(q-1)/2$ 与 $\iota^{\rm pair}\le q^5(q-1)$，都比平凡界 $\sum d_Rd_B\le q^6/4$ 差。round9b 的猜测 L（$\mathrm{LL}=O(q^2\log q)$）不成立。round9b §4.4 表中"自由"一行（$5.7$–$6.1\,(q-1)^2$）是退火没有找到代数解。round9b 认为 $\mathrm{LL}(5)=|V|$ 是小域退化，实际上它对一切 $q$ 成立。

**推论 2.2（已证）。** 对一切 $b_0,B$ 一致成立的任何上界（LP、$\vartheta$、$\vartheta'$、Lasserre 任意层）的值都 $\ge|V|$。所以"一致松弛按 $q^3$ 增长"是精确的真值，而不是松弛的缺陷。

**$K^4$ 中的实现（数值 K5）。** 定理 1 的标号来自整体斜率场
$$\alpha_0(a,b,e)=-ab+\frac{b^3}{e}\quad(be\ne0),\qquad\alpha_0(s,0,0)=0,$$
其余线任意。用 [round10a_graph.py](../experiments/round10a_graph.py) 的独立 $K^4$ 代码核对：$q=5,7,9,11$，对原点的全部 $q$ 个提升有 $\max_{X_3}W(X_0,X_3)=1$，即没有过 $X_0$ 的四边形。其余线取随机值、星上取随机仿射 $b_0$（相应改动 $B$）时也成立。另用 9b 的 [round9b_local_check.py](../experiments/round9b_local_check.py) 在 $q=5,7,9,11$ 上复核，结果相同。同一段代码对随机 $\alpha$ 核对了 9b 的 $H$ 公式：$H$ 预测的保留边数等于 $K^4$ 中的 $\sum\binom W2$，在 $q=5,7,9,11$ 上分别为 $75,427,1672,4107$。

## 3. 松弛与固定星标号

### 3.1 一致松弛

由推论 2.2，对 $\mathrm{LL}(q)$ 本身没有可以计算的有意义松弛。下面只讨论固定 $b_0$ 的细化量 $\mathrm{LL}(q;b_0)$。由定理 1，只有非仿射的 $b_0$ 才可能给出节省。

**命题 3.1（团约束 LP，已证）。** 对每个 $b_0$，$\Lambda'_{b_0}$ 带全部团约束的 LP 值恰为 $|V|$。

*证明。* 若 $\Lambda'$ 的一个团含同一纤维的两点，则其余点必须同时与 $(v,\lambda),(v,\lambda')$ 相邻；而每条团边或四时刻边对每个 $\lambda$ 只连一个标号，所以这个团只能在纤维内。否则团在 $\bar G$ 上的投影是单射，且投影是 $\bar G$ 的团；$\bar G$ 的边要求 $s\ne s'$，所以团的大小 $\le q$。于是 $x\equiv1/q$ 可行，值为 $|V|$。纤维团覆盖给出 $\le|V|$。$\square$

**$\vartheta$ 的对称约化（已证）。** $\lambda\mapsto\lambda+t$ 是自同构，所以可取不变的最优解 $X((v,\lambda),(v',\lambda'))=f_{vv'}(\lambda-\lambda')$。对 $K$ 的加法特征 $\chi$ 作 Fourier 变换，$\widehat Y_\chi(v,v')=\sum_tf_{vv'}(t)\bar\chi(t)$，约束化为：
- 每个 $\widehat Y_\chi\succeq0$；
- 纤维边：所有 $\widehat Y_\chi$ 的对角线相同；
- 团边：$\sum_\chi\widehat Y_\chi(v,v')=0$；
- 四时刻边：$\sum_\chi\chi(\varphi_e)\widehat Y_\chi(v_1,v_2)=0$；
- 目标：$\vartheta=\mathbf 1^\top\widehat Y_1\mathbf 1/\operatorname{tr}\widehat Y_1$。

于是一个 $q|V|$ 阶 SDP 分解为 $(q+1)/2$ 个 $|V|$ 阶块：一个实块，其余为 Hermite 块，共轭特征的块互为共轭。$\vartheta'$ 另加 $f\ge0$。实现见 [round10a_theta.py](../experiments/round10a_theta.py)（cvxpy + SCS）。

**表 1（数值）：固定 $b_0$ 的上界与下界，单位 $(q-1)^2$（$|V|=q(q-1)^2$）**

| $q$ | $b_0$ | LP | $\vartheta$ | $\vartheta'$ | 已证下界 $A(b_0)$ | ILP 精确 / 退火下界 |
|---|---|---|---|---|---|---|
| 5 | $0$ | 5 | 5.000 | — | 5 | 5（定理 1） |
| 5 | $s^2$ | 5 | 5.000 | 5.000 | 2 | **5（ILP 精确，满标号存在）** |
| 5 | 随机₁ | 5 | 5.000 | 5.000 | 4 | **5（ILP 精确）** |
| 7 | $0$ | 7 | 7.000 | — | 7 | 7（定理 1）；退火 6.75–7.00 |
| 7 | $s^2$ | 7 | 7.000 | 7.000 | 2 | 退火 6.08 |
| 7 | 随机₁ | 7 | 7.000 | — | 5 | 退火 6.06–6.08 |
| 9 | $s^2$ | 9 | 未完成* | — | 2 | 退火 6.59–6.61 |
| 9 | 随机₁ | 9 | 未完成* | — | 4 | 退火 6.61–6.64 |
| 11 | $0$ / 非仿射 | 11 | — | — | 11 / 2–5 | 退火 8.38 / 6.96–7.02 |
| 13 | $0$ / 非仿射 | 13 | — | — | 13 / 2–5 | 退火 8.40 / 7.21–7.26 |
| 17 | $0$ / 非仿射 | 17 | — | — | 17 / 2–5 | 退火 8.28 / 7.56–7.67 |

\* $q=9$ 的 $\vartheta$（5 个 576 阶块）写稿时仍在后台运行，结果将写入 `experiments/round10a_runs/theta_9_*.txt`。

非仿射行取 $b_0\in\{s^2,s^3,\text{随机}_1,\text{随机}_2\}$ 的范围，每种两个种子，见 [round10a_local.cpp](../experiments/round10a_local.cpp)。所有退火解都用 9b 的 $H$ 公式独立复核，保留边数为 0。

读表：
- **$\vartheta$ 与 LP 一样精确等于 $|V|$。** 这在 $b_0$ 非仿射、退火下界只有约 $0.87|V|$（$q=7$）时也成立。所以 Lovász $\vartheta$ 对固定 $b_0$ 的细化问题同样无用。（猜测）原因是 $\vartheta$ 的每个特征块可以独立选择"相位标号"，而平移对应的冲突只在 $\sum_\chi\chi(\varphi_e)\widehat Y_\chi$ 这一个线性组合中被看到。
- **退火的可信度。** $b_0\equiv0$ 的真值为 $q(q-1)^2$，同一退火在 $q=7,9,11,13,17$ 只找到 $1.00,0.85,0.76,0.65,0.49$ 倍。非仿射 $b_0$ 的退火值因此可能明显偏低。
- **$q=5$ 是真退化。** 对任何 $b_0$ 都存在满标号（ILP 精确），所以小域数据不能区分仿射与非仿射。

**命题 3.2（仿射吻合下界，已证）。** 令 $A(b_0)=\max_{g\text{ 仿射}}\#\{s:b_0(s)=g(s)\}$，则 $\mathrm{LL}(q;b_0)\ge A(b_0)(q-1)^2\ge2(q-1)^2$。

*证明。* 设 $S$ 为吻合集。星斜率在 $S$ 中的顶点之间，保留规则只依赖 $b_0|_S=g|_S$。把定理 1 用于 $g$，再限制到这些顶点即可。$\square$

**猜测 3.3（细化局部引理）。** 存在常数 $C$，使得对一切 $b_0$，$\mathrm{LL}(q;b_0)\le\big(A(b_0)+C\log q\big)(q-1)^2$。证据只有退火（$q\le17$ 时为 $6.1$–$7.6\,(q-1)^2$，缓慢增长）和一阶矩启发（9b §4.5），而且退火偏低。即使它成立，也不足以处理 2+2：§4 的 $\alpha_Q$ 在每个基点都有 $A=q$。

## 4. 耦合：同一个 $\alpha$ 的全部基点

### 4.1 真正需要的量

9b 定理 C(c) 实际给出的是
$$\iota^{2+2}(\mathcal F_\alpha)\le\frac{1}{2(q-1)}\sum_{X_0\in K^4}\alpha(G_{X_0}[\alpha])=\frac{q^4\,\mathrm{CL}(\alpha)}{2(q-1)},\qquad\mathrm{CL}(\alpha):=q^{-4}\sum_{X_0}\alpha(G_{X_0}).$$
定理 D 把每一项换成 $\mathrm{LL}(q)$。定理 1 说明这一步把全部信息都丢掉了。各基点的标号是同一个 $\alpha$ 经 Heisenberg 平移
$$\tau(x,y,w)=(x+t,\ y+c,\ w+cx-ty+d),\qquad\tau:W(a,b,e)\mapsto W\big(a,\ b+c-at,\ e-2tb-tc+t^2a+d\big)$$
后的限制。它们不是独立的。

### 4.2 $\alpha_0$ 不是整体反例

**数值（[round10a_global.py](../experiments/round10a_global.py) census，$K^4$ 精确）。** 对每个 Wenger 基点取一个提升，计算 $e(G_{X_0})$，即过 $X_0$ 的四边形数。

| $\alpha$ | $q$ | 无四边形的基点数 | $e(G_{X_0})/|V|$ 平均（最小–最大） |
|---|---|---|---|
| $\alpha_0$（$be=0$ 处取 0） | 5 / 7 / 9 | 1/125, 1/343, 1/729 | 0.94 / 1.81 / 2.73（最小 0） |
| 随机 | 5 / 7 / 9 | 0 | 0.97 / 1.86 / 2.79 |
| v5 $a^2$ | 5 / 7 / 9 | 0 | 1.00 / 2.00 / 3.00（常数） |
| $\alpha_Q=b^2-ae$ | 5 / 7 / 9 | 0 | 0.60 / 1.43 / 2.33（常数 $=\frac{(q-2)(q-3)}{2q}$） |
| 常数 | 5 / 7 / 9 | 0 | 5 / 13 / 25 |

$\alpha_0$ 只在原点一个 Wenger 点（$q$ 个提升）上"好"，其余基点与随机 $\alpha$ 无异。

**2+2 搜索（数值）。** 用 9b 的 `round9b_search`（MODE=22，每个 $q$ 三个随机初值）在 $\mathcal F_{\alpha_0}$ 上搜索，再用 `round9b_verify.pair_counts` 独立重算。最好值为 $I/q^5=0.422$（$q=5$）、$0.299$（7）、$0.219$（9）、$0.166$（11），2+2 四边形数全部为 0。9b 中随机 $\alpha$ 的对应值为 $0.38,0.25,0.18,0.13$–$0.15$，高约 10–20%，但量级相同，且同样随 $q$ 下降。所以 $\alpha_0$ 只否定了局部引理，**不是** 2+2 的 $q^6$ 反例。

### 4.3 齐次高秩例子 $\alpha_Q=b^2-ae$

**命题 4.1（已证）。** 对 Heisenberg 平移 $\tau$，$\alpha_Q\circ\tau=\alpha_Q+2c\,b-(ct+d)\,a+c^2$。因此 $\mathcal F_{\alpha_Q}$ 的每个基点闭合图 $G_{X_0}$ 都同构于原点处的 $G_O$。

*证明。* 直接展开 $(b+c-at)^2-a(e-2tb-tc+t^2a+d)$ 即得。差项是 $a,b,1$ 的仿射组合，可以由 $K^4$ 的仿射变换 $z\mapsto z+\lambda y+\mu w+\nu x$ 实现：$z+\mu w$ 把 $c$ 变为 $c+\mu b$，$z+\lambda y$ 把 $c$ 变为 $c+\lambda a$。这些变换把 $\mathcal F_\alpha$ 映为 $\mathcal F_{\alpha+\lambda a+\mu b+\nu}$，保持四边形，并把原点的提升映为原点的提升。再结合 9b 定理 D 证明中的 Heisenberg 平移即可。$\square$【数值：census 中 $e(G_{X_0})$ 在全部基点上为常数】

**命题 4.2（已证）。** 对 $\alpha_Q$，$G_O\cong(q-1)^2K_{q-2}\sqcup2(q-1)^2K_1$，$\alpha(G_O)=3(q-1)^2$。因此
$$\iota^{2+2}(\mathcal F_{\alpha_Q})\le\tfrac32q^4(q-1),\qquad\iota^{\rm pair}(\mathcal F_{\alpha_Q})\le3q^4(q-1).$$

*证明。*
1. **标号。** 原点处 $b_0\equiv0$，$B(v)=\alpha_Q(m,r,-ru)=r^2+mru$，所以 $\kappa_v=-r(r+mu)$，$\lambda_v=-(r+mu)=-su$（用 $m=s-r/u$）。记 $\sigma=su$。
2. **团边。** 团内 $u$ 相同、$s$ 互异，所以 $\lambda$ 互异，团边全部不保留。
3. **四时刻边。** $b_0\equiv0$ 时保留当且仅当 $\sigma=\sigma'$。此时 $s'-s=\delta$ 化为 $\delta=\sigma(1/u'-1/u)$。记 $\rho=r-\sigma$、$\theta=u/u'$。在已有 $\sigma=\sigma'$ 的前提下，乘以 $(ru-r'u')\theta\ne0$ 后，保留条件等价于
   $$\rho'(\rho+\sigma)\theta^2-\big(\sigma(\rho+\rho')+2\rho\rho'\big)\theta+\rho(\rho'+\sigma)=0 .$$
   $\theta=1$（$u=u'$）是一个根，不对应边。另一根是 $\theta^*=\rho r'/(\rho' r)$。
4. **孤立点。** $\sigma=0$ 时 $\theta^*=1$。$\sigma\ne0$、$r=\sigma$ 时 $\rho=0$，$\theta^*=0$。两种情形都没有保留边，共 $2(q-1)^2$ 个孤立点。
5. **团。** 其余顶点按 $I=ur/(r-\sigma)$ 分类：$\theta=\theta^*$ 等价于 $I=I'$。固定 $\sigma\ne0$ 与 $I\ne0$，$r$ 取 $K\setminus\{0,\sigma\}$，$u=I(r-\sigma)/r$ 两两不同。可以验证这些点两两满足引理 1.1 的边条件：$u\ne u'$，$r\ne r'$，$ru-r'u'=I(r-r')\ne0$，$\delta=\sigma(1/u'-1/u)\ne0$。所以每类是 $K_{q-2}$，共 $(q-1)^2$ 类。
6. 于是 $\alpha(G_O)=2(q-1)^2+(q-1)^2$。不等式由 9b 定理 C(c) 与命题 4.1 得到。$\square$

【数值：[round10a_fixed.py](../experiments/round10a_fixed.py) 用 ILP 逐分量求精确独立数，$q=5,7,9,11$ 都得到 $3(q-1)^2$，分量大小只有 1 与 $q-2$；同一程序对 v5 复现 round6 的 $40,96,216,390$】

**注（已证）。** $\alpha_Q$ 是二次型，其混合二阶差分为 $2\mathcal B(v(t),v(u))=-(t-u)^2\ne0$，所以每个两时刻块的列差都是 $y$ 的非常值仿射函数，$|D|\equiv q$，定理 A 不给信息。【数值：9b 的 `block_D_stats` 在 $q=5,7,9,11$ 上 $|D|$ 只取 $q$，定理 A 的界为 $0.40$–$0.46\,q^6$，劣于平凡界】另一方面，$\alpha_Q$ 在每个基点上的星都是平面的（$b_0$ 仿射），所以定理 1 的局部反例在局部上对它可行；但真实标号 $\lambda=-su$ 不是束标号。这个例子说明**有用的信息全部在"标号来自同一个 $\alpha$"之中**。

$\mathcal F_{\alpha_Q}$ 上的 2+2 搜索（数值）：每个 $q$ 三个随机初值，最好值为 $I/q^5=0.893,0.909,0.918,0.925$（$q=5,7,9,11$），2+2 四边形数为 0（独立重算）。它们都低于命题 4.2 的界 $\frac32q^4(q-1)/q^5=1.20,1.29,1.33,1.36$。这高于 round9b 表 1 中所有随机初值的结果，也略高于 v5、K2 的构造值 $(q-1)/q$。所以命题 4.2 的界至多差常数因子 $1.5$。

**更一般的齐次族（已证）。** $\alpha=c_1\alpha_Q+c_2e+(\text{$a,b,1$ 的仿射组合})$ 都满足命题 4.1 的平移规律。
- $c_1\ne0$ 时，原点处 $\lambda=u(c_2-c_1s)$。经剪切 $s\mapsto s-c_2/c_1$（原点稳定子中的 $a\mapsto a+c$）化为 $\alpha_Q$ 的情形，所以 $\alpha(G_O)=3(q-1)^2$。
- $c_1=0$ 时 $\alpha$ 是 $K$ 仿射的，由 9b 推论 A1 处理。

## 5. 判决

1. **（已证）局部引理在 9b 定理 D 的形式下为假。** 对一切奇 $q\ge5$，$\mathrm{LL}(q)=q(q-1)^2$。反例是显式的（超平面束标号），并由某个整体 $\alpha$ 实现。它在 $K^4$ 中经两套独立代码核对。任何"对标号一致"的论证（谱、$\vartheta$、LP、熵、容器）都不可能给出 $o(q^3)$。
2. **（数值）固定星标号也救不了松弛。** $\vartheta=\mathrm{LP}=|V|$ 对非仿射 $b_0$ 也成立（$q\le7$）。真实的 $\mathrm{LL}(q;b_0)$ 可能是 $O(q^2\log q)$（猜测 3.3），但需要组合证明。而且由于 $\alpha_Q$ 型的场在每点都有平面星，这一细化不足以处理 2+2。
3. **（已证）定理 1 不给出 $\iota^{2+2}$ 的任何下界。** 它只控制单个基点的局部图。对齐次场（v5、$\alpha_Q$、$\mathbb F_p$ 仿射），定理 C 用真实标号仍给出 $O(q^{11/2})$ 或 $O(q^5)$，其中 $\alpha_Q$ 是新得到的。
4. **（猜测）缺口的正确表述**是耦合量 $\mathrm{CL}(\alpha)=o(q^3)$ 对一切 $\alpha$ 成立。它等价于：不存在 $\alpha$，使得正比例的基点上 $G_{X_0}$ 有 $\Omega(q^3)$ 的独立集。已知的值：$\alpha_Q$ 为 $3(q-1)^2$（命题 4.2），v5 为 $(q-1)\alpha(\mathrm{Cay})$（round6），随机 $\alpha$ 的单基点退火值约 $1.6\log q\,(q-1)^2$（9b）。

## 6. 下一步

1. **单基点稳定性（目标：已证）。** 证明：若 $\alpha(G[b_0,B])\ge\varepsilon|V|$，则存在 $S\subseteq K$，$|S|\ge c(\varepsilon)q$，使得
   - $b_0|_S$ 仿射，即提升星在 $S$ 上共面；
   - 星斜率在 $S$ 中的大部分顶点上，$\lambda$ 是束标号 $\lambda=\pi(s)+\beta/u$（$\pi$ 为单射）。

   先做数值：$q=11$–$17$ 时把束标号与随机标号混合作为初值，看退火能否越过 $A(b_0)(q-1)^2+O(q^2\log q)$。注意（数值，[round10a_colorings.py](../experiments/round10a_colorings.py)）：$\alpha(\bar G)=(q-1)^2$，但在 $q=5,7$ 时 $\bar G$ 还有**不是**星类 $\{s=\text{常数}\}$ 的最大独立集（ILP 精确）。所以 $b_0\equiv0$ 的满标号不只 $\lambda=\pi(s)$ 一型，稳定性陈述中的"束标号"需要换成"$\bar G$ 的真 $q$-染色"，并先把这些染色分类。
2. **整体刚性（目标：已证）。** 一条线 $L$ 对每个以 $L$ 为"第二条线"的基点 $\bar X$（$L$ 与接触平面 $\pi_{\bar X}$ 交于星点）都给出一个束标号的预测值 $\alpha(L)=-b_{\bar X}(L)\,\pi_{\bar X}(\cdot)+(\text{仿射})$。要证明：一个 $\alpha$ 不能在 $\varepsilon q^3$ 个基点上同时满足这些预测的 $\varepsilon$ 比例。这是一个关于直线与接触平面的代数计数问题，可以先在 $q=7,9$ 上对整体 $\alpha$ 直接退火 $\mathrm{CL}(\alpha)$（$q^3$ 个变量，每步用局部图增量更新）以检验。
3. **扩展齐次族。** 刻画满足 $\alpha\circ\tau-\alpha\in\mathrm{span}\{1,a,b\}$（对一切 $\tau$）的 $\alpha$，即 $\mathcal F_\alpha$ 在 Heisenberg 作用下"齐次"的斜率场。对这些 $\alpha$，$\mathrm{CL}(\alpha)=\alpha(G_O)$ 是单个固定图的独立数，可以用命题 4.2 的方法逐个计算。

## 7. 核验记录

| 段 | 内容 | 脚本 |
|---|---|---|
| K1 | 闭合图暴力构造 vs 9b（$q=5,7,9$） | `round10a_graph.py` |
| K2 | $(u,r,s)$ 坐标下的团、匹配、平移 $\delta$、交点时刻（$q=5$–$13$） | 同上 |
| K3 | $\lambda$ 形式的保留规则与 $\gamma\delta=1/u-1/u'$（$q=5$–$11$） | 同上 |
| K4 | 定理 1 的标号无保留边（$q=5$–$23$，含 $q=9$，含随机仿射 $b_0$） | 同上 |
| K5 | $K^4$ 精确：$\mathcal F_{\alpha_0}$ 无过原点提升的四边形；$H$ 公式 vs $K^4$ 计数 | 同上；`round10a_graph.py dumps` 生成标号文件后另用 `round9b_local_check.py` |
| Θ | 固定 $b_0$ 的 $\vartheta$、$\vartheta'$（特征块分解，SCS） | `round10a_theta.py` |
| ILP | $q=5$ 满标号可行性与最大标号独立集（$q=7$、$b_0=s^2$ 写稿时仍在运行） | `round10a_full.py` |
| A | 固定 $b_0$ 的退火下界及 $H$ 公式复核 | `round10a_local.cpp`、`round10a_anneal.py` |
| G | 全部基点的四边形普查；$\mathcal F_{\alpha_0}$、$\mathcal F_{\alpha_Q}$ 上的 2+2 搜索与复核 | `round10a_global.py`（调用 `round9b_search`、`round9b_verify.pair_counts`） |
| Q | $\alpha_Q$ 的 $G_O$ 精确独立数；v5 复现 | `round10a_fixed.py` |
| C | $\alpha(\bar G)$ 与非星类最大独立集（$q=5,7$；$q=9$ 在 200 秒时限内未解出，无结论） | `round10a_colorings.py` |
| D | $\alpha_Q$ 的 $|D|$ 分布与定理 A 的界 | `round10a_global.py thmA`（调用 `round9b_bounds.block_D_stats`） |

优先复核：
- 引理 1.1 中 $\delta$ 的推导（团对之间是平移）；
- 引理 1.2 中 $u-w$、$u'-w$ 的化简，以及 $\Phi_\beta$ 不变性推出的 $\gamma\delta$ 恒等式；
- 定理 1 几何证明中"$L(v)\subset H_s$"一步；
- 命题 4.2 中二次方程的展开与 $I$ 类内两两相邻；
- 命题 4.1 的平移公式及仿射变换保持原点提升。
