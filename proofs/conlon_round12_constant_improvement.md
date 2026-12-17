# Conlon 第十二轮 · 常数改进 $M_4(q)\le(1-c)q^4$：五边形对应、文献与两道障碍

2026-12-17。新里程碑是对某个绝对常数 $c>0$ 证明 $M_4(q)\le(1-c)q^4$。已知最好的是[折线界](conlon_path_bounds.md)的 $q^4+3q^3+O(q^2)$。**本轮没有证明这个里程碑。** 本稿做了四件事：

1. 把"平凡界取等 ⇒ 近似广义五边形"写成带显式误差的定理；
2. 核查文献；
3. 给出两道障碍：谱松弛可行，仿射一阶统计不起作用；
4. 把平移不变的一类精确归约为一个二维问题。

脚本为 `experiments/round12_*.py`，输出在 [2026-12-17-round12.txt](../notes/checks/2026-12-17-round12.txt)。环境为 `~/miniconda3/envs/owl/bin/python`。

**标签。** 每条断言恰带一个标签：

- 【已证】：本稿给出完整证明，待独立复核；
- 【候选证明】：证明完整但依赖未复核的仓库稿件，或常数未仔细核对；
- 【数值】：有限计算；
- 【猜测】：启发或元判断。

## 0. 结论

1. **对应基本正确，但要改两处。** 设 $M\ge(1-\varepsilon)q^4$。
   - 点度的 $L^2$ 偏差、没有两步路的有序点对比例、没有中间线的有序线对比例，都是 $O(\varepsilon)+O(1/q)$【已证，定理 2.1】。
   - 一对点有至少两条两步路的比例对**任何**无四边形族都是 $O(1/q)$，与 $\varepsilon$ 无关【已证】。
   - 三角形不是由取等"迫使"可忽略的。它们总是只影响 $q^3$ 项，而 $T/I$ 可取 $[0,1]$ 中任意值，取等对此没有约束【已证】。
2. **超额与 $3q^3$。** 精确广义五边形 $\mathrm{GP}(q-1,q-1)$ 有 $q^4-3q^3+4q^2-2q+1$ 个点。即使在 $\varepsilon=0$、点正则、无三角形的极端情形，每点也有恰好 $\delta=3q^3-4q^2+2q-1$ 个点到达不了。$3q^3$ 修正项一半来自这个 Moore 超额（$+\tfrac32q^3$），一半来自三角形（$+\tfrac32q^3$）【已证】。
   - 因此 Feit–Higman 本身连 $\varepsilon=0$ 的情形都不覆盖。
   - $q=3,4$ 时这样的精确对象确实存在：$K_3(m^2+c^2)$ 有 81 条线，$K_4(mb)$ 有 256 条线，都是点正则、$T=0$、无四边形【数值】。任何证明都必须用到 $q$ 大。
3. **文献（§4）。** 找到的定理都推不出 $M_4\le(1-c)q^4$。
   - 对平衡的二部图，围长 10 的 Moore 界的首项常数改进未见于文献【猜测：据检索未知】。
   - 已知的改进都是加性的（Bannai–Ito、Garbe 2026，后者明确说方法不适用于偶围长），或是在线长为常数的不平衡区（de Caen–Székely、Conlon–Fox–Sudakov–Zhao）。
   - 度–直径问题的类比 $\mu_4=\liminf n_{\Delta,4}/\Delta^4$ 只知道 $\ge1/4$。
4. **障碍一：谱（§5）。** 取等迫使点图特征值聚集在 $\theta_\pm\approx q\varphi,\ -q/\varphi$ 附近：除 $O(\sqrt\varepsilon+q^{-1/2})$ 比例外，都在 $\max(\varepsilon,1/q)^{1/4}q$ 邻域内，典型偏差约为 $\sqrt\varepsilon q$，权重约为 $0.276:0.724$【已证】。
   - Feit–Higman 的矛盾只来自重数的整性，即 Galois 共轭迫使 $f=g$。实参数满足 Krein 条件和绝对界【已证（渐近）+数值】。
   - 对 $\varepsilon=0$ 的点正则无三角形情形，矩到 4 阶加上所有长度 3、4 的非负矩阵迹不等式所成的 LP 在 $q=3$ 到 $10^8$ 的每个受检 $q$ 都可行，有 60 位精度的五原子见证【数值】。
   - 典型的 $|p(\lambda)|$ 在 $\varepsilon>0$ 时约为 $\sqrt\varepsilon q^2$，在 $\varepsilon=0$ 时约为 $\sqrt3q^{3/2}$。行列式型的整性论证只在总缺陷 $\lesssim q^4$ 时才有用【已证（计算）；"无法鲁棒化"为猜测】。
5. **障碍二：仿射一阶统计（§6）。**
   - 超平面二阶矩有精确恒等式，近等号下每片约有 $q^2\pm O(q^{3/2})$ 条线，三维界 $2.47q^2$ 永不起作用【已证】。
   - v5 宿主的点度、线数、方向和切片统计都与五边形一致，它只在 $r$ 的二阶矩上不同（$q=5$ 时有 50000 个 $r=2$ 的点对）【数值】。
   - 所以证明必须是 $r$ 的方差下界，即[第七轮 §2.4](conlon_round7_random_side.md) 的障碍【猜测（元判断）】。
6. **最强的已证结论。**
   - 定理 2.1：定量的近似五边形结构，点侧和线侧都有。
   - 定理 5.1：谱聚集。
   - 命题 7.2：在二维平移子群 $W$ 下不变的族，等价于双变量斜率宿主的满纤维子族，有显式的和乐判据。里程碑在这一类上等价于 $|S|\le(1-c)q^2$。

## 1. 记号与精确恒等式

固定无四边形族 $\mathcal L$，$|\mathcal L|=M=uq^4$，$N=q^4$。记号如下：

- $d_X$ 为点度，$\bar d=uq$，$V=\sum_X(d_X-\bar d)^2$；
- $P_2=\sum_Xd_X(d_X-1)=2I$；
- $r(X,Y)$ 计 $X\to Z\to Y$ 的两步路，要求两条线不同、三点互异；
- $Z_0=\#\{X\ne Y:r=0\}$，$\Psi=\sum_{r\ge3}\binom{r-1}2$；
- $T$ 为线三角形数，$\tau=T/I\in[0,1]$。

**引理 1.1【已证】。**
$$(q-1)^2P_2+Z_0+\Psi=N(N-1)+6(q-2)T,\qquad\text{即}\qquad a\,P_2+Z_0+\Psi=q^8-q^4,\quad a:=(q-1)^2-3(q-2)\tau. \tag{E}$$

*证明。* 对 $r\ge1$ 有 $r=1+\binom r2-\binom{r-1}2$。对所有有序对求和，再代入 $\sum r=(q-1)^2P_2$ 与 $\sum\binom r2=6(q-2)T$（[折线界 §2](conlon_path_bounds.md)，后者用到无四边形）。$\square$

【数值】所有无四边形样本的 (E) 都精确成立。有四边形的宿主中，$6(q-2)T$ 须换成 $\sum\binom r2$。

由 $P_2=u^2q^6-uq^5+V$，(E) 可写成
$$a\,V+Z_0+\Psi=q^8-q^4-a(u^2q^6-uq^5),\qquad q^2-5q+7\le a\le(q-1)^2. \tag{1.1}$$
三角形只通过 $a$ 进入，影响 $q^{-1}$ 阶。

## 2. 近等号结构定理

**定理 2.1【已证】。** 设 $q\ge q_0$，$M\ge(1-\varepsilon)q^4$。由折线界，$u\le1+3/q+O(q^{-2})$。令 $\eta_q=(5u^2+u)/q=(6+o(1))/q$。

(a) $aV+Z_0+\Psi\le(2\varepsilon+\eta_q)q^8$。

(b) **点度。** $V\le(2\varepsilon+O(1/q))q^6$，且
$$\frac1N\sum_X\Big(\frac{d_X}q-1\Big)^2\le2\varepsilon+\varepsilon^2+O(1/q).$$
所以 $|d_X-q|\ge\eta q$ 的点所占比例至多 $(2\varepsilon+\varepsilon^2+O(1/q))/\eta^2$。

(c) **可达性。** $Z_0\le(2\varepsilon+O(1/q))q^8$。至少 $1-\sqrt{2\varepsilon+O(1/q)}$ 比例的点 $Z$，各自到达不了的点不超过 $\sqrt{2\varepsilon+O(1/q)}\,q^4$。

(d) **唯一性，与 $\varepsilon$ 无关。** 对任何无四边形族，
$$\#\{r\ge2\}\le\sum\tbinom r2=6(q-2)T\le3(q-2)P_2\le(3+o(1))q^7,$$
且这些点对上的路径总数 $\sum_{r\ge2}r\le12(q-2)T$。所以 $\#\{r=1\}\ge(1-2\varepsilon-O(1/q))q^8$。

(e) **线侧。** 取 $U=\{X:d_X\le2.5q\}$，令 $s_U(A,B)$ 为与 $A,B$ 交于 $U$ 中两个不同点的中间线数。至多 $(15\varepsilon+O(1/q))q^8$ 个有序线对 $A\ne B$ 满足 $s_U=0$，至多 $O(q^7)$ 个满足 $s_U\ge2$。

(f) **三角形。** 除 $T\le I\le(\tfrac12+O(1/q))q^6$ 外，取等对 $T$ 没有约束。式 (E) 中 $T$ 只改变 $q^{-1}$ 阶系数。

*证明。*

(a) 由 (1.1)，并用 $a\ge q^2-5q+7$ 和 $u\ge1-\varepsilon$，有 $1-u^2\le2\varepsilon$，其余项给出 $\eta_q$。

(b) $V\le(2\varepsilon+\eta_q)q^8/a$。另有 $\sum(d_X-q)^2=V+N(u-1)^2q^2$，而 $(u-1)^2\le\max(\varepsilon,4/q)^2$。

(c) 第一句由 (a) 直接得到；第二句对每点的不可达数用 Markov 不等式。

(d) 当 $r\ge2$ 时 $1\le\binom r2$ 且 $r\le2\binom r2$。再用 $T\le I=P_2/2$（[折线界 §1](conlon_path_bounds.md)）。

(e) 用[折线界 §3](conlon_path_bounds.md) 的两条恒等式：
$$\sum_{A\ne B}s_U=\sum_Lg_L^2-\sum_{X\in U}d_X(d_X-1)^2,\qquad \sum\tbinom{s_U}2\le6(D-2)T_U,\quad D=2.5q.$$
对 $d_X>2.5q\ge2\bar d$ 有 $d_X-\bar d\ge0.52d_X$，所以 $\sum_{d>2.5q}d^2\le3.7V$。于是
$$S_U=\sum_{X\in U}d_X(d_X-1)\ge(1-7.4\varepsilon-O(1/q))q^6.$$
Cauchy 给出 $\sum g_L^2\ge S_U^2/M\ge(1-14.8\varepsilon-O(1/q))q^8$。两个扣除项分别至多 $2.5qS_U$ 和 $7.5qS_U$，都是 $O(q^7)$。最后与 $M(M-1)\le(1+O(1/q))q^8$ 比较。$\square$

**注。** (b)(c) 对 $\varepsilon$ 是线性的。这是正确的量级：点度恒为 $(1-\varepsilon)q$ 的族就有 $Z_0\approx2\varepsilon q^8$【已证，直接计算】。

## 3. 与精确五边形比较

### 3.1 参数

**命题 3.1【已证；sympy 核对】。** 假设存在 $\mathrm{GP}(s,s)$，$s=q-1$。它的共线图是 $\mathrm{SRG}(v,k,\lambda,\mu)$，参数为
$$v=q^4-3q^3+4q^2-2q+1,\qquad k=q(q-1),\qquad\lambda=q-2,\qquad\mu=1.$$
非平凡特征值是 $x^2-(q-3)x-(k-1)$ 的两根。其判别式为 $5(q-1)^2$，所以
$$\theta_+=(q-1)\varphi-1,\qquad\theta_-=-(q-1)/\varphi-1 .$$
重数满足 $f-g=-\tfrac{\sqrt5}5q(q-1)(q-2)^2$，而 $f,g$ 为整数，故只在 $q=2$（普通五边形）时可能，$q\ge3$ 时矛盾。这就是 $n=5$ 的 Feit–Higman。$f/v\to\tfrac12-\tfrac{\sqrt5}{10}=0.27639\ldots$

### 3.2 对应表

| 五边形性质 | AG(4,q) 近等号版本（定理 2.1） | 误差 |
|---|---|---|
| 每点 $t+1=q$ 条线 | $d_X/q$ 的 $L^2$ 偏差 | $2\varepsilon+\varepsilon^2+O(1/q)$ |
| 不共线点恰有一条两步路（$\mu=1$） | $\#\{r=1\}\ge(1-2\varepsilon-O(1/q))q^8$ | 同左 |
| 点图直径 2 | $Z_0\le(2\varepsilon+O(1/q))q^8$ | 同左 |
| 线对偶 | $s_U$ 的版本 | $15\varepsilon+O(1/q)$ |
| 围长 10（无 $C_6$） | 允许三角形，影响 $O(1/q)$ | 与 $\varepsilon$ 无关 |
| $v=q^4-3q^3+\dots$ | $v=q^4$，每点超额 $\approx3q^3$ | 相对 $3/q$ |

所以对应在首项正确，这一点【已证】。但精确对象不是五边形，而是带超额的 $(q,q)$-双正则围长 10 二部图：

**命题 3.2【已证】。** 若 $\mathcal L$ 无四边形、无三角形且 $d_X\equiv q$，则 $M=q^4$。点图是 $q(q-1)$-正则的。令
$$A_2:=A^2-(q-2)A-kI,\qquad B:=J-I-A-A_2 .$$
则 $A_2$ 和 $B$ 都是 0/1 矩阵，$A_2$ 为 $q(q-1)^3$-正则，$B$ 为 $\delta$-正则，$\delta=3q^3-4q^2+2q-1$。

*证明。* 不相邻时 $(A^2)_{XY}=r(X,Y)\in\{0,1\}$。相邻时为 $(q-2)+r$，而 $r=0$，否则有三角形。对角元为 $k$。$\square$

### 3.3 $3q^3$ 的含义【已证；sympy】

- 平凡界给出 $u_{\max}=1+3/q+6/q^2+O(q^{-3})$。
- 只禁三角形时为 $1+\tfrac3{2q}+O(q^{-2})$。
- 点正则的围长 10 Moore 计数 $d(d-1)(q-1)^2+d(q-1)+1\le q^4$ 给出 $d\le q+\tfrac32+O(1/q)$。

所以 $q^4$ 之上的 $3q^3$ 中，$\tfrac32q^3$ 是"线上只有 $q-1$ 个新点"造成的 Moore 超额，$\tfrac32q^3$ 是三角形允许 $r=2$ 而不耗费新点对造成的。两者都是低阶，与常数改进无关。

### 3.4 小域对象【数值】

| 族 | $q$ | $M/q^4$ | $V/q^6$ | $Z_0/N^2$ | $r$ 分布 | $T$ | 无 $C_4$ |
|---|---|---|---|---|---|---|---|
| $K_3(m^2+c^2)$ | 3 | 1.000 | 0 | 0.700 | 全为 1 | 0 | 是 |
| 红队 96 线 | 3 | 1.185 | 0.027 | 0.550 | 2808 个 1，108 个 2 | 18 | 是 |
| $K_4(mb)$ 全宿主 | 4 | 1.000 | 0 | 0.576 | 全为 1 | 0 | 是 |
| 红队 272 线 | 4 | 1.063 | 0.012 | 0.506 | 全为 1 | 0 | 是 |
| 接触弧 425 | 5 | 0.680 | 0.010 | 0.785 | 全为 1 | 0 | 是 |
| v5 宿主 | 5 | 1.000 | 0 | 0.615 | 100000 个 1，50000 个 2 | 0 | 否 |
| 接触弧 1470 | 7 | 0.612 | 0.004 | 0.786 | 全为 1 | 0 | 是 |
| v5 宿主 | 7 | 1.000 | 0 | 0.580 | 各 1210104 个 1 和 2 | 0 | 否 |
| 2120 | 8 | 0.518 | 0.002 | 0.843 | 全为 1 | 0 | 是 |
| 3078 | 9 | 0.469 | 0.002 | 0.866 | 全为 1 | 0 | 是 |
| 8228 | 11 | 0.562 | 0.001 | 0.780 | 全为 1 | 0 | 是 |

要点如下。

- 构造中 $r\le1$ 处处成立。
- $q\ge5$ 的无四边形记录远离五边形，$Z_0/N^2\approx0.78$–$0.87$。
- $q=3,4$ 时 $M\ge q^4$ 的对象存在。这与 $q^4+3q^3$ 的松弛一致：$q=4$ 时 Moore 球只有 121 个点，$v=256$ 相对超额很大，这不是五边形的迹象。
- 小 $q$ 不说明渐近，此处不作解读。

## 4. 文献核查

检索约 10 次。另外读了 [Garbe 2026](https://arxiv.org/abs/2611.26037) 的结论节、[Miller–Širáň 综述](https://www.combinatorics.org/ds14) §3.3.1、[Bodwin 等](https://arxiv.org/abs/2212.11944)附录 A.3。

1. **Feit–Higman**（J. Algebra 1 (1964) 114–131）及 Kilmoyer–Solomon 的第二证明：厚的有限 $n$ 边形只有 $n\in\{2,3,4,6,8\}$。$n=5$ 的情形就是 §3.1 的整性论证，是精确定理，没有稳定性版本。检索"stability / approximate Feit–Higman"无结果。
2. **加性改进。**
   - Moore 图与 Bannai–Ito（1973/1981）、Damerell：超额或缺陷为 1、2 的不存在性。
   - **Garbe，arXiv:2611.26037（2026）**：围长 7 时 $n(d,3)\ge m(d,3)+(1-o(1))d/8$，围长 11 时超额为 $\Omega(d^{3/5})$，直径 3、5 的缺陷也有类似界。方法是谱聚集加上 $\det(2A+I)$ 为奇数的整性。
   - 其结论节写道："We do not expect our method to apply to even girth"。理由是偶围长时对应的整数是 $\det A$，没有东西迫使它非零（广义四边形和六边形本身就有特征值 0）。围长 10 时多项式根为 $\pm\varphi\sqrt z,\pm\varphi^{-1}\sqrt z$。
   - 这些都是加性改进，与常数比例的改进相差很远。
3. **不规则 Moore 界。**
   - Alon–Hoory–Linial（Graphs Combin. 2002）：无长度 $\le2k$ 圈的 $n$ 点图至多 $\tfrac12(n^{1+1/k}+n)$ 条边。
   - Hoory（JCTB 2002）的二部版本按两侧平均度给出 Moore 下界（据记忆引用）。
   - 用在本问题上只重现平凡界。
4. **Lam–Verstraëte**（EJC 12 (2005) N5）：$\mathrm{ex}(n,\{C_4,\dots,C_{2k}\})\le\tfrac12n^{1+1/k}+O(n)$，不禁奇圈，$k\in\{2,3,5\}$ 时渐近紧。$k=4$ 没有紧性，也没有常数改进。
5. **偶圈 Turán。**
   - Bondy–Simonovits、Verstraëte、Pikhurko（$(k-1)n^{1+1/k}$）、Bukh–Jiang、He 的常数都远大于 Moore 常数。
   - $\mathrm{ex}(n,C_8)=\Theta(n^{5/4})$ 是否成立仍未知，只有 $k=2,3,5$ 已知。
   - 正是这一点使 Conlon 猜想有意义：$M_4\asymp q^4$ 会给出这样的图。
6. **不平衡区的 Moore 改进。**
   - de Caen–Székely 用 Ruzsa–Szemerédi 改进了 $\gamma\gamma(n,p,6)$。
   - Conlon–Fox–Sudakov–Zhao（J. London Math. Soc. 2021）证明 $r$ 一致、围长 $>5$ 的超图有 $o(n^{3/2})$ 条边。按 [Bodwin 等](https://arxiv.org/abs/2212.11944)附录 A.3，这给出 $\gamma\gamma(n,p,10)$（围长 $>10$）在特定不平衡参数下的改进；对其他奇数 $k$ 的类似改进是开放问题。
   - 两者都是线长为常数的情形，且是亚多项式改进。本问题线长 $q=n^{1/4}$、两侧平衡，并且只禁 $C_8$，不在其中。
7. **度–直径类比**（Miller–Širáň，EJC DS14v2 2013，§3.3.1）。$\mu_D=\liminf_\Delta n_{\Delta,D}/\Delta^D$ 中 $\mu_2=\mu_3=\mu_5=1$（Delorme，借助广义多边形），对 $D=4$ "only know that $\mu_4>1/4$"。即与五边形对应的直径情形连下界都不紧，上界也没有常数改进。
8. **谱 Moore 界。** Nozaki 的 LP 界，以及 Cioabă–Gupta–Nozaki–Xiang（arXiv:2512.09680）关于 Moore polygons 的工作，都需要第二特征值假设。Damerell–Georgiacodis 证明直径 $\ge6$ 的 Moore polygon 不存在。我们的族没有这样的特征值上界，§5 表明聚集中心 $\varphi q$ 本身不构成矛盾。
9. **Conlon 2011.11064 的后续。** 未找到推进 $o(q^4)$ 或常数改进的文献。

**结论【猜测：基于检索】。**

- 没有现成定理推出里程碑。
- "平衡二部、线长 $q$、围长 10（或只禁 $C_8$）的 Moore 界常数改进"在一般图论中似乎未知，所以本问题不能靠引用解决。
- 即便一般图论版本为真，它也强于我们需要的结论：它会同时排除 AG(4,q) 之外的抽象对象。

## 5. 障碍一：谱聚集与可行松弛

### 5.1 聚集

**定理 5.1【已证；重数部分为候选证明（常数未细算）】。** 在定理 2.1 的假设下，令 $k=q(q-1)$，$p(x)=x^2-(q-2)x-(k-1)$，其两根为 $\theta'_\pm=\tfrac12\big((q-2)\pm\sqrt{5q^2-8q}\big)=\theta_\pm+O(1)$。

(i) 有矩阵恒等式 $A^2-(q-2)A-(k-1)I-J=E$，其中 $E_{XX}=(q-1)(d_X-q)$，$E_{XY}=r(X,Y)-1$。由此
$$\|E\|_F^2\le(4\varepsilon+\varepsilon^2+O(1/q))q^8 .$$

(ii) 由 Hoffman–Wielandt（比较 $p(A)$ 与 $J$ 的谱），除一个特征值外，
$$\sum_i p(\lambda_i)^2\le\|E\|_F^2 .$$
因而到 $\{\theta'_\pm\}$ 距离超过 $\eta q$ 的特征值占比至多 $(3.2\varepsilon+0.8\varepsilon^2+O(1/q))/\eta^2$（$\eta\le1$）。

(iii) 取 $\eta=\max(\varepsilon,1/q)^{1/4}$。用 $\operatorname{tr}A=0$ 及 $\sum\lambda^2=(q-1)qM$ 控制聚集外的部分，得 $\theta'_+$ 一侧的重数为
$$\frac{m_+}N=\frac1{\sqrt5\varphi}+O\big(\max(\varepsilon,1/q)^{1/4}\big),\qquad\frac1{\sqrt5\varphi}=0.2764 .$$

*证明。*

(i) 逐项计算；$\sum_{r\ge2}(r-1)^2\le\sum r(r-1)=12(q-2)T$，再用定理 2.1。

(ii) 当 $t:=\operatorname{dist}(\lambda,\theta'_\pm)\le g/2$，$g=\sqrt{5q^2-8q}$ 时，$|p(\lambda)|\ge tg/2$。

(iii) 聚集外的特征值之和，用 Cauchy 控制为 $\sqrt{\rho N\operatorname{tr}A^2}=O(\sqrt\rho q^5)$，其中 $\rho$ 为 (ii) 中的比例。$\square$

**一致性。** $m_\pm$ 的主值也满足 $\operatorname{tr}A^2$ 和 $\operatorname{tr}A^3$ 的主项：$m_+\theta_+^2+m_-\theta_-^2\approx Nq^2(\varphi+\varphi^{-1})/\sqrt5=Nq^2$。所以前几阶迹不产生矛盾【已证（计算）】。

### 5.2 实松弛满足 Krein 条件【已证（渐近）+数值】

对命题 3.1 的实参数（$f,g$ 不取整）：

- Krein 条件 $(\theta_++1)(k+\theta_++2\theta_+\theta_-)\le(k+\theta_+)(\theta_-+1)^2$ 及其对偶都成立：主项分别为 $-\varphi q^3\le\varphi^{-2}q^4$ 和 $q^3/\varphi\le\varphi^2q^4$。
- 绝对界 $v\le f(f+3)/2$ 成立。
- 在 $q=3..59$ 以及 $101,257,1009,2003$ 上逐一核对，无一失败。

所以 Feit–Higman 的矛盾**只**来自整性加 Galois 对称。

### 5.3 $\varepsilon=0$ 正则无三角形情形的 LP【数值】

变量是 $A$ 在 $\mathbf 1^\perp$ 上谱测度的非负权，总质量 $N-1$。约束如下：

- 矩 $0..4$ 固定：$\operatorname{tr}A=0$，$\operatorname{tr}A^2=Nk$，$\operatorname{tr}A^3=Nk(q-2)$，$\operatorname{tr}A_2^2=Nq(q-1)^3$；
- 支撑满足 $|a_2(\lambda)|\le q(q-1)^3$，$|b(\lambda)|\le\delta$；
- 对所有长度 3、4 且次数 $>4$ 的循环词 $P_1\cdots P_m$（$P_i\in\{A,A_2,B\}$），以及 $A^5,A_2^5,B^5$，要求迹 $\ge0$。

次数 $\le4$ 的词的迹由矩确定。例如由 $B\circ A^2=0$ 恰有 $\operatorname{tr}(A^2B)=0$。若把它们当作不等式放入 LP，浮点误差会造成假的"不可行"，这是本轮的一个陷阱，已排除。

结果：

- 网格 LP 加 60 位精度重新加权后，$q=3,4,5,7,8,9,11,13,17,23,31,47,64,101,127,199$ 全部得到可行见证。
- $q\ge401$ 时网格 LP 因条件数报告"不可行"，这不是证书。
- 改用见证族 $\{\theta_-+o_1\sqrt q,\ \theta_-+o_2\sqrt q,\ c\sqrt q,\ \theta_++o_3\sqrt q,\ \theta_++o_4\sqrt q\}$，偏移取自 $q=199$ 的解，权由矩方程精确解出。它在 $q=199,401,1009,4001,10007,100003,10^6+3,10^8+7$ 都满足全部约束，最差相对迹 $\ge0.99$，并且中间原子的权约为 $2.6/q$，对应超额 $\delta$。
- $q=3,4$ 的可行性与实际对象 $K_3(m^2+c^2)$、$K_4(mb)$ 的存在一致。

**含义【猜测】。** 二阶路径结构加上非负性，即使在没有任何误差的情形也排除不了对象。鲁棒的 Feit–Higman 需要非谱输入。

### 5.4 为何整性不能鲁棒化

【已证（计算）】$\varepsilon>0$ 时 $\sum p(\lambda_i)^2\approx4\varepsilon q^8$，分摊到 $q^4$ 个特征值，典型 $|p|\approx2\sqrt\varepsilon q^2$。$\varepsilon=0$ 时 $\sum_{\mathbf1^\perp}b^2=N\delta-\delta^2\approx3q^7$，典型 $|b|\approx\sqrt3q^{3/2}$。Garbe 型行列式论证需要多数 $|p(\lambda_i)|<1$，即总缺陷 $\lesssim q^4$，对应 $\varepsilon\lesssim q^{-4}$。

【猜测】在 AG(4,q) 中，连 $\varepsilon=0$ 的对象都带有 $3q^3$ 的超额，所以任何整性方法都到不了常数改进。

## 6. 障碍二：仿射一阶统计

**命题 6.1【已证；$q=3,5,7$ 数值核对精确相等】。** 设 $h=q(q^3+q^2+q+1)$ 为超平面数，$M_H=|\mathcal L\cap H|$，$\Pi=\sum_am_a(m_a-1)$。则
$$\sum_HM_H=M(q^2+q+1),\qquad\sum_HM_H^2=M(q^2+q+1)+q(P_2+\Pi)+M(M-1).$$

*证明。* 一条线在 $q^2+q+1$ 个超平面中。两条不同的共面线（相交或平行）张成一个平面，在 $q+1$ 个超平面中。两条异面线张成一个三维空间，只在 1 个超平面中。$\square$

展开 $(q^2+q+1)^2/h=1+\tfrac1q+O(q^{-2})$，主项 $qP_2$ 与 $M^2/q$ 抵消：
$$\sum_H(M_H-\bar M_H)^2=q(V+\Pi)-u^2q^6+O(q^5).$$
由 [Fourier 稿 (5a)](conlon_full_fourier_tail.md) 的 $\sum m_a^2\le q^6+2q^2M$【候选证明，该稿待复核】，近等号下 $M_H$ 的均方根偏差为 $O(q^{3/2})$，均值为 $\approx q^2$。所以每片的三维族只有三维极值的 $q^{-1}$ 量级，$M_3\le2.47q^2$ 不起作用【已证（在上述引用下）】。

片内的两步路比例：$\sum_H\sum_{X\in H}d^H_X(d^H_X-1)=(q+1)P_2$，平均每片约 $q^3$，而三维平凡上界为 $q^4$【已证】。

平面层面：每个平面平均约有 1 条线，含相交对的平面数至多 $I\approx q^6/2$，平面数约为 $q^6$。平面引理只通过 $T\le I$ 进入，影响 $O(1/q)$【已证】。

方向层面：$r\equiv1$ 迫使每个方向 $b$ 有
$$W_b:=\sum_{b\in\overline{a_1a_2}\setminus\{a_1,a_2\}}I_{a_1a_2}\approx q^4 .$$
v5 宿主（$M=q^4$，$d\equiv q$）满足上面所有一阶统计，但 $q=5$ 时 $r$ 有一半是 2【数值】。

**结论【猜测（元判断）】。** 已知的仿射输入（平面引理、切片界、平行类界、方向计数）在近五边形处都不紧，或只在 $q^{-1}$ 阶起作用。区别真实反例与宿主的只有 $r$ 的二阶矩，也就是 $C_4$ 计数本身。里程碑因此等价于在 Moore 区证明方差下界，这与第七轮 §2.4 的障碍相同，只是现在要求常数比例。

## 7. 可以精确化的子问题

**命题 7.1【已证】（缺陷形式）。** 令 $\mathcal D(\mathcal L)=aV+Z_0+\Psi$。若某个 $c>0$ 使所有 $M\ge(1-c)q^4$ 的无四边形族都有 $\mathcal D\ge cq^8$，则
$$u^2(1-5/q)\le1-c+O(1/q),$$
从而 $M\le(1-c/2+O(1/q))q^4$，里程碑成立。反向蕴含是平凡的（前提为空）。由定理 2.1(d)，$\Psi$ 与重路径只有 $O(q^7)$，所以缺陷必须来自点度不均（$q^2V$）或不可达点对（$Z_0$）。

**命题 7.2【已证】（$W$-不变族）。** 设 $W\le K^4$ 为二维子空间，$\mathcal L+w=\mathcal L$ 对一切 $w\in W$ 成立，且 $\mathcal L$ 无四边形。

(i) 过一点的两条线若方向 $a,a'\notin W$，则 $\mathrm{span}(a,a')\cap W=0$。过一点至多一条线的方向属于 $W$。

*证明。* 若 $0\ne w=\alpha a+\beta a'\in W$ 且 $\alpha\beta\ne0$，则 $\ell_1,\ell_2,\ell_1+w,\ell_2+w$ 是四边形，四个顶点为 $Z,\ Z+\beta a',\ Z+w,\ Z+\alpha a$。若 $a,a'\in W$，可取这样的 $w$。$\square$

(ii) 因此在商 $K^4/W\cong K^2$ 上，每条平面直线 $m$ 至多承载一个 $W$-轨道，即 $q^2$ 条同向线铺满 $\pi^{-1}(m)$。选好坐标后，非竖直部分为
$$\mathcal L\supseteq\{(t,\ at+b,\ \varphi(a,b)t+d,\ \psi(a,b)t+e):(a,b)\in S,\ (d,e)\in K^2\},$$
其余至多 $2q^3$ 条线。所以 $M\le q^2|S|+2q^3$。这正是[双变量斜率宿主](route2_all_char_quadratic_partner_and_arbitrary_bivariate_hosts.md) $\mathcal H_{\varphi,\psi}$ 的**满纤维**子族；v5 宿主即 $\Phi=(a^2,b)$。

(iii) **判据。** 记 $\Phi=(\varphi,\psi)$。满纤维族无四边形，当且仅当平面上不存在由 $S$ 中四条线组成、相邻顶点横坐标 $t_i$ 互异的循环四边形，使和乐
$$\sum_i\Phi(P_i)(t_i-t_{i-1})=0\in K^2 .$$
其中 $t_i$ 是 $P_i\cap P_{i+1}$ 的横坐标。

(iv) **一个必要条件。** 对同一竖线上的 $z=(x_0,y)$、$z'=(x_0,y')$，令 $F_y(a)=\Phi(a,y-ax_0)$。映射
$$(a,a')\mapsto\frac{F_y(a)-F_{y'}(a')}{a-a'}\qquad(a\ne a')$$
在两个坐标都不同的点对之间必须单射，其中 $(a,a')$ 取遍使两条平面线 $y-y_0=a(x-x_0)$、$y-y'=a'(x-x_0)$（$y_0=y$）都属于 $S$ 的对。坐标之一相同时只构成三角形，允许。特别地，$G=F_y-F_{y'}$ 须满足：对 $a\ne a'$，$G(a)+G(a')\ne0$。特征 2 时这就是 $G$ 单射。

所以里程碑在 $W$-不变类上等价于 $|S|\le(1-c)q^2$【已证（等价）】。$K_4(mb)$ 说明 $q=4$ 时 $S$ 可以取满【数值】。

## 8. 阻碍与下一步

**阻碍鲁棒 Feit–Higman 的东西。**

1. 精确定理的矛盾纯粹是算术的：$\sqrt5$ 无理，Galois 共轭迫使 $f=g$。聚集宽度为 $\sqrt\varepsilon q$，而 $\varepsilon=0$ 时也有 $\sqrt q$，没有任何整性可用【已证（计算）】。
2. 实松弛与 Krein 条件可行，矩到 4 阶加上 3、4 词正性的 LP 也可行【数值】。
3. AG(4,q) 中连精确极端对象都带 $3q^3$ 超额，并且 $q=3,4$ 时确实存在【数值】。
4. 仿射一阶统计全部与五边形一致，只有 $r$ 的二阶矩能区分【猜测】。

**建议。**

1. **主攻 §7.2 的满纤维类**，即对任意 $\Phi:K^2\to K^2$ 证明 $|S|\le(1-c)q^2$。理由有三。
   - 这一类的两步路在纤维方向上有平移结构：无四边形等价于对每对平面点 $(z,z')$，路径值 $h$ 近乎是 $K^2$ 上的双射。
   - 用 $K^2$ 上的 Fourier 写，即对每个 $\chi\ne1$，$\sum_{z,z'}|\sum_{\text{paths}}\chi(h)|^2=O(q^7)$。需要的是对任意 $\Phi$ 都至少有一个 $\chi$ 的和变大的反向论证。
   - 它小于一般问题，又严格包含 v5 与 Wenger 型构造。
   - 应先在 $q=5,7,11$ 上数值求 $\max|S|/q^2$，检验它是否随 $q$ 下降。注意 $q=4$ 时为 1。
2. **不要再走谱或整性路线**（§5），也不要只用切片或平行类计数（§6）。
3. 一般族若要突破，需要一个 $q^8$ 量级的几何"方差源"。目前已知的几何特殊对都只有 $O(q^7)$。
