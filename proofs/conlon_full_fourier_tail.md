# 四维点矩阵的 Fourier 绝对三次和

2026-12-16 · 候选证明，待独立复核。对一般无四边形线族，四个坐标一起变换。所计的是 $q^4\times q^4$ 矩阵的元素，与[方向分块稿](conlon_direction_blocks.md)的六维线参数频率不同。

## 1. 定理

令 $V=K^4$，$K=\mathbb F_q$，$S$ 为任意无四边形线族，允许平行、三角形与共点。用
$$
 B_{XZ}=q^{-2}1_{X\ne Z,\ XZ\in S},\qquad
 D_{\alpha\beta}=q^{-4}\sum_{X,Z}B_{XZ}\psi(\alpha X-\beta Z)
$$
表示点矩阵及其在正交归一 Fourier 基中的矩阵，$\alpha,\beta\in V^*$，$\psi$ 为固定非平凡加法特征。写 $\mathcal R$ 为 $\alpha,\beta$ 线性无关的所有位置。有绝对常数上界
$$
 \boxed{\sum_{\alpha,\beta\in V^*}|D_{\alpha\beta}|^3\ll 1.} \tag{1}
$$
特别地，对任意 $k$ 个位置 $E$，由 Hölder，
$$
 \sum_E |D_{\alpha\beta}|^2\ll k^{1/3},\qquad
 \sum_{|D_{\alpha\beta}|>K_0/q^2}|D_{\alpha\beta}|^2\ll q^2/K_0 . \tag{2}
$$
另有
$$
 \sum_{\mathcal R^c}|D_{\alpha\beta}|^2\ll q. \tag{3}
$$

结合[逐线谱限制](conlon_linewise_residual.md)，若存在正密度反例，对任何固定 $\eta>0$ 充分小，**同一个**谱余项 $Y$ 可用于每个大小至少 $2\eta q^4$ 的子族 $S'$。用 $D'$ 表示其整线矩阵的四维 Fourier 变换，用 $\widetilde Y$ 表示 $Y$ 的同一变换。至少有 $\gg_\eta q^6$ 个秩二位置满足
$$
 c_\eta/q^3\le |D'_{\alpha\beta}|\le C_\eta/q^2,\qquad
 \operatorname{Re}\big(D'_{\alpha\beta}\overline{\widetilde Y_{\alpha\beta}}\big)<0 .
 \tag{4}
$$
这些位置的负贡献合计有正常数下界，可任意抹去其中 $o(q^6)$ 个位置。这里不要求选取低能量第一坐标。

## 2. 用方向平面的线数写出完整矩阵元

对方向点 $a\in\mathbb P(V)$，记 $m_a$ 为 $a$ 向线数。对方向子空间 $J\le V$ 写 $n_J=\sum_{a\subset J}m_a$。下文 $J$ 通常为向量维数二的平面，$\pi$ 为向量维数三的超平面。由[三维线数界](conlon_path_bounds.md)逐片求和，
$$
 M=|S|\ll q^4,\qquad n_\pi\ll q^3.
$$
选每条线上的任意一点 $x_L$。令 $h=\alpha-\beta$，$J=\ker\alpha\cap\ker\beta$。直接在一条线上独立求和再扣掉对角，得到
$$
 D_{\alpha\beta}=q^{-4}\sum_{L:\ a_L\subset J}\psi(hx_L)
 - q^{-6}\sum_X d_X\psi(hX). \tag{5}
$$
$d_X$ 为点度。若 $h\ne0$，第二项绝对值至多 $q^{-5} n_{\ker h}\ll q^{-2}$。在秩二位置，第一项是 $J$ 的 $q^2$ 个平行仿射平面内线数的 Fourier 系数乘 $q^{-4}$。给定 $J$ 与 $0\ne h\in J^\perp$，恰有 $q^2-q$ 对有序独立频率给出这组参数，因为 $\alpha\in J^\perp\setminus Kh$、$\beta=\alpha-h$。

若 $\alpha,\beta$ 相关且 $h\ne0$，(5) 等于 $(q^{-5}-q^{-6})\sum_X d_X\psi(hX)$。每个 $h$ 有 $q$ 对，故由 $\sum d_X^2\ll q^6$ 和 Parseval，这部分平方和 $O(q)$。若 $h=0$，原点项 $O(1)$，其余为 $q^{-4}(n_{\ker\alpha}-M/q)$。由射影点面关联的方差公式，
$$
 \sum_\pi(n_\pi-M/q)^2\ll q^2\sum m_a^2 + q^3 (M/q^4)^2 .
$$
这里平面均值与 $M/q$ 之差为 $-M/(q(q^3+q^2+q+1))$。

**全族的平行线对界。** 令 $S_2=\sum_a m_a^2$。对每点 $X$ 置 $d'_X=\sum_{L\ni X}m_{a_L}$。设 $I_{ab}$ 计不同方向 $a,b$ 的相交线对数。固定 $a,b$，按与 $a+b$ 平行的仿射平面分组。每组不能有两个方向各至少两条线，故乘积至多为两项之和，$I_{ab}\le m_a+m_b$。于是
$$
 q^{-2} S_2^2\le\sum_X(d'_X)^2
 =q\sum_a m_a^3+\sum_{a\ne b}m_am_b I_{ab}
 \le(q^4+2M)S_2 .
$$
左端用 $\sum_X d'_X=qS_2$，右端用 $m_a\le q^3$。所以
$$
 \boxed{\sum_a m_a^2\le q^6+2q^2 M\ll q^6.} \tag{5a}
$$
代回对角的方差公式即得 (3)。除了原点，所有相关位置的系数绝对值都是 $O(q^{-1})$，由 $n_\pi\ll q^3$ 和 (5) 即知。因此这些位置对 (1) 贡献 $O(1)$，原点同样成立。还有一个直接结果，若一族用了 $D_0$ 个方向，则 $M^2\le D_0S_2$，给出 $M\ll q^3\sqrt{D_0}$ 的短证。

## 3. 方向线数的中心三阶矩

先设 $m_a\le 2q^2$。这里的论证对每个子族单独成立。给定非负权 $w_a\le m_a$，记 $W=\sum w_a$，$S_2(w)=\sum w_a^2$，$n_J(w)=\sum_{a\subset J}w_a$。设 $N=q^3+q^2+q+1$，$x_a=w_a-W/N$，$x_J=\sum_{a\subset J}x_a$，$x_\pi$ 同理。则
$$
 \sum_J x_J^2=(q^2+q)\sum_a x_a^2,\qquad
 \sum_\pi x_\pi^2=q^2\sum_a x_a^2 .
$$
并有精确带符号等式
$$
 \sum_\pi x_\pi^3=q\sum_J x_J^3-q^3\sum_a x_a^3. \tag{6}
$$
事实上展开有序三元组，在左边减 $q$ 倍方向直线之和。张成三维、二维的三元组净重均为 1，三个点相同时为 $(1-q)(q^2+q+1)=1-q^3$。而 $(\sum x_a)^3=0$。

因 $|x_\pi|\ll q^3$，$|x_a|\ll q^2$，(6) 给出 $|\sum_J x_J^3|\ll q^4 S_2(w)$。又 $x_J\ge -(q+1)W/N\ge -Cq^2$，负部的三次绝对矩至多 $O(q^2)\sum_J x_J^2$。因此对充分大的绝对常数 $K_0$，
$$
 \sum_J|x_J|^3\ll q^4 S_2(w),\qquad
 \sum_{J:n_J(w)>K_0 q^2} n_J(w)^3\ll q^4 S_2(w). \tag{7}
$$
这里 $S_2(w)=\sum_a w_a^2$。中心化使右端随方向权重的截断而变化。

## 4. 将尾段的平方和变成三次和

以下只考虑秩二位置。式 (5) 的第二项绝对值 $O(q^{-2})$，平方和至多 $q^{-12}q^4 q^4\sum_X d_X^2\ll q^2$，三次和 $O(1)$。第一项把方向按 $m_a\le 2q^2$ 和 $m_a>2q^2$ 分两组，各自证明。下文的 $n_J$ 只计正在处理的一组。

对 $h\in a^\perp$ 写 $f_a(h)=\sum_{L:a_L=a}\psi(h x_L)$。在 $V/a$ 上 Parseval 给出 $\sum_{h\in a^\perp}|f_a(h)|^2=q^3m_a$。对 $h\in J^\perp$ 写 $G_J(h)=\sum_{a\subset J}f_a(h)$。若 $g_P$ 为仿射平面 $P\parallel J$ 内的线数，则
$$
 \sum_{J,h\in J^\perp}|G_J(h)|^2=q^2\sum_J\sum_{P\parallel J}g_P^2\ll q^8 .
$$
因为每条线在 $q^2+q+1$ 个平面内，不同线共面恰为相交或平行，此类有序对总数由点度平方和及 (5a) 控制。由 (5) 的位置重数，所需的是
$$
 \sum_J\sum_{0\ne h\in J^\perp}|G_J(h)|^3\ll q^{10}. \tag{8}
$$

两组都要用同向项的加权上界
$$
 \sum_J n_J\sum_{a\subset J}\sum_{0\ne h\in J^\perp}|f_a(h)|^2
 \ll\sum_a (q^3+qm_a)q^3m_a\ll q^{10}. \tag{9}
$$
确实固定 $a,h\ne0$ 后，所有 $a\subset J\subset\ker h$ 的 $n_J$ 合计为 $n_{\ker h}+qm_a$。这里用到了 $h\ne0$。

**大方向组。** 不同方向的交叉项在 $0\ne h\in J^\perp$ 上求和非正，因为由 §2 的计数，
$$
 \sum_{0\ne h\in J^\perp} f_a(h)\overline{f_b(h)}
 =q^2 I_{ab}-m_a m_b\le q^2(m_a+m_b)-m_a m_b\le0
 \qquad(a\ne b,\ m_a,m_b>2q^2).
$$
此处相交等价于落在同一 $J$ 向仿射平面。用 $|G_J|^3\le n_J |G_J|^2$ 后，(9) 证明 (8)。

**小方向组。** 按 $u/2<m_a\le u$ 分层，$u=1,2,4,\ldots$。固定 $J$，令 $n_{J,u}$ 为本层线数，$N_{J,u}=\sum_{v\le u}n_{J,v}$。令 $u_0$ 为首个满足 $N_{J,u}>K_0 q^2$ 的层。若不存在，所有层都算入前段。前段合计至多 $K_0q^2$，从 $u_0$ 起用
$$
 R_u(h)=\sum_{v\ge u}\sum_{a\subset J:\ v/2<m_a\le v} f_a(h).
$$
当 $|G_J(h)|\le2K_0 q^2$ 时直接用 $2K_0 q^2|G_J(h)|^2$ 控制三次方，总和 $O(q^{10})$。其余情况有 $|G_J(h)|\le2|R_{u_0}(h)|$。将相邻尾和绝对值的立方之差逐项相加，
$$
 |R_{u_0}(h)|^3\le3\sum_{u\ge u_0} n_{J,u}|R_u(h)|^2.
$$
若 $|R_u|\le |R_{2u}|$，该项的立方之差非正。否则用 $|R_u|-|R_{2u}|\le n_{J,u}$。所以只余加权尾段平方和。

## 5. 控制小方向组的交叉项

固定 $J,u$。展开 $\sum_{0\ne h\in J^\perp}|R_u(h)|^2$。同向项先对 $u$ 加权，权重总和至多 $n_J$，故全部由 (9) 控制。异向部分以 $q^2$ 乘尾段相交有序对数为上界。按 $J$ 向仿射平面分组。

* 由[平面引理](conlon_path_bounds.md)，每个平面除去至多一条例外线后，全平行或全过同一有限点。涉及例外线的有序对合计至多 $2 n_J$。所以此部分对 (8) 的贡献 $\ll q^2\sum_J n_J^2\ll q^{10}$。最后用 $\sum_J n_J^2=(q^2+q)\sum m_a^2+(\sum m_a)^2$。
* 其余异向对来自有限点束，每个平面每方向至多一条。不同方向 $a,b$ 在至多 $\min(m_a,m_b)$ 个这样的平面内同时出现。令 $r_{J,v}$ 为第 $v$ 层方向数。这个尾段内的非例外有序异向对至多
$$
 \sum_{v,w\ge u}r_{J,v}r_{J,w}\min(v,w)
 \ll\sum_{v\ge u} v r_{J,v}^2 .
$$
这里对 $\sqrt v\,r_{J,v}$ 用卷积核 $2^{-|i-j|/2}$，$v=2^i,w=2^j$。对 $u\ge u_0$ 加权求和并交换次序，得到
$$
 \sum_{u\ge u_0}n_{J,u}\sum_{v\ge u} v r_{J,v}^2
 \le \sum_{v\ge u_0}N_{J,v} v r_{J,v}^2
 \le 4\sum_{v:N_{J,v}>K_0 q^2}N_{J,v}^3/v .
$$
关键是使用**截至本层**的累积数。对每个 $v$，在 (7) 中取 $w_a=m_a 1_{m_a\le v}$，只计小方向组。于是该部分对 (8) 的贡献至多
$$
 \ll q^6 \sum_v v^{-1}\sum_{a:m_a\le v} m_a^2
 \ll q^6\sum_a m_a\ll q^{10}.
$$
这避免了按方向类大小分层后损失对数因子。至此 (8) 成立，结合每个 $J,h$ 有 $q^2-q$ 个副本和 $q^{-12}$ 的三次归一化，证明 (1)。

## 6. 负相关分布

取[逐线稿 (2)](conlon_linewise_residual.md)的 $B'$，每条入选的线取整线。按相同基变换后
$$
 \operatorname{Re}\langle D',\widetilde Y\rangle\le -c'_\eta,
 \qquad \|\widetilde Y\|_{\rm HS}\ll_\eta q^{-1}.
$$
由 (3) 和 Cauchy，线性相关的位置（含原点）合计的绝对贡献 $o_\eta(1)$。任意 $k$ 个秩二位置的绝对贡献之和由 (2) 至多
$$
 O_\eta(k^{1/6}/q). \tag{10}
$$
系数绝对值大于 $K_0/q^2$ 的秩二位置由 (2) 合计至多 $O_\eta(K_0^{-1/2})$。小于 $\epsilon/q^3$ 的位置不超过 $q^8$ 个，合计至多 $O_\eta(\epsilon)$。先取足够大的 $K_0$、再取足够小的 $\epsilon$，所余负项合计仍有正常数的绝对值下界，由 (10) 得 (4)。

特别地，这些负项必须横跨至少 $\gg_\eta q^4$ 个不同的有序四维射影方向对 $([\alpha],[\beta])$，以及至少 $\gg_\eta q^2$ 个不同的 $J$。因为前者各有至多 $(q-1)^2$ 个位置，后者各有至多 $q^4$ 个位置。该结论也适用于先按方向平面任意删除 $o(q^2)$ 个 $J$ 后的余项。逐线稿定义的 $Y$ 用的是四点互异的三步路径。本稿 (1)–(3) 对没有第一坐标限制的整族有效，(4) 在逐线稿的非竖直子族上使用。

**边界。** (4) 中同一 $J,h$ 的点矩阵元有 $q^2-q$ 个完全相同的副本。这里只保证至少 $\gg_\eta q^4$ 个不同的 $(J,h)$，也没有把 $q^6$ 当成六维线参数上的独立频率数。尾界限制负相关的位置与强度，尚未证明它们的符号不能同时出现。


## 7. 对整条线的任意权重

在 (1) 中把每条线赋权 $|w_L|\le1$ 仍成立。将实部、虚部各拆成正负两部分，每部分用 $w_L^+=\int_0^1 1_{w_L^+>t}\,dt$ 分层，对每个子族应用 (1) 再用三范数的三角不等式。因而对点矩阵 $T$ 和其完整 Fourier 变换 $\widetilde T$，
$$
 q^{-2}\sum_{L\in S}\left|\sum_{X,Z\in L:X\ne Z}T_{XZ}\right|
 \ll \|\widetilde T\|_{\ell^{3/2}}.
$$
确实每条线可分别选使配对为非负的相位。在完整 Fourier 基中将 $\widetilde Y$ 限制在 $k$ 个矩阵元后变回点基，所得矩阵代入上式，右侧至多 $O_\eta(k^{1/6}/q)$。所以删 $o(q^6)$ 个位置时，除 $o(q^4)$ 条线外，每条整线的配对变化为 $o(q^{-4})$。该结论只对整线加权成立。

[独立小域检查](../experiments/verify_full_fourier_tail.py)在 $q=4,5$ 的无四边形样本上逐格核对 (5)、重复次数，检查加权点度、(6)、(9) 的换序、两方向交叉项与尾和估计。为使小域中的层划分非平凡，脚本使用较小的测试阈值。[输出](../notes/checks/2026-12-16-full-fourier-tail.txt)不证明渐近界。使用这些估计的限制见[显式反向检验](conlon_spectral_obstruction.md)。
