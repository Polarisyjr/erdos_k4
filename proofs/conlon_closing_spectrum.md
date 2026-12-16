# 三条线的闭合参数与大 Fourier 系数

2026-12-16 · 候选证明。用[完整加性能量](conlon_chart_energy.md)和[固定端点差的折线界](conlon_chart_variance.md)，无需相交差方差或预先删线。目标是四条不同直线循环交于四个互异有限点。

## 1. 推论

假设存在至少 $\delta q^4$ 条无四边形的直线，$\delta>0$ 固定。按完整加性能量界取一个能量至多为均值两倍的第一坐标，丢掉竖线。得到 $S\subset G=K^3\times K^3$，$M=|S|\gg_\delta q^4$。以 $(a,b)$ 表示轨迹 $E_t=ta+b$，记 $r_v(h)$ 为交于时刻 $v$、斜率差 $h\ne0$ 的有序线对数。固定非平凡加法特征 $\psi$，写
$$
 F(P,Q)=q^{-4}\sum_{(a,b)\in S}\psi(P\cdot a+Q\cdot b).
$$
由能量界及正交性，
$$
 \sum_{\xi\in G}|F(\xi)|^4=q^{-10}\mathcal E(S)\ll1. \tag{1}
$$
另外，对任意二维向量子空间 $B\subset K^3$，
$$
 \sum_{v\in K}\sum_{h\in B\setminus\{0\}}r_v(h)\ll q^5. \tag{1a}
$$
因为相交线对的两个四维方向 $(1,a),(1,a+h)$ 张成空间含 $[0:h]$，且两方向都不同于这个射影点。每个射影点的贡献至多 $O(q^4)$，见[固定端点差计数](conlon_chart_variance.md) §2，$B$ 中只有 $q+1$ 个射影点。此式对每个第一坐标都成立。

下文构造概率分布 $\mu$，它只取三条族线构成路径后，连接两端点的那条直线的参数。令 $\widehat\mu(\xi)=\mathbb E_{x\sim\mu}\psi(\xi\cdot x)$。则
$$
 \mu(S)=0,\qquad \max_{\xi\ne0}|\widehat\mu(\xi)|\ll_\delta q^{-1}. \tag{2}
$$
因此对任意固定 $0<\gamma<1/3$，
$$
 \boxed{\sum_{\xi\ne0:\ |F(\xi)|<q^{-\gamma}}
 F(\xi)\overline{\widehat\mu(\xi)}
 = -M/q^4+O_\delta(q^{3\gamma-1}).} \tag{3}
$$
换句话说，一个正密度反例要求小系数的联合贡献抵消整个零频主项。只控制有限个大系数，甚至所有 $|F|\ge q^{-\gamma}$ 的非零系数，尚不能排除此种抵消。这里不对四个时刻分别固定时的谱作这种断言。

## 2. 定义分布

用[高点尾界](conlon_b2_round3.md)取足够大的绝对常数 $C$。称点度 $d_X\le Cq$ 的点为好点。按二进分层将 $D^2\#\{X:d_X\ge D\}\ll q^{11/2}+q^3 D$ 除以 $D$ 后求和，得 $\sum_{d_X>Cq}d_X\ll q^{9/2}+q^3\log q=o(q^5)$。因此好点上仍有 $\gg_\delta q^5$ 次关联，由 Cauchy 得 $\sum_{X\text{ 好}} d_X(d_X-1)\gg_\delta q^6$。这一步只在选择路径时限制内点，保留整族 $S$。

取有序互异时刻 $u,v,w,t$ 和中间线 $L\in S$。令 $X=L(v),Y=L(w)$ 均为好点。选 $L_1\ne L$ 过 $X$、$L_3\ne L$ 过 $Y$，两者均在族中。令 $x$ 为通过 $L_1(u)$ 和 $L_3(t)$ 的线的参数，这里 $L_i(s)$ 指四维点。对所有上述选择等权，暂记所得分布为 $\mu_0$。

**三角形修正。** 两端线不可能相同，因为同一条线过 $X,Y$ 必为 $L$。闭合线不可能为 $L$，但可能为 $L_1$ 或 $L_3$。例如若为 $L_1$，则 $L_1,L,L_3$ 在时刻 $v,w,t$ 构成三角形，$u$ 可在剩余 $q-3$ 个时刻任选。故这两类合计至多 $12(q-3)T$ 个选择，其中 $T$ 为无序有限三角形数。由[平面引理](conlon_path_bounds.md) $T\ll q^6$。不限制内点度数时该计数为等式。去掉这些选择后再归一化得到 $\mu$。此时四线互异，且四时刻互异确保四个有限点互异，故无四边形给 $\mu(S)=0$。

记 $g_L=\sum_{X\in L\text{ 好}}(d_X-1)$，则 $\sum_L g_L\gg_\delta q^6$，$g_L\ll q^2$。修正前的选择数为
$$
 N=(q-2)(q-3)\sum_L\left(g_L^2-\sum_{X\in L\text{ 好}}(d_X-1)^2\right)
 \asymp_\delta q^{10}.
$$
因为 $\sum g_L^2\gg_\delta q^8$，而括号中被扣项合计为 $O(q^7)$。因此修正只影响 $O_\delta(q^{-3})$ 比例的选择。

## 3. 对非零频率取平均

固定 $\xi=(P,Q)\ne0$，通过时刻 $u,t$ 的空间位置 $y,z$ 的线参数 $x$ 满足
$$
 \xi\cdot x=\frac{P-tQ}{u-t}\cdot y+\frac{P-uQ}{t-u}\cdot z.
$$
先计算 $\mu_0$。对固定 $u,v,w,t,L$，端线选择独立，故特征和分解成两个因子。第一个为
$$
 H=\sum_{L_1\ni X,\ L_1\ne L}\psi\left(\frac{P-tQ}{u-t}\cdot E_u(L_1)\right).
$$
第二个 $H'$ 由 $(u,v)$ 和 $(t,w)$ 对调得到。下文 $\sum_*$ 对所有互异时刻、两内点均好的 $L$ 求和。

估计 $\sum_* |H|^2$ 时先放弃 $Y$ 好点要求，$w$ 至多贡献 $q$，再将 $t$ 扩展到所有 $t\ne u$。这些放宽在展开平方前进行。对角端线对贡献 $O(q^4 M q)=O(q^9)$。对两条不同的候选首线，其斜率差记为 $h$，在 $u$ 时的空间差为 $(u-v)h$。利用
$$
 \frac{P-tQ}{u-t}=Q+\frac{P-uQ}{u-t},
$$
对 $t\ne u$ 求和的绝对值在 $(P-uQ)\cdot h\ne0$ 时为 1，否则至多 $q$。对每对候选首线，中间线至多有 $Cq$ 种。故非对角部分的绝对值至多
$$
 Cq^2\sum_{u,v,h\ne0} r_v(h)\left(1+q\,1_{(P-uQ)\cdot h=0}\right)
 \ll q^9.
$$
确实 $\sum_{v,h\ne0} r_v(h)\ll q^6$。至多一个 $u$ 令 $P=uQ$，其他每个 $u$ 由 (1a) 给出
$$
 \sum_{v,h\ne0:\ (P-uQ)\cdot h=0} r_v(h)\ll q^5.
$$
于是 $\sum_* |H|^2\ll q^9$，另一因子同理。由 Cauchy，
$$
 |\widehat{\mu_0}(\xi)|\le N^{-1}\left(\sum_*|H|^2\sum_*|H'|^2\right)^{1/2}\ll_\delta q^{-1}.
$$

由三角形修正，每个 Fourier 系数变化至多 $O_\delta(q^{-3})$，故 (2) 成立。

## 4. 零频主项由谁抵消

由正交性 $\sum_\xi F(\xi)\overline{\widehat\mu(\xi)}=q^2\mu(S)=0$。零频贡献 $M/q^4$。由 (1) 和 (2)，非零大系数贡献的绝对值之和至多
$$
 O_\delta(q^{-1})\sum_{|F|\ge q^{-\gamma}}|F|
 \ll_\delta q^{-1+3\gamma}.
$$
故得 (3)。这一步把一般能量界用于四边形本身，尚缺对 (3) 左侧的下界。即使每个非零频率上都已有幂次节省，也不能直接对 $q^6$ 个频率求和。

[脚本](../experiments/verify_closing_spectrum.py)在两个贪心无四边形样本上检查路径数、三角形修正、全部频率的正交性配对及抽样的特征和分解。[结果](../notes/checks/2026-12-16-closing-spectrum.txt)中 $q=4$ 的 92 个选择有 12 个退化，说明互异时刻条件不能代替三角形修正。实验不验证渐近估计。
