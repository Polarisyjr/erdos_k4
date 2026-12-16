# 从 Gemini 的双截距配对到两个任意函数

2026-12-16 · 接续 [Route 2 定理 2.2、2.4](route2_all_char_quadratic_partner_and_arbitrary_bivariate_hosts.md) 和 [Astra A7 双核归约](routeA_v7_projection_kernel_bounds.md)。这是对一个受限宿主的推导，未确认新颖性。

令 $K=\mathbb F_q$，$G=(g_1,g_2):K\to K^2$ 为任意映射，$u=(1,0)$。取直线

$$
L(m,b,D)=\{(x,mx+b,D+x(m^2u+G(b))):x\in K\},\qquad D\in K^2.
$$

**命题。** 任意无直线四边形子族 $E$ 满足 $|E|=O(q^{31/8})$，常数与 $G$ 及特征无关。

奇特征下这将原定理 2.2 的 $g_1=0$ 推广到任意 $g_1$。特征二下原定理 2.4 已声称更强的 $O(q^{15/4})$，这里仅给统一论证。用线性换基和剪切同样可处理方向 $(1,m,Am^2+Bm+G(b))$，$A,B\in K^2$ 固定且 $A\ne0$。

## 1. 对称配对

按 $\pi(m,b,D)=(m,D-2bmu)$ 分组。固定有序截距 $b_1\ne b_2$，令 $h=b_1-b_2$、$\Gamma=h(G(b_1)-G(b_2))$。每一对同组的线唯一写成

$$
L_1(m,C)=L(m,b_1,C+hmu),\qquad L_2(m,C)=L(m,b_2,C-hmu).
$$

的确，两截距向量之差是 $2hmu$，取 $C=D_1-hmu$ 即可，特征二同样成立。令 $V\subset K\times K^2$ 是两条线都被选中的参数 $(m,C)$ 的集合。关键是 $C$ 保留为向量，无需先选定一个坐标的水平集。

代入 $x=h/(n-m)$，由 $(n^2-m^2)/(n-m)=n+m$ 得

$$
L_1(m,C)\cap L_2(n,C')\ne\varnothing
\iff n\ne m,\quad C'-C=\Gamma/(n-m).
$$

因此在 $V$ 上按差向量 $(t,\Gamma/t)$、$t\in K^\times$ 连边，得到无向简单图。若有简单四环，交替取第 1 和第 2 侧对应的线，就得到四条不同的选中线。每顶点的两个邻点斜率不同，因为给定起点和斜率差会唯一决定邻点，故同一条线上的两个交点不同。相对交点也不可能重合，否则两条相邻线共享两点。于是此图无普通四环，允许相对的两个交点有相同的横坐标。

## 2. 平面上的双曲线图

若 $\Gamma=0$，每个固定 $C$ 的顶点构成团，故 $|V|\le3q^2$。若 $\Gamma\ne0$，按 $C$ 模 $K\Gamma$ 的 $q$ 个陪集分别计数。在一个陪集内写 $C=C_0+s\Gamma$。得到 $K^2$ 上的 Cayley 图，步集

$$
\mathcal D=\{v_t=(t,1/t):t\in K^\times\}.
$$

设 $S\subset K^2$ 在该图中诱导的子图无四环。记 $e(U)$ 为 $U$ 内的有向边数，两方向分别计数。图的度为 $q-1$，非平凡特征值为 $\sum_{t\ne0}\psi(\alpha t+\beta/t)$，其中 $(\alpha,\beta)\ne(0,0)$，$\psi$ 是固定非平凡加法特征。恰一项非零时和为 $-1$，两项非零时用 [Weil 的 Kloosterman 和界](https://www.csun.edu/~sungjin/WeilBound-CharacterTwistedSum.pdf) 得模至多 $2\sqrt q$。将指示函数分成常数和正交部分可得

$$
e(U)\ge (q-1)|U|^2/q^2-2\sqrt q\,|U|.
$$

固定 $t\ne0$，令 $S_t=S\cap(S-v_t)$。若 $P,P+v_r\in S_t$ 且 $r\ne\pm t$，则 $P,P+v_t,P+v_t+v_r,P+v_r$ 是 $S$ 内四个不同顶点组成的四环。故 $e(S_t)\le2|S_t|$。代入得 $|S_t|=O(q^{3/2})$。再由

$$
(q-1)|S|^2/q^2-2\sqrt q\,|S|\le e(S)=\sum_{t\ne0}|S_t|=O(q^{5/2})
$$

得到 $|S|=O(q^{7/4})$。合并所有陪集得 $|V|=O(q^{11/4})$。

## 3. 总量与局限

同组同截距只能是同一条线，故

$$
|E|^2/q^3\le \sum_z|\pi^{-1}(z)\cap E|^2
=|E|+\sum_{b_1\ne b_2}|V(b_1,b_2)|
\ll q^4+q^2q^{11/4}.
$$

即 $|E|\ll q^{31/8}$。这里无需先剔除大水平集。关键限制是二次斜率的割线斜率可分解为两端之和，从而同时得到全局分组和局部平移图。对任意 $F(m,b),G(m,b)$ 还没有这样的分解。即使完全解决双核宿主，A7 也未保证一般正密度反例有两个小核。

[有限核验](../experiments/verify_quadratic_two_offsets.py)按实际坐标核对配对、交点和四环提升，含零向量及特征二，未用实验替代谱界。
