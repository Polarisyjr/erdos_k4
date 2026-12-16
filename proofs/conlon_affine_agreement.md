# 仿射变换之间的稠密匹配迫使域自同构

2026-12-16 · 候选证明。用于[射影关联归约](conlon_projective_agreement.md)。这里给出完整的有限群计数，独立于四边形问题。

## 1. 命题

令 $K=\mathbb F_q$，$A,C$ 是 $K$ 上的两个排列，$G$ 为 $K$ 的一元可逆仿射变换群。给定 $\mathcal T\subset G\times G$，两个坐标投影都单射，$|\mathcal T|\ge\delta q^2$。若对每个 $(t,t')\in\mathcal T$ 均有
$$
 \#\{x:C(t(x))=t'(A(x))\}\ge\delta q,
$$
则有域自同构 $\sigma$、非零 $\lambda,\mu$ 和常数 $d,e$，使 $\gg_\delta q^2$ 个配对满足
$$
 t(x)=m x+b,\qquad
 t'(x)=\mu\sigma(m)x+\lambda\sigma(b)+d+e\sigma(m). \tag{1}
$$
只需证明充分大 $q$ 时的结论。设 $N=|\mathcal T|\asymp q^2$，常数均可依赖 $\delta$。群元素按函数复合相乘，在 $K^2$ 上逐坐标作用。记 $\Gamma_A,\Gamma_C$ 为两个排列的图像。

## 2. 从图像重叠得到小乘积集

每个 $t\in\mathcal T$（简记一对变换）令 $Y_t=t\Gamma_A\cap\Gamma_C$。由 Cauchy，$\sum_{s,t}|Y_s\cap Y_t|\ge\delta^2 q N^2$。因而有 $\gg N^2$ 个有序对满足 $s^{-1}t\in D$，其中
$$
 D=\{g:|g\Gamma_A\cap\Gamma_A|\ge\delta^2 q/2\},\qquad |D|\ll q^2\ll N .
$$
最后用图像上有序两点及其像确定两个仿射变换，每个合格变换给出 $\gg q^2$ 个这样的两点匹配，总共至多 $q^4$ 个。

在 $\mathcal T$ 的两个副本之间按 $s^{-1}t\in D$ 连边。存在左侧 $X$，$|X|\gg N$，使 $|X^{-1}X|\ll N$。给出细节。若边密度至少 $\rho$，均匀随机取右点，令 $Y$ 为它的邻集。概率至少 $\rho/2$ 有 $|Y|\ge\rho N/2$。称左点对坏，若公共邻点不足 $\epsilon N$ 个。$Y$ 内有序坏对数期望至多 $\epsilon N^2$。取 $\epsilon$ 充分小（只依赖 $\rho$），可同时有上述大小及坏对数至多 $|Y|^2/100$。删去在 $Y$ 内坏伙伴多于 $|Y|/4$ 的点得 $X$。每对 $s,t\in X$ 在原图中有 $\gg N^3$ 条长四游走，因可选 $\ge |Y|/2$ 个中间左点，再任选两侧公共邻点。沿游走记录四个相邻点商，均在 $D=D^{-1}$，乘积为 $s^{-1}t$。固定起点后记录唯一确定游走。每个不同商任选一对端点，所得记录互不重叠，故 $|X^{-1}X|\ll |D|^4/N^3\ll N$。

## 3. 构造有限次乘积仍小的对称集

记 $r(g)=\#\{(x,y)\in X^2:xy^{-1}=g\}$。由 $xy^{-1}=uv^{-1}\iff u^{-1}x=v^{-1}y$ 及 Cauchy，
$$
 \sum_g r(g)^2\ge |X|^4/|X^{-1}X|\gg N^3.
$$
取充分小的固定 $\alpha>0$，置 $\Delta=\{g:r(g)\ge\alpha N\}$。它对称且含单位元。因 $\sum r=|X|^2$、$r\le N$，有 $\sum_{g\in\Delta}r(g)\gg N^2$。故存在 $t_0\in X$ 及 $\mathcal T_0\subset X$，$|\mathcal T_0|\gg N$，满足 $Z=\mathcal T_0t_0^{-1}\subset\Delta$。$Z$ 的两个投影仍单射。

对每个固定正整数 $j$，
$$
 |\Delta^j|\le |X|^2|X^{-1}X|^{j-1}/(\alpha N)^j\ll_j N . \tag{2}
$$
对每个乘积固定一种表示 $g_1\cdots g_j$。分别写 $g_i=x_i y_i^{-1}$，得到至少 $(\alpha N)^j$ 个记录
$$
 (x_1,\ y_1^{-1}x_2,\ldots,y_{j-1}^{-1}x_j,\ y_j).
$$
给定 $g_i$ 可依次恢复所有 $x_i,y_i$。记录自身又确定总乘积，故不同总乘积不共用记录。

## 4. 两个斜率坐标之间的关系

把群元写成 $(r,b)$，$r\in(K^\times)^2$ 为斜率，$b\in K^2$ 为平移。用逐坐标乘法，群律为 $(r,b)(s,c)=(rs,b+rc)$。令 $R$ 为 $Z$ 的斜率集，两个斜率投影均有 $\gg q$ 个值。记
$$
 W_j=\{b:(1,b)\in\Delta^j\}.
$$
这里斜率 $1$ 表示 $(1,1)$。不同斜率各选一个代表左乘全部这些平移，得 $|R||W_j|\le|\Delta^{j+1}|$，从而 $|W_j|\ll_j q$。

$W_4$ 的每个坐标投影均有 $\gg q$ 个值。对第一坐标，选 $z=(r,b)\in Z$ 使 $r_1\ne1$，另取第一斜率 $s_1$ 相同的 $\gg q$ 个 $(s,c)\in Z$。其 $c_1$ 互异。交换子 $z(s,c)z^{-1}(s,c)^{-1}$ 是平移 $(1-s)b+(r-1)c$，第一坐标互异。第二坐标同理。

共轭平移给出 $rW_i\subset W_{i+2}$（$r\in R$），且 $W_i\pm W_j\subset W_{i+j}$。因此若 $F$ 用有界次加减乘从 $R$ 和 $1$ 构造，$F W_4\subset W_{O(1)}$，这里 $F$ 是逐坐标计算的一对数。**不可能恰有一个坐标为零。** 否则 $F W_4$ 在一条坐标轴上有 $\gg q$ 个值，加上 $W_4$ 便得 $\gg q^2$ 个平移，矛盾。此处有界指与 $q$ 无关，以下只需有限个固定长度的运算。

由此 $R$ 的两个坐标投影均单射。令 $D_0=R-R$，非零元素的两坐标都非零。对每个 $a\in K$ 可写
$$
 a=u_1/v_1,\qquad u,v\in D_0,\quad v\ne0 .
$$
因为 $|R|^2>q$，在第一投影中取两对不同的 $(x,y)$ 有相同的 $x-ay$，两次的 $y$ 必不同。定义 $\sigma(a)=u_2/v_2$。上段的单坐标非零禁令用于交叉乘积差，给出良定义性。把 $a+b=c$、$ab=c$ 和 $a=1$ 分别清分母，同一禁令表明 $\sigma$ 保加法、乘法和单位元，所以是域自同构。同理将 $r_1$ 与其商表示比较得 $r_2=\sigma(r_1)$，对所有 $r\in R$ 成立。

## 5. 平移与回代

取 $w\in W_4$，$w_1\ne0$。对任意 $u\in W_4$，
$$
 u_2\sigma(w_1)=w_2\sigma(u_1).
$$
否则 $D_0w+D_0u$ 有 $|D_0|^2\gg q^2$ 个不同元素，因为第二坐标施以 $\sigma^{-1}$ 后这是两个独立向量的线性组合。但此集合在 $W_{24}$ 内。故 $W_4$ 全部满足 $u_2=\lambda\sigma(u_1)$，$\lambda\ne0$，其中非零性来自第二投影。

写 $z=(r,b)\in Z$，置 $E(z)=b_2-\lambda\sigma(b_1)$。对任意 $z,z'=(s,c)\in Z$ 用交换子公式得
$$
 (1-s_2)E(z)=(1-r_2)E(z').
$$
固定 $s_2\ne1$ 的 $z'$，得 $E(z)=d_0(1-r_2)$。最后将 $Z$ 右乘回 $t_0$。若 $t_0$ 的斜率为 $(m_0,m'_0)$，平移为 $(b_0,b'_0)$，则 $\mu=m'_0/\sigma(m_0)$，且
$$
 b'=\lambda\sigma(b)+d_0+
 \frac{\sigma(m)}{\sigma(m_0)}\big(b'_0-d_0-\lambda\sigma(b_0)\big).
$$
即 (1)。
