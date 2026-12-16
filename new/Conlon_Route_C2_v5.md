# C2 v5　任意删线的密度上界、四阶矩条件和倒数加法筛选

2026-12-15。候选推导，依赖 v3、v4 中尚未独立审稿的几何和谱引理。结论限于以下宿主，未解决一般 Conlon 猜想。

## 1　假设与三个可复用的输入

令 $K=\mathbb F_q$，$E=\mathbb F_{q^3}$，$U=E^\times$，$N=q^3-1$，$1,\theta,\gamma$ 为 $K$ 基。$a_d=\theta+d\gamma$。在 $K\times E$ 中每层任意选取 $m\in S_d\subset U$，直线为
$$\ell_{d,m}(t)=(t,m(t+a_d)).$$
记 $f_d=1_{S_d}$，$p_d=|S_d|/N$，$\delta=q^{-1}\sum_d p_d$。以下假设没有四边形。v3 与本模型相差一个含无穷远点的图表变换，不能直接套用 v3 的最终结论。

用 Conlon_Route_C2_v4.md 第 2 至 4 节的记号。对每个非例外 $d$，行指标 $z$ 有 $q-O(1)$ 个，有效格 $(z,w)$ 对称且每行缺 $O(1)$ 格（以 $q$ 为满行长度）。对例外 $d$ 置所有集合为空，例外层只有 $O(1)$ 个。下面列出具体使用的输入。

1. 存在乘子 $H_{dz}$ 和 $r_{dzw}$，使 $m\in S_d$ 时，令
$$Z_{dm}=\{z:mH_{dz}\in S_{d+z}\},\qquad k_{dm}=|Z_{dm}|.$$
若 $z,w\in Z_{dm}$ 且格有效，则 $f_d(mr_{dzw})=0$。否则 $(d,m),(d+z,mH_{dz}),(d,mr_{dzw}),(d+w,mH_{dw})$ 构成四边形。也对未选的 $m$ 定义 $Z_{dm}$，但上述蕴含只对已选 $m$ 使用。
2. 对每个非平凡乘法特征 $\chi$，在有效格填 $\chi(r_{dzw})$，余处填零，所得矩阵范数 $\ll q^{3/4}$。以 $d,b=d+z$ 为行列的 $\chi(H_{dz})$ 矩阵有同一范数界。后者来自 v3 第 5 节；若 v4 又删去每行有界格，则新增误差的 Frobenius 范数为 $O(\sqrt q)$。
3. v4 第 3 节的孤立零点结论。对固定 $d,z$，除有界多个 $z'$ 外，$r_{dz}(w)$（把第二个指标视为变量）有一个简单零点，不是本行其他两个系数共轭的零极点，也不是 $r_{dz'}$ 及其共轭的零极点。仅第 4 节需要此输入。

将第 2 条的 $H$ 矩阵作乘法 Fourier 展开及 Cauchy，得到对任何 $0\le u_d\le1$
$$\sum_{d,m\in S_d}u_d k_{dm}
=\delta q N\sum_d u_d p_d+O(q^{7/4}N).\tag{1}$$
下标表示先对 $d$ 再对 $m\in S_d$ 求和。这里的主项是 $N^{-1}(\sum_d u_d|S_d|)(\sum_b|S_b|)$。缺失的 $O(q)$ 格至多影响 $O(qN)$，其余频率的总误差由 Parseval 至多为 $O(q^{3/4}\delta qN)$。下文记 $B=\sum_{d,m\in S_d}k_{dm}$，故 $B/(q^2N)=\delta^2+O(q^{-1/4})$。

## 2　不加任何筛选假设的上界

**命题。** $\delta\le 1/2+O(q^{-1/4})$。更精确地，
$$\delta\left(2\delta^2-\delta+\operatorname{Var}_d p_d\right)\le O(q^{-1/4}).\tag{2}$$

证明。固定非例外 $d$，记
$$e_z(m)=\sum_{w:(z,w)\ \mathrm{有效}}(f_d(m r_{dzw})-p_d).$$
在 $m$ 上用 Parseval，归一化 Fourier 系数记为 $\widehat f_d$。于是
$$\frac1N\sum_m\sum_z|e_z(m)|^2
=\sum_{\chi\ne1}|\widehat f_d(\chi)|^2\|M_{d,\chi}\mathbf 1\|_2^2
\ll p_d(1-p_d)q^{5/2}.$$
因为 $\|\mathbf 1\|_2^2\le q$。任意固定 $m$ 的误差可以很大，故不能直接将其替换成均值。对全部 $d,z,m$ 作 Cauchy 才得到
$$\sum_{d,z,m}|e_z(m)|\ll q^{11/4}N.$$

当 $m\in S_d,z\in Z_{dm}$ 时，该行所有命中 $S_d$ 的有效列均在 $Z_{dm}$ 外。故
$$p_d q+e_z(m)-O(1)\le q-k_{dm}.$$
先在 $Z_{dm}$ 中求和，再对 $d,m\in S_d$ 求和，得
$$\sum_{d,m\in S_d} k_{dm}^2
\le q\sum_{d,m\in S_d}(1-p_d)k_{dm}+O(q^{11/4}N).$$
左侧用 $k^2\ge2\delta qk-\delta^2q^2$，右侧在 (1) 中取 $u_d=1-p_d$。除以 $q^3N$ 后得到
$$\delta^3\le\delta(\delta-\mathbb E_d p_d^2)+O(q^{-1/4}),$$
即 (2)。若 $\delta\ge1/2$，则直接推出所述上界。若 $\delta=1/2-o(1)$，还得到各层密度的方差趋零。

**限制。** 对 $\delta<1/2$，一个正则图可以有大小为 $\delta q$ 的独立集，例如平衡完全二部图的子图。逐行度数控制本身不保证独立数为 $o(q)$。这个图论例子只解释计数的缺口，不声称实际的乘子矩阵能实现该图。

## 3　去掉复杂度限制所需的一个四阶矩条件

定义实矩阵 $T_{dm}$，有效格填 $f_d(mr_{dzw})-p_d$，其他格及例外层填零。记
$$\mathcal T=\frac{1}{qNq^4}\sum_{d,m}\operatorname{tr}((T_{dm}T_{dm}^*)^2).$$
若 $\delta$ 下界是正常数，则必有 $\mathcal T\gg_\delta1$。定量地，
$$\delta\ll q^{-1/8}+\mathcal T^{1/12}.\tag{3}$$
事实上，$m\in S_d$ 时，对 $Z_{dm}$ 的指标向量作二次型估计给出 $p_d k_{dm}\le \|T_{dm}\|+O(1)$，包括 $k=0$。对 $p_d<\delta/4$ 的层不能直接用平凡上界扣掉 $B$，而应在 (1) 取 $u_d=1_{p_d\ge\delta/4}$。该式的精确误差 $O(q^{3/4}\delta qN+qN)$ 保证只要 $\delta$ 大于充分大常数乘 $q^{-1/8}$，这些高密度层贡献 $\gg\delta^2q^2N$。故
$$\delta^3 q^2N\ll\sum_{d,m}\|T_{dm}\|+O(q^2N/q)
\le q^2N\,\mathcal T^{1/4}+O(qN).$$
这给出 (3)。最后一步用最大奇异值四次幂至多为所有奇异值的四次幂之和。

**尚缺的估计。** 若能对任意这样的集合族证明 $\mathcal T=o(1)$，即可排除正密度反例。展开后每个加数是在同一个 $m$ 上的四个移位值的乘积。它们共享乘子，不能假设独立；第 2 节的二阶矩只处理行和，未给出这一步。

## 4　倒数加法筛选的幂次上界

令 $K$ 的特征为 $p$，$\psi_E(x)=\exp(2\pi i\,\mathrm{Tr}_{E/\mathbb F_p}(x)/p)$。定义 $g_d(x)=f_d(1/x)$（$x\ne0$），在零点任意补 0 或 1。记 $\widehat g_d(\lambda)$ 为全体 $E$ 上归一化加法 Fourier 系数，$\Lambda_+=\max(1,\max_d\sum_\lambda|\widehat g_d(\lambda)|)$。则
$$\boxed{\delta\ll q^{-1/8}\Lambda_+^{1/2}.}$$

证明。对每个 $\lambda\ne0,m\ne0$，在有效格取矩阵
$$A_{zw}=\psi_E(\lambda/(m r_{dzw})).$$
两行内积的相位为 $K$ 上如下有理函数的绝对迹：
$$R(w)=\sum_{i=0}^2(\lambda/m)^{q^i}
\left((r_{dz}^{(i)}(w))^{-1}-(r_{dz'}^{(i)}(w))^{-1}\right).$$
上标只共轭系数，不改变形式变量。由输入 3，除有界多个行对（每行计）外，它有一个简单极点，其主部不可能被别项抵消。故它在代数闭包上也不能写成 $H^p-H+\mathrm{const}$，因为后者每个极点阶都是 $p$ 的倍数。用有理函数加法特征和的 Weil 界，得内积 $O(\sqrt q)$，删掉有界个格只增加常数。可参阅 [Cochrane–Pinner, Using Stepanov’s Method for Exponential Sums](https://www.math.ksu.edu/~cochrane/research/stepmix.pdf)，其中介绍有理函数的特征和界与退化化简。Gram 矩阵每行绝对值和 $O(q^{3/2})$，故 $\|A\|\ll q^{3/4}$。

在 $Z_{dm}$ 对应子方阵上展开 $g_d(1/(m r_{dzw}))$，由无四边形及上述谱界得
$$p_d k_{dm}\ll \Lambda_+q^{3/4}.$$
因为零频率与 $p_d$ 相差至多 $q^{-3}$。每个非空层对 $m\in S_d$ 求和时 $|S_d|/p_d=N$，故 $B\ll\Lambda_+q^{7/4}N$。结合 (1) 即得结论。

**例子。** 若每层完整保留所有满足
$$\mathrm{Tr}_{E/\mathbb F_p}(\lambda_d/m)\in I_d$$
的 $m$，其中 $\lambda_d\ne0$，$I_d$ 是模 $p$ 循环区间，则 $\Lambda_+\ll1+\log p$。这里在零点按同一规则补值，沿满射线性映射拉回不改变归一化 Fourier 绝对和，区间的界由几何级数给出。更一般地，每层保留任一加法仿射子空间的全部非零元素的倒数时，$\Lambda_+=1$。允许各层在 v4 的乘法判据和本节判据间分别选绝对和较小的一个，因为估计是逐层完成的。

## 5　核验边界

配套脚本对小域中的随机删线集直接核对 Parseval、独立子方阵约束的计数形式、四阶矩以及倒数加法矩阵。有限计算不证明任何渐近估计。

脚本使用 NumPy。对 $q=5,7,8,9,11,13,16$ 核对所有标号层的随机样例。逐行约束测试从候选邻居中贪心选取局部独立集，不假定随机删线后的整族无四边形。对 $q\le 9$ 枚举全部非零加法频率，较大域每层抽取 48 个。数值谱测试使用剔除直接几何退化情况后的矩阵，不替代对额外代数例外行的理论处理。
