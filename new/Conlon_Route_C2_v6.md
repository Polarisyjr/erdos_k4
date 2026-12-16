# C2 v6　乘法频率的四阶矩与剩余的四频相关

研究草稿。以下推导以 v4 的几何、逐行特征和估计以及 v5 的混合式为输入，未经独立审稿。只讨论该特定直线族。

## 1　结论

令 $K=\mathbb F_q,E=\mathbb F_{q^3}, U=E^\times,N=q^3-1$，取基 $1,\theta,\gamma$。直线为
$$\ell_{d,m}(t)=(t,m(t+\theta+d\gamma)),\quad d,t\in K,\ m\in S_d\subset U.$$
设没有四条不同直线循环相交于四个不同的有限点。记 $p_d=|S_d|/N,\ \delta=\mathbb E_d p_d$。在乘法对偶群上用加法记频率，令
$$a_d(i)=N^{-1}\sum_{m\in U}(1_{S_d}(m)-p_d)\overline{\chi_i(m)},\qquad b_d=|a_d|.$$
于是 $a_d(0)=0$，$\sum b_d^2=p_d(1-p_d)=v_d$。定义
$$D_d=\sum_s\left(\sum_i b_d(i)b_d(i-s)\right)^2,\qquad
\Lambda=\max(1,\max_d\|b_d\|_1).$$
下面推出
$$\boxed{\delta\ll q^{-1/4}+(\mathbb E_d D_d/q)^{1/9}},\qquad
\boxed{\delta\ll q^{-1/8}\Lambda^{1/4}}.$$
后一式用 $D_d\le v_d\|b_d\|_1^2$，这是将自相关写成平移向量之和后用三角不等式。故 $\Lambda=o(\sqrt q)$ 足够。不能把本论证原样用于倒数加法频率，因乘以 $m$ 在那里不对应相位平移。

例如，若各层为任意若干乘法陪集之并，所在子群指数至多 $h$，则每层 Fourier 支撑至多 $h$，$\Lambda\le\sqrt h$，从而 $\delta\ll(h/q)^{1/8}$。这包括 $h=o(q)$，但尚不涵盖任意范数值筛选时的指数 $q-1$。若每层按范数离散对数选至多 $k$ 个区间，则由 v4 的几何级数估计，$k\log q=o(\sqrt q)$ 足够。

## 2　逐频四阶矩

使用 v4 第 2、3 节的有效格、比值 $r_{dzw}$ 和行列删除规则，空行列补零至 $q$，例外层全零。记 $M_i$ 在有效格为 $\chi_i(r_{dzw})$，余处零，省略 $d$。对 $i\ne0$，v4 给出每行与除 $O(1)$ 行之外的其他行内积为 $O(\sqrt q)$。例外行对用 $q$。所以
$$\mathrm{tr}((M_i M_i^*)^2)=\sum_{z,z'}|\langle M_i(z,:),M_i(z',:)\rangle|^2\ll q^3.$$
这里保留了逐行估计，比仅用算子范数乘 Frobenius 范数所得的 $O(q^{7/2})$ 强。对任意四个非零频率，
$$|C_{ijkl}|=|\mathrm{tr}(M_i M_j^* M_k M_l^*)|\ll q^3.$$
事实上先对两个矩阵乘积用 Frobenius Cauchy，再用
$\|M_iM_j^*\|_F^2=\mathrm{tr}(M_i^*M_i M_j^*M_j)\le\|M_i^*M_i\|_F\|M_j^*M_j\|_F$。

令 $T_{dm}=\sum_{i\ne0}a_d(i)\chi_i(m) M_i$。其有效格为 $1_{S_d}(mr_{dzw})-p_d$。取所有 $m$ 的均值，正交性给出精确公式
$$\mathcal T_d=q^{-4}\mathbb E_m\mathrm{tr}((T_{dm}T_{dm}^*)^2)
=q^{-4}\sum_{i-j+k-l=0} a_i\bar a_j a_k\bar a_l C_{ijkl}
\ll D_d/q.$$
这里省略层标，和只取非零频率，按 $s=i-j=l-k$ 分组即得最后一步。未假设四个移位独立。

## 3　只在选中的中心使用 Hölder

沿用 v5 第 1 节定义的 $k_{dm}$。记 $I=\{d:p_d\ge\delta/4\}$。由 v5 式 (1) 的精确误差，
$$\frac1{q^2N}\sum_{d\in I,m\in S_d} k_{dm}
=\delta\mathbb E_d[1_I p_d]+O(q^{-1/4}\delta+q^{-1}).$$
若 $\delta>Cq^{-1/4}$ 且常数充分大，右侧至少为 $\delta^2/2$。无四边形条件给出 $p_d k_{dm}\le\|T_{dm}\|_{\rm op}+O(1)$，因为邻居子方阵上每行至多缺有界个格，其余全为 $-p_d$。设 $A=\{(d,m):d\in I,m\in S_d\}$，其归一化测度至多 $\delta$。于是
$$\delta^3\ll\mathbb E_{d,m}1_A\|T_{dm}\|_{\rm op}/q+O(\delta/q)
\le\delta^{3/4}(\mathbb E_d\mathcal T_d)^{1/4}+O(\delta/q).$$
吸收误差得 $\delta^9\ll\mathbb E_d\mathcal T_d$。结合第 2 节及 $\mathbb E D_d\le\delta\Lambda^2$ 即得两式。这里还将 v5 式 (3) 的指数从 $1/12$ 改为 $1/9$。

## 4　哪些频率仍未控制

只要四个位置有任意两处相同，其总贡献绝对值之和就为 $O(v_d^2/q)$。例如 $i=j$ 强制 $k=l$，权重和为 $v_d^2$。若 $i=k$，则 $\sum_j b_j b_{2i-j}\le v_d$，再对 $i$ 加权求和即可。其余四种位置由相同推理覆盖，无须除以 2。

因此只剩四个互异非零频率满足 $i+k=j+l$ 的带符号和。若 $\delta$ 恒有正下界，则此和除以 $q^4$ 后在各层的平均实部须有正下界。若能证明该平均实部为 $o(1)$，就能排除正密度。尚无此证明。

直接取绝对值的限制确实存在。随机独立以概率 $1/2$ 保留每个元素，对非平凡频率有 $\mathbb E|a_i|^2=1/(4N)$，$\mathbb E|a_i|^4\le 3/(16N^2)$（展开独立随机符号，只有成对指标留下）。由 Hölder 插值得 $\mathbb E|a_i|\gg N^{-1/2}$。故存在集合满足 $\|b\|_1\gg\sqrt N$，继而 $D\ge\|b\|_1^4/N\gg N$。这只说明不能对任意指示函数直接断言 $D=o(q)$，没有构造无四边形反例。

## 5　复算

运行 python3 verify_conlon_C2_v6.py，依赖 NumPy。对七个域的全部层，使用直接几何删格，枚举所有非平凡乘法频率。核对随机指示函数的矩阵 Parseval、能量上界及四阶矩不等式。在第 0、1 层另用八个频率的实函数直接展开有序四元组并核对重复频率界。小域不代替 v4 的代数例外处理或渐近证明。

| q | 有效有序三元组数 | 最大单频四阶迹除以 q³ |
|---|---:|---:|
|5|20|0.224|
|7|74|0.40817|
|8|162|0.62326|
|9|292|0.75382|
|11|632|1.03312|
|13|1056|1.03797|
|16|2376|1.24701|
