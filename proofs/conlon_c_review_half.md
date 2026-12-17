# C 复核：单层局部稳定性在所有奇数域上失败

复核 [C 报告](../parallel/C_combinatorial/report.md)。下文以该报告的记号为准。

## 1. 一个半密度反例（直接证明）

任取奇数域。在每对 $\{u,-u\}\subset K^\times$ 中选一个代表，组成 $T$。令
$$
S=K,\qquad b_0(s)=s^2,\qquad \lambda(u,r,s)=2s/u,
\qquad U=\{(u,r,s):u\in T,\ r\ne0,\ s\in K\}.
$$
同纤维标号互异。异纤维匹配的保留条件化为 $0=\delta(1/u+1/v)$，因为
$$
2s/u-2(s+\delta)/v-(1/u-1/v)(2s+\delta)
=-\delta(1/u+1/v).
$$
合法匹配有 $\delta\ne0$，而 $u,v\in T$ 不可能相反。因此 $U$ 独立，$A(b_0|_S)=2$，
$$
\boxed{\theta(2/q,q)\ge 1/2.}
$$
对每个固定 $\varepsilon>0$，所有充分大的奇数域都有 $\theta(\varepsilon,q)\ge1/2$。C 的 LS 及 §8 第一步（即使只许团上常值的余项）均被否定。此例不否定排除满标号或常数改进。

这个标号来自真实的查表函数。令 $be\ne0$ 时 $\alpha=a^2-(b^2/e)^2$，其他处取 $a^2$。在折点 $P=(s,u)$，次斜率 $m=s-r/u$ 的高度斜率为 $2sm-s^2$，包括 $m=s$ 时的星线值。因此选中时刻的每个折点都完全共面。它不反驳 LS2，也没有给出整体无四边形稠密族。即使把每个未选时刻的折点标号随意改动，此独立集仍在。

## 2. C 命题 4.4 可统一到所有非零参数

对 $t_{u,r}=\kappa r/u^2$，$\kappa\ne0$，归一化 $x=v/u, R=r/r'$。匹配冲突等价于
$$
\kappa x^2 R^2-P(x) R+\kappa x=0,\qquad
P=(\kappa+1)(x^3+1)-x^2-x,
$$
需 $x\notin\{0,1\},R\notin\{0,1,x\}$。这由 $(\kappa x^2 R-\kappa)(R-x)=R(1-x)^2(1+x)$ 立得。

若 $\kappa\ne-1$，判别式 $P^2-4\kappa^2x^3$ 不可能在代数闭包上是平方。否则 $(P-Q)(P+Q)=4\kappa^2x^3$，两因子都是单项式，和却有四项。这在每个奇特征成立。系数本原，故曲线几何不可约。代入 $R=1$ 得 $-(\kappa+1)(x-1)^2(x+1)$，其余禁线也都不是分量。由[统一 Lang–Weil 界](https://terrytao.wordpress.com/wp-content/uploads/2021/05/expander-book.pdf#page=205)有 $q+O(\sqrt q)$ 个合法解，常数与 $\kappa$ 无关。若 $\kappa=-1$，取 $R=1/x$、$x\ne0,\pm1$ 即可。故这个闭式族在充分大的奇数域上没有满标号。这个计数本身不能排除稠密独立子集。

## 3. 可用部分和勘误

- 定理 R 的求和与指数正确，条件是采用 C 引用的 v10 输入。$d=0$ 时两边皆零，$d=1$ 时 $U_X$ 为空，单独略过即可。引理 2.1 是方向向量秩判据。R′ 在第二条件失败时直接用 $|U_X|<\varepsilon^{-1}\sum_{P}m_P$，其中 $P$ 取所选星线上异于 $X$ 的点。求和得原稿误差，LS2 仍有意义。
- 引理 4.2 的消元如 §1。引理 4.6 的列顺序取 $d_s,v_{s,u},d_{s'},v_{s',v}$，行列式为 $(s'-s)[\beta(u-v)+\zeta v-\zeta' u]$。同一 $s$ 的不同折点另用投影验证，因 $\delta\ne0$ 不会冲突。
- 引理 T 的恒等式可用。其相对误差 $1/(\delta q)$ 一般应改成 $O(1/(\delta q))$（$\delta q\ge2$）。写 $D=\sum d(d-1)$，则相对误差至多 $\max(1/(q-1),q/(\delta q^2-q))$，用 $D\ge q|\mathcal L|(\delta q-1)$ 和片内上界即可。特别地，若某一个时刻的局部独立数在该片上平均为 $o(q^3)$，则 $D=o(q^6)+O(q^5)$，已足够推出 $M=o(q^4)$。这不自动给出 CL 上界。
- C §3.1 的加权吻合与扰动界可直接复用。§4.1 的有限规模 LP 或 SDP 数值不推出对所有谱方法的不可能性。

[直接几何核对](../experiments/verify_conlon_generic_walk.py)对 $q=3,5,7,9,11,13,17,19$ 枚举 §1 独立集的全部远点，包括时刻零，均无重复。见[输出](../notes/checks/2026-12-17-generic-walk.txt)。
