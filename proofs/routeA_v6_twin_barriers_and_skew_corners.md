# Conlon 四边形问题 · Route A v6
## 零退化算子迹、斜角点分解与「线性 vs 二次」双生障碍定理

2026-12-15 · 研究草稿，承接 v3–v5 及 $\mathbb{F}_q^3$ 小靶定理。附带 [verify_conlon_v6.py](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/verify_conlon_v6.py) 与 [v6_fourier_probe.py](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/v6_fourier_probe.py) 完整数值复现。

---

## 1　核心进展概览

围绕主攻目标 $M_4(q) = o(q^4)$（等价于 v3 的部分拉丁方 $N(q) = o(q^4)$），本版完成四项实质推进：

1. **全时间零退化迹恒等式（定理 1）**：证明对任意满足相邻时刻不同 $t_1 \ne t_2, t_2 \ne t_3, t_3 \ne t_4, t_4 \ne t_1$ 的四元组（**允许**对角时刻相同 $t_1 = t_3$ 或 $t_2 = t_4$），空心切片矩阵乘积迹 $\operatorname{Tr}(A_{t_1} A_{t_2} A_{t_3} A_{t_4})$ **没有任何退化项**（自动保证四条线互异且四个交点互异）。
2. **「线性 vs 二次」双生障碍定理（定理 2）**：构造出阶 $q^2$ 的**满密度完整拉丁方** $H \subset (K^2)^3$（$|H| = q^4, \delta = 1$，4 维线性子空间，其核曲线横跨 Vandermonde 矩曲线 $\{1, t, t^2, t^3\}$），使得所有 4-互异时刻的四环数 $\Lambda_{\mathrm{distinct}}(H) = 0$ **恒成立**（其全部 $q(q-1)(q-1)^2 q^4 \approx q^8$ 个四环均为重复时刻平行四边形）。与 v5 的二次宿主（$\Lambda_{\mathrm{rep}} = 0$、$\Lambda_{\mathrm{distinct}} = \Theta(q^8)$）并列，严格证明：**任何只计 4-互异时刻或只计重复时刻的单一泛函都不可能独立证明 $N(q) = o(q^4)$；成功证明必须将两者（或将 v4 的 Fourier $\ell^4$ 能量界 $\|\widehat{1_S}\|_{\ell^4}^4 \le 6q^{-7}$ 与 $\Lambda_{\mathrm{distinct}} = 0$）耦合。**
3. **切片转移矩阵与非回退斜角点的精确 Fourier 谱公式（定理 3）**：
   - 切片转移 $\{0,1\}$-矩阵 $N_{u,v}$（$u \ne v$）在三维 Fourier 基下精确酉等价于 $q^3 \widehat{1_S}(u\theta_1 - v\theta_2, \theta_1 - \theta_2)$；
   - 固定对角切片 $(0,1)$ 后，无四环退化为 $K^3 \times K^3$ 上 $(q-2)$ 个斜率 $\lambda \in K \setminus \{0, -1\}$ 的**斜角点计数函数** $P^{(\lambda)}(u,v) = \sum_{h \ne 0} 1_{\tilde S}(u-h, v) 1_{\tilde S}(u, v-\lambda h)$ 的近似支集不交问题，并给出 $\widehat{P^{(\lambda)}}(\alpha, \beta)$ 的精确 6 维卷积公式。
4. **全秩光滑二次宿主基准（命题 4）**：构造 $K^6$ 中满足**最优平方根 Fourier 均匀性** $\max_{\zeta \ne 0} |\widehat{1_S}(\zeta)| = q^{-4}$ 的 4 维全秩二次超曲面 $S_{\mathrm{quad}}$（由 $\mathbb{F}_{q^2}$ 上 $X^2 + \alpha Y^2$ 给出，$|S_{\mathrm{quad}}| = q^4$），验证其在每个互异时刻四元组上均产生均匀正密度的四环（总和匹配随机预测 $\delta^4 q^8$），确认线性 Fourier 大系数是阻碍均匀四环生成的唯一代数来源。

---

## 2　全时间零退化算子迹恒等式

设 $K = \mathbb{F}_q$，$S \subseteq K^3 \times K^3 = K^6$（$|S| = M = \delta q^4$），$P = (a, b)$ 对应直线 $(x, ax+b)$，$E_t(a,b) = ta + b$，$R_t = \ker E_t = \{(v, -tv) : v \in K^3\}$。对每个 $t \in K$，定义 $S \times S$ 上的矩阵：
$$(J_t)_{P, Q} = \mathbf{1}_{E_t(P) = E_t(Q)}, \qquad A_t = J_t - I_S.$$

**定理 1（零退化迹恒等式）。** 对任意满足 $t_1 \ne t_2,\; t_2 \ne t_3,\; t_3 \ne t_4,\; t_4 \ne t_1$ 的 $(t_1, t_2, t_3, t_4) \in K^4$（允许 $t_1 = t_3$ 或 $t_2 = t_4$）：
1. $\operatorname{Tr}(A_{t_1} A_{t_2} A_{t_3} A_{t_4})$ 精确等于在时刻 $(t_1, t_2, t_3, t_4)$ 依次交于四个互异点的有序四条互异直线 $(P_1, P_2, P_3, P_4) \in S^4$ 的数目。特别地，$S$ 无四环当且仅当
   $$\Lambda_{\mathrm{total}}(S) := \sum_{\substack{t_1,t_2,t_3,t_4 \in K \\ t_i \ne t_{i+1} \pmod 4}} \operatorname{Tr}(A_{t_1} A_{t_2} A_{t_3} A_{t_4}) = 0.$$
2. 当 $t_1, t_2, t_3, t_4$ 两两互异时，展开 $A_{t_i} = J_{t_i} - I_S$ 有精确恒等式：
   $$\operatorname{Tr}(J_{t_1} J_{t_2} J_{t_3} J_{t_4}) = M + \sum_{\text{4 个循环三元组}} T(t_i, t_j, t_k) + \operatorname{Tr}(A_{t_1} A_{t_2} A_{t_3} A_{t_4}),$$
   其中 $T(t_i, t_j, t_k)$ 为交点第一坐标依次为 $t_i, t_j, t_k$ 的有序仿射三角形数。若 $S$ 无四环，对所有互异四元组求和得
   $$\sum_{t_1,t_2,t_3,t_4 \text{ 互异}} \operatorname{Tr}(J_{t_1} J_{t_2} J_{t_3} J_{t_4}) = q(q-1)(q-2)(q-3) M + O(q^7) = \delta q^8 + O(q^7).$$

*证明。* (1) 取满足 $P_i \ne P_{i+1}$ 且 $E_{t_i}(P_i) = E_{t_i}(P_{i+1})$ 的 $(P_1, P_2, P_3, P_4) \in S^4$。若 $P_1 = P_3$，则 $P_1 - P_2 \in R_{t_1} \cap R_{t_2} = \{0\}$（因 $t_1 \ne t_2$），与 $P_1 \ne P_2$ 矛盾；同理 $P_2 \ne P_4$，故四条线两两互异。令交点为 $X_i = (t_i, E_{t_i}(P_i))$。相邻交点因 $t_i \ne t_{i+1}$ 必不相同。若 $X_1 = X_3$，则 $t_1 = t_3$ 且 $E_{t_1}(P_1) = E_{t_1}(P_2) = E_{t_1}(P_3)$，于是 $P_2 - P_3 \in R_{t_1} \cap R_{t_2} = \{0\}$，与 $P_2 \ne P_3$ 矛盾；同理 $X_2 \ne X_4$。故四交点亦两两互异。
(2) 当 $t_1, t_2, t_3, t_4$ 两两互异时，$\operatorname{Tr}(I_S) = \operatorname{Tr}(J_{t_i}) = \operatorname{Tr}(J_{t_i} J_{t_j}) = M$（因 $R_{t_i} \cap R_{t_j} = \{0\}$），而 $\operatorname{Tr}(J_{t_1} J_{t_2} J_{t_3}) = M + T(t_1, t_2, t_3)$。由容斥系数 $-4 + 6 - 4 + 1 = -1$ 即得原式；再由 v3 §2 的 $T \le I \le q^6$ 知三角形总贡献至多 $24(q-3)q^6 = O(q^7)$。$\square$

---

## 3　双生障碍定理：Monster A（完整线性拉丁方）与 Monster B（v5 二次宿主）

**定理 2（完整线性拉丁方的互异时刻零四环性质）。** 设 $q \ge 5$。在 $V^3 = (K^2)^3$ 中定义 4 维线性子空间
$$H = \big\{ (A, B, M_1 A + M_2 B) : A, B \in K^2 \big\}, \qquad M_1 = \begin{pmatrix} 1 & 0 \\ 0 & 2 \end{pmatrix},\quad M_2 = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}.$$
则：
1. $H$ 是阶 $q^2$ 的**完整拉丁方**（$|H| = q^4$，密度 $\delta = 1$，三个投影均双射）；
2. 对 $H$（以及 $H$ 的**任意子集** $S \subseteq H$），所有 4-互异时刻的四环数**恒为零**：$\Lambda_{\mathrm{distinct}}(S) = 0$；
3. $H$ 的全部有序四环均落在 $t_1 = t_3 \ne t_2 = t_4$ 的重复时刻上，总数恰为 $\Lambda_{\mathrm{rep}}(H) = q(q-1) q^4 (q-1)^2 = (1 - o(1)) q^8$。

*证明。* (1) $\det M_1 = 2 \ne 0$（特征 2 时改取 $\mathbb{F}_q \setminus \{0,1\}$ 中元素 $\alpha$ 置 $M_1 = \operatorname{diag}(1, \alpha)$ 即可），$\det M_2 = -1 \ne 0$，故任意两组坐标唯一确定第三组。
(2) 对每个 $t \in K$，$R_t$ 中元素形如 $A = v_1(1, -t)^T, B = v_2(1, -t)^T, C = v_3(1, -t)^T$。代入 $C = M_1 A + M_2 B$ 并左乘 $(t, 1)$ 消去 $v_3$，得
$$-t v_1 + (1 - t^2) v_2 = 0 \implies (v_1, v_2, v_3) \propto (1 - t^2,\; t,\; 1 - 2t^2).$$
于是 $\dim(H \cap R_t) = 1$，生成元为
$$w(t) = \big(1 - t^2,\; t,\; 1 - 2t^2;\;\; -t + t^3,\; -t^2,\; -t + 2t^3\big) \in K^6.$$
注意到 $w(t)$ 的六个分量线性张成全部四个单项式 $\{1, t, t^2, t^3\}$。若 $(t_1, t_2, t_3, t_4)$ 两两互异，由 Vandermonde 行列式非零知 $w(t_1), w(t_2), w(t_3), w(t_4)$ 在 $K^6$ 中线性无关，故四步闭链方程 $\sum_{i=1}^4 \lambda_i w(t_i) = 0$（$\lambda_i \ne 0$）**无解**！从而 $\Lambda_{\mathrm{distinct}}(H) = 0$。
(3) 当 $t_1 = t_3 \ne t_2 = t_4$ 时，$w(t_1), w(t_2)$ 线性无关，方程 $\lambda_1 w(t_1) + \lambda_2 w(t_2) + \lambda_3 w(t_1) + \lambda_4 w(t_2) = 0$ 等价于 $\lambda_3 = -\lambda_1 \ne 0, \lambda_4 = -\lambda_2 \ne 0$，恰给出 $q(q-1) \cdot q^4 \cdot (q-1)^2$ 个平行四边形。$\square$

### 结构对照与 Fourier $\ell^4$ 判别表

定义概率归一化 Fourier 变换 $\widehat{1_S}(\zeta) = q^{-6} \sum_{P \in S} \psi(-\langle \zeta, P \rangle)$。由 Parseval 及 v4 §1 的能量界 $\mathcal{E}(S) \le 6q^{11}$，**任何无四环族必满足**：
$$\|\widehat{1_S}\|_{\ell^4}^4 = \sum_{\zeta \in K^6} |\widehat{1_S}(\zeta)|^4 = \frac{\mathcal{E}(S)}{q^{18}} \le 6\, q^{-7}.$$

| 典型族（规模 $\delta q^4$） | $\Lambda_{\mathrm{rep}}(S)$ | $\Lambda_{\mathrm{distinct}}(S)$ | $\max_{\zeta \ne 0} |\widehat{1_S}(\zeta)|$ | $\|\widehat{1_S}\|_{\ell^4}^4$ | 排除机制 |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **Monster A**（4D 线性拉丁方子集） | $\Theta(\delta^4 q^8)$ | **$0$** | $\delta q^{-2}$（$q^2$ 个频率） | $\Theta(\delta^4 q^{-6})$ | **违反 v4 的 $\ell^4$ 能量界（$\le 6q^{-7}$）** |
| **Monster B**（v5 二次宿主） | **$0$** | $\Theta(\delta^4 q^8)$ | $\delta q^{-2}$（$q$ 个频率） | $\Theta(\delta^4 q^{-7})$ | 触及 v4 能量上界，由 v1 谱混合杀掉 |
| **v2 双线性宿主**（$a_3 = mb$） | $O(q^6)$ | $\Theta(\delta^4 q^8)$ | $q^{-3}$（$q^4$ 个频率） | $\Theta(q^{-8})$ | 由 v2 交换群 Fourier + Weil 界杀掉 |
| **全秩光滑二次簇**（$X^2 + \alpha Y^2$） | $O(q^6)$ | $\Theta(\delta^4 q^8)$（逐点均匀） | **$q^{-4}$（最优平方根界）** | $\Theta(q^{-8})$ | 所有时间四元组均均匀涌现四环 |

---

## 4　切片转移谱与非回退斜角点（Skew Corners）精确公式

### 4.1 切片转移矩阵的酉 Fourier 表示
对任意 $u \ne v \in K$，定义 $q^3 \times q^3$ 的 $\{0,1\}$-矩阵 $(N_{u,v})_{y_1, y_2} = \mathbf{1}_{\exists P \in S:\; E_u(P)=y_1, E_v(P)=y_2}$。在 $K^3$ 标准正交 Fourier 基 $e_\theta(y) = q^{-3/2} \psi(\theta \cdot y)$ 下，有精确酉等价公式：
$$\big(\mathcal{F}_3^* N_{u,v} \mathcal{F}_3\big)_{\theta_1, \theta_2} = q^3\, \widehat{1_S}\big(u \theta_1 - v \theta_2,\;\; \theta_1 - \theta_2\big).$$
当 $(\theta_1, \theta_2)$ 遍历 $(K^3 \times K^3) \setminus \{(0,0)\}$ 时，$(u\theta_1 - v\theta_2, \theta_1 - \theta_2)$ 双射遍历 $K^6 \setminus \{0\}$。

### 4.2 对角切片 $(0,1)$ 上的非回退斜角点分解
用 $(u_0, v_1) = (E_0(P), E_1(P)) \in K^3 \times K^3$ 重参数化 $S$ 为 $\tilde S \subseteq K^3 \times K^3$，记 $g = 1_{\tilde S}$。对每个 $\lambda = \frac{1-t}{t} \in K \setminus \{0, -1\}$（对应中间切片 $t \in K \setminus \{0, 1\}$），定义非回退两步矩阵/斜角点函数：
$$P^{(\lambda)}(u, v) := \big(N_{0, t} N_{t, 1} - N_{0, 1}\big)_{u, v} = \sum_{h \in K^3 \setminus \{0\}} g(u - h,\; v)\, g(u,\; v - \lambda h) \in \mathbb{Z}_{\ge 0}.$$
其精确 6 维 Fourier 系数为：
$$\widehat{P^{(\lambda)}}(\alpha, \beta) = q^3 \sum_{\theta \in K^3} \widehat{g}\big(-\lambda \theta,\;\; \beta - \theta\big)\, \widehat{g}\big(\alpha + \lambda \theta,\;\; \theta\big) - \widehat{g}(\alpha, \beta).$$

**稠密双线性分离（消除 $K^6$ 稀疏对角污染）：**
取满足 $\delta^2 q^5 - \delta q^4 \le 2 I_{t_\lambda} \le 4 q^5$ 的好斜率集 $\Lambda_0$（当 $I \le q^6$ 时自动有 $|\Lambda_0| \ge q/2 - 2$），将其平分为不交两半 $\Lambda_1 \sqcup \Lambda_2$，置 $F_j = \sum_{\lambda \in \Lambda_j} P^{(\lambda)}$（$j=1,2$）。则 $F_1, F_2$ 是 $K^6$ 上**常数密度、有界 $L^2$ 范数**的非负函数：
$$\mathbb{E}[F_j] \ge \frac{\delta^2}{4} - O(q^{-1}), \qquad \mathbb{E}[F_j^2] \le 2 + O(q^{-1}),$$
而无四环迫使对典型切片对 $(0,1)$ 有 $\mathbb{E}[F_1 F_2] \le O(q^{-1})$，故非零频率必然发生**宏观负相干**：
$$\sum_{(\alpha, \beta) \in K^6 \setminus \{0\}} \widehat{F_1}(\alpha, \beta)\, \overline{\widehat{F_2}(\alpha, \beta)} \le -\frac{\delta^4}{16} + O(q^{-1}).$$
（作为对照，在随机集上因 $\Lambda_1 \cap \Lambda_2 = \varnothing$，上式左侧为 $o(1)$，彻底消除了直接展开 $\operatorname{Tr}(J^4)$ 时的 $+M$ 稀疏对角项污染。）

---

## 5　下一阶段（Route A v7）精准攻坚目标

双生障碍定理与 $F_1, F_2$ 宏观负相干不等式把 $o(q^4)$ 的剩余缺口压缩为一个非常干净的**加性/代数二分问题**：

1. **为什么 $F_1, F_2$ 会产生 $-\delta^4/16$ 的宏观负相干？**
   展开 $\widehat{F_j} = \widehat{Q_{\Lambda_j}} - |\Lambda_j| \widehat{g}$ 可知，其中含 $\widehat{g}$ 的线性交叉项贡献恒为 $-\frac{\delta}{16} + O(q^{-1})$，故无四环等价于二次卷积算子满足异常上界：
   $$\sum_{(\alpha, \beta) \ne (0,0)} \widehat{Q_{\Lambda_1}}(\alpha, \beta)\, \overline{\widehat{Q_{\Lambda_2}}(\alpha, \beta)} \le \frac{\delta - \delta^4}{16} + O(q^{-1})$$
   （随机集上该值为 $+\frac{\delta}{16}$；Monster A 上因 $\widehat{g}$ 集中在 2 维子空间 $H^\perp$ 使该值跌至 $\frac{\delta(1-\delta)}{16}$，但被 $\|\widehat{g}\|_{\ell^4}^4 \le 6q^{-7}$ 排除！）。
2. **v7 主攻引理**：利用 $\|\widehat{g}\|_{\ell^4}^4 \le 6q^{-7}$（排除 Monster A 型二维线性集中）与部分拉丁方结构，分析 $\sum_{(\alpha,\beta)\ne 0} \widehat{Q_{\Lambda_1}} \overline{\widehat{Q_{\Lambda_2}}}$ 何时能低于 $\frac{\delta}{16} - \Omega(\delta^4)$——检查是否唯有当 $g$ 具有高阶（二次/双线性，$U^3$ 型）相位结构（即落在 v1/v2/v4 型低秩代数宿主附近）时才可能发生，从而闭合「伪随机 $\implies \Lambda_{\mathrm{distinct}} > 0$，结构化 $\implies$ 落入已知宿主或违反 $\ell^4$ 能量界」的完整二分证明！
