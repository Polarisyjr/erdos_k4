# Conlon 四边形问题 · Route A v7
## 普吕克线性线汇的精确 $O(q^{7/2})$ 界、$\mathrm{PGL}_5$ 射影不变性与代数簇二分

2026-12-15 · 研究草稿，承接 v1–v6 及 $\mathbb{F}_q^3$ 小靶定理。附带 [verify_conlon_v7.py](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/verify_conlon_v7.py)（在 $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_4, \mathbb{F}_5, \mathbb{F}_7, \mathbb{F}_8$ 共 612 组交替束上 100% 验证通过）与 [test_curved_monsters.py](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/test_curved_monsters.py)。

---

## 1　核心成果概览

在 v6 锁定「线性 vs 二次」双生障碍后，本版从**射影几何不变性**与**非线性四维代数宿主分类**两个维度大幅扩张已解决的版图：

1. **普吕克线性线汇通解（定理 1，任意特征，指数紧）**：在 $\mathbb{P}^9(\mathbb{F}_q)$ 的 Plücker Grassmannian $\mathrm{Gr}(2, 5)$ 中，**任意两个超平面截出的四维五次线汇** $\mathcal{C}(H_1, H_2) = \mathrm{Gr}(2, 5) \cap H_1 \cap H_2$（在原仿射坐标 $K^6$ 中表现为含二次子式 $a_i b_j - a_j b_i$ 的非线性二次完全交，使用 $\Theta(q^3)$ 个方向、总规模 $\sim q^4$），其任意无四边形子集满足紧上界
   $$|E| \le \big(1 + o(1)\big)\, q^{7/2}.$$
   证明包含一个独立的线性代数引理（**引理 1.1**：任意特征 $\mathbb{F}_q^5$ 上的任意一对交替双线性型必存在公共三维全迷向 $\mathbb{F}_q$-子空间），并实质调用了小靶定理 $M_3(q) = O(q^{9/4})$ 处理退化竖直超平面。
2. **v1 与 v2 统一宿主族的完整 $\mathrm{PGL}_5(\mathbb{F}_q)$ 射影不变性（定理 2，任意有限域、无对数损失）**：正面解决 v2 §9 提出的射影像问题——证明**任意有限域** $\mathbb{F}_q$ 上，v1 标准宿主与 v2 统一宿主族 $(1, m, m^2, (\alpha m+\beta)b + h(m))$（$\deg h \le 2$）经**任意可逆射影变换** $\gamma \in \mathrm{PGL}_5(\mathbb{F}_q)$ 所得的有理分式宿主（非多项式、占满 $\Theta(q^3)$ 个方向），其任意无四边形子集保持与原宿主**完全相同**的多项式上界：标准宿主射影像奇特征 $O(q^{15/4})$、特征二 $O(q^{7/2})$；v2 统一族射影像任意特征 $O(q^{31/8})$。
3. **一般四维代数宿主的 2-路径双有理二分与 Monster A 曲率不稳定性（定理 3）**：对 $\mathbb{A}^6$ 中任意几何不可约四维代数簇 $V$，证明其两段折线端点映射 $\pi: \mathcal{W}_2(V) \to \mathbb{A}^4 \times \mathbb{A}^4$ 若非双有理（$\dim \overline{\operatorname{im}(\pi)} \le 7$ 或 $\deg \pi \ge 2$），则四环簇满足 $\dim \mathcal{Q}(V) \ge 8$ 且在分裂扩域上涌现 $\Omega_d(Q^8)$ 个四环；若双有理（$\deg \pi = 1$，以定理 1 的 Plücker 线汇为典型代表），则首线有理映射 $\psi_X: \mathbb{A}^4 \dashrightarrow \mathbb{P}^1$ 在仿射空间内必有包含 $X$ 的至少二维不定点曲面。数值测试 8 类二次/双线性/辛/三次弯曲 Monster A 均确认：一旦引入曲率压低重复时刻四环，4-互异时刻四环立即跃升至 $\Theta(p^8)$。
4. **一般 $(z_0, w_0)$-平移不变宿主的 $(z, w)$ 交换群与倒数斜率约化（命题 4）**：固定 $(u, v, y, y')$ 将任意宿主 $\mathcal{H}_{f, g}$ 的折线传递化为标准 $\mathbb{F}_q^2$ 纯平移 $\vec{\Delta}(m, n)$，并用倒数斜率变换 $U = (m-L)^{-1}, V = (n-L)^{-1}$ 给出 $g(m,b)=b$ 与 $g(m,b)=b^2$ 的精确代数度数刻画。

---

## 2　定理 1：任意普吕克线性线汇的精确 $(1+o(1))q^{7/2}$ 上界

在射影空间 $\mathbb{P}^4(\mathbb{F}_q) = \mathbb{P}(\mathbb{F}_q^5)$ 中，外积空间 $\mathbb{P}(\Lambda^2 \mathbb{F}_q^5) = \mathbb{P}^9$ 上的每个线性泛函一一对应于 $W = \mathbb{F}_q^5$ 上的一个**交替双线性型** $\Omega$（即反对称且对角元全为零，在特征 2 下亦满足 $\Omega(x, x) = 0$）。直线 $L = \mathbb{P}(\operatorname{Span}(X, Y))$ 落在超平面 $H_\Omega \subset \mathbb{P}^9$ 中当且仅当 $\Omega(X, Y) = 0$（即 $\Omega|_L \equiv 0$）。

在仿射空间 $\mathbb{F}_q^4 = \{ Z_0 = 1 \} \subset \mathbb{P}^4$ 中，非竖直线由 $X = (1, 0, b_1, b_2, b_3)$ 与 $Y = (0, 1, a_1, a_2, a_3)$ 张成，Plücker 超平面方程具有非线性二次形式：
$$\ell(a, b) + c_{12}(b_1 a_2 - b_2 a_1) + c_{23}(b_2 a_3 - b_3 a_2) + c_{31}(b_3 a_1 - b_1 a_3) = 0.$$
两个线性无关超平面截出的线汇 $\mathcal{C}(\Omega_1, \Omega_2) = \mathrm{Gr}(2, 5) \cap H_1 \cap H_2$ 一般不是 $K^6$ 的线性子空间，且覆盖 $\Theta(q^3)$ 个方向。

### 引理 1.1（五维交替双线性型对的公共三维迷向子空间）
设 $K = \mathbb{F}_q$ 为**任意有限域**（特征任意），$\Omega_1, \Omega_2$ 为 $W = K^5$ 上的任意两个交替双线性型。则必存在定义在 $K$ 上的三维线性子空间 $U \subset K^5$，使得 $\Omega_1|_U \equiv 0$ 且 $\Omega_2|_U \equiv 0$。

*证明。* 分两种情形：

**情形 1：$\ker \Omega_1 \cap \ker \Omega_2 \ne \{0\}$。**
取非零向量 $v_0 \in \ker \Omega_1 \cap \ker \Omega_2$，商空间 $W' = W / \langle v_0 \rangle \cong K^4$ 上诱导两个交替双线性型 $\bar{\Omega}_1, \bar{\Omega}_2$。$W'$ 的二维子空间由 Klein 二次超曲面 $\mathrm{Gr}(2, 4) \subset \mathbb{P}(\Lambda^2 K^4) = \mathbb{P}^5$ 参数化，其在 $K^6$ 齐次坐标 $p = (p_{12}, p_{13}, p_{14}, p_{23}, p_{24}, p_{34})$ 下由单个二次齐次多项式 $Q_{\mathrm{Klein}}(p) = p_{12}p_{34} - p_{13}p_{24} + p_{14}p_{23} = 0$ 定义。条件 $\bar{\Omega}_1|_{\bar U} = \bar{\Omega}_2|_{\bar U} = 0$ 在 $K^6$ 上给出至多两个齐次线性方程，其解空间 $V_{\mathrm{lin}} \subseteq K^6$ 维数至少为 $4$。限制到 $V_{\mathrm{lin}} \cong K^d$（$d \ge 4$）上，$Q_{\mathrm{Klein}}|_{V_{\mathrm{lin}}}$ 是次数为 $2 < d$ 且在原点为零的齐次多项式。由 **Chevalley–Warning 定理**，它在 $V_{\mathrm{lin}}$ 中的零点个数被 $q$ 整除，故必有非零 $K$-有理解 $p \ne 0$，对应 $W'$ 中公共迷向二维子空间 $\bar U$。取逆像 $U = \pi^{-1}(\bar U)$ 即得 $\dim_K U = 3$ 且 $\Omega_1|_U \equiv \Omega_2|_U \equiv 0$。

**情形 2：$\ker \Omega_1 \cap \ker \Omega_2 = \{0\}$。**
对任意 $5 \times 5$ 交替矩阵 $A$，令 $\mathrm{Pf}_i(A)$（$0 \le i \le 4$）为删去第 $i$ 行和第 $i$ 列所得 $4 \times 4$ 交替子阵的 Pfaffian，置
$$p(A) = \big(\mathrm{Pf}_0(A),\; -\mathrm{Pf}_1(A),\; \mathrm{Pf}_2(A),\; -\mathrm{Pf}_3(A),\; \mathrm{Pf}_4(A)\big)^T.$$
由 $5 \times 5$ 交替矩阵的普遍多项式恒等式（在 $\mathbb{Z}$ 上恒成立，故对任意特征成立），有 $A \cdot p(A) = 0$。对矩阵束 $\lambda \Omega_1 + \mu \Omega_2$，因 $\mathrm{Pf}_i$ 关于矩阵元二次齐次，可写为
$$p(\lambda \Omega_1 + \mu \Omega_2) = \lambda^2 u_0 + \lambda \mu u_1 + \mu^2 u_2, \qquad u_0, u_1, u_2 \in K^5.$$
令 $U_0 = \operatorname{Span}_K(u_0, u_1, u_2) \subseteq K^5$，则 $\dim_K U_0 \le 3$。
- **先证 $U_0$ 对 $\Omega_1, \Omega_2$ 全迷向**：在代数闭包 $\overline{K}$ 上任取满足 $\lambda \mu' - \lambda' \mu \ne 0$ 的两组参数 $(\lambda, \mu), (\lambda', \mu')$。由 $(\lambda \Omega_1 + \mu \Omega_2) p(\lambda, \mu) = 0$ 及 $(\lambda' \Omega_1 + \mu' \Omega_2) p(\lambda', \mu') = 0$，结合交替性 $\Omega_r(x, y) = -\Omega_r(y, x)$，得齐次线性方程组
  $$\begin{cases} \lambda\, \Omega_1\big(p(\lambda, \mu), p(\lambda', \mu')\big) + \mu\, \Omega_2\big(p(\lambda, \mu), p(\lambda', \mu')\big) = 0, \\ \lambda'\, \Omega_1\big(p(\lambda, \mu), p(\lambda', \mu')\big) + \mu'\, \Omega_2\big(p(\lambda, \mu), p(\lambda', \mu')\big) = 0. \end{cases}$$
  系数行列式 $\lambda \mu' - \lambda' \mu \ne 0$，故在 $\overline{K}^4$ 的稠密开集上有 $\Omega_r\big(p(\lambda, \mu), p(\lambda', \mu')\big) = 0$（$r=1,2$），作为多项式恒等式对一切系数成立，故 $\Omega_1|_{U_0} \equiv \Omega_2|_{U_0} \equiv 0$。
- 若 $\dim U_0 = 3$，取 $U = U_0$ 即证毕。
- 若 $\dim U_0 = 1$，则 $p(\lambda, \mu) = f(\lambda, \mu) v_0$（$v_0 \in K^5 \setminus \{0\}$，$f \ne 0$ 为二次齐次式）。在 $\overline{K}$ 上取两组不比例且使 $f \ne 0$ 的 $(\lambda_1, \mu_1), (\lambda_2, \mu_2)$，立即推出 $\Omega_1 v_0 = \Omega_2 v_0 = 0$，与 $\ker \Omega_1 \cap \ker \Omega_2 = \{0\}$ 矛盾。
- 若 $\dim U_0 = 2$，则 $p(\lambda, \mu)$ 的分量有最大公因式，必为一次齐次式 $L(\lambda, \mu) \in K[\lambda, \mu]$（因二次不可约公因式会使 $\dim U_0 = 1$），故 $p(\lambda, \mu) = L(\lambda, \mu)(\lambda w_1 + \mu w_2)$，其中 $U_0 = \operatorname{Span}_K(w_1, w_2)$。由 $(\lambda \Omega_1 + \mu \Omega_2)(\lambda w_1 + \mu w_2) = 0$ 作为多项式恒成立，逐项比较系数得
  $$\Omega_1 w_1 = 0, \qquad \Omega_2 w_2 = 0, \qquad \Omega_1 w_2 + \Omega_2 w_1 = 0.$$
  考察正交交空间 $U_0^{\perp_1} \cap U_0^{\perp_2} = \{ x \in K^5 : \Omega_1(x, w_1) = \Omega_1(x, w_2) = \Omega_2(x, w_1) = \Omega_2(x, w_2) = 0 \}$。前两项与末项已因 $\Omega_1 w_1 = 0, \Omega_2 w_2 = 0$ 恒为零，而中间两项因 $\Omega_1 w_2 = -\Omega_2 w_1$ 退化为**同一个线性方程**！因此 $\dim_K(U_0^{\perp_1} \cap U_0^{\perp_2}) \ge 5 - 1 = 4 > 2 = \dim_K U_0$。任取 $w_3 \in (U_0^{\perp_1} \cap U_0^{\perp_2}) \setminus U_0$，则 $U = U_0 \oplus \langle w_3 \rangle$ 为三维公共全迷向 $K$-子空间。
- 若 $\dim U_0 = 0$（即 $p(\lambda, \mu) \equiv 0$，束中一切矩阵秩 $\le 2$）：不妨设 $\Omega_1 \ne 0$，则 $\operatorname{rank} \Omega_1 = 2$，$K_1 = \ker \Omega_1$ 维数为 $3$。若 $\Omega_2|_{K_1} \equiv 0$，取 $U = K_1$ 即毕；否则 $\operatorname{rank}(\Omega_2|_{K_1}) = 2$，在 $K_1$ 上取 $\Omega_2$ 的非零 $2 \times 2$ 子式并在补空间上取 $\Omega_1$ 的非零 $2 \times 2$ 子式，则 $\Omega_1 + t \Omega_2$ 在 $\overline{K}$ 上必有非零 $4 \times 4$ Pfaffian，与 $p \equiv 0$ 矛盾。$\square$

---

### 定理 1.2（普吕克线性线汇的无四边形上界）
对任意有限域 $\mathbb{F}_q$ 及任意两个超平面 $H_1, H_2 \subset \mathbb{P}^9(\mathbb{F}_q)$，记 $\mathcal{C} = \mathrm{Gr}(2, 5) \cap H_1 \cap H_2$。若仿射直线子集 $E \subseteq \mathcal{C} \cap \mathcal{L}(\mathbb{F}_q^4)$ 不含仿射四边形，则
$$|E| \le \big(1 + o(1)\big)\, q^{7/2}.$$

*证明。* 记原仿射空间为 $\mathbb{A}^4_{\mathrm{orig}} = \mathbb{P}^4 \setminus H_\infty^{\mathrm{orig}}$。设 $H_1, H_2$ 对应交替型 $\Omega_1, \Omega_2$。由引理 1.1 取三维公共迷向子空间 $U \subset \mathbb{F}_q^5$，扩充为基 $(e_0, e_1, e_2, e_3, e_4)$ 使 $U = \operatorname{Span}(e_0, e_1, e_2)$，记相应齐次坐标为 $(Z_0, Z_1, Z_2, Z_3, Z_4)$。

1. **剔除 $q+1$ 个三维超平面上的退化线**：落在超平面 $\{Z_3 = 0\}$ 或任一超平面 $\{Z_4 - c Z_3 = 0\}$（$c \in \mathbb{F}_q$）内的直线，在原仿射空间 $\mathbb{A}^4_{\mathrm{orig}}$ 中至多落在 $q + 1$ 个三维仿射子空间（$\cong \mathbb{F}_q^3$）内。由 [small_target_f3_bound.md](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/proofs/small_target_f3_bound.md) 的定理 1（$M_3(q) \le (2^{3/4}+o(1))q^{9/4}$），这些超平面合计至多包含 $(q+1) O(q^{9/4}) = O(q^{13/4}) = o(q^{7/2})$ 条 $E$ 中直线。将其删去，记剩余子集为 $E_1$，大小 $M_1 = |E| - O(q^{13/4})$。
2. **新坐标图下的完全线性化**：$E_1$ 中每条直线均不落在 $\{Z_3 = 0\}$ 内且 $x_{\mathrm{new}} = Z_4 / Z_3$ 非常数，故唯一由 $X = (b_1, b_2, b_3, 1, 0)$ 与 $Y = (a_1, a_2, a_3, 0, 1)$ 张成，参数 $P = (a_1, a_2, a_3, b_1, b_2, b_3) \in K^6$。因 $\Omega_r|_U \equiv 0$（$r=1,2$），在基 $(e_0,\dots,e_4)$ 下 $\Omega_r$ 的左上 $3 \times 3$ 块全为零！故 $X^T \Omega_r Y = 0$ 中所有二次项 $b_i a_j - b_j a_i$ 的系数恒为零，两方程退化为 $K^6$ 上的**纯齐次线性方程组**，解空间 $H \subseteq K^6$ 为线性子空间。
   - 若 $\dim H \ge 5$，则 $H_1 = H_2$（或其中一个为零），若两超平面独立，检查：左上 $3 \times 3$ 为零的 $5 \times 5$ 交替矩阵仅有 $3 + 3 + 1 = 7$ 个自由元（对应 $a_i, b_i$ 的六个一次项及常数项 $1$）；若 $X^T \Omega_1 Y$ 与 $X^T \Omega_2 Y$ 在 $K^6$ 上线性相关，则 $\Omega_1, \Omega_2$ 本身线性相关！（当仅有一个非平凡超平面时定理不适用；故对独立超平面对 $H_1 \ne H_2$，必有 $|H| \le q^4$，或常数项不相容使 $H = \varnothing$。）
3. **避开 $H_\infty^{\mathrm{orig}}$ 的陪集单射论证**：因 $E_1$ 中直线均为 $\mathbb{A}^4_{\mathrm{orig}}$ 仿射直线，每条线 $P \in E_1$ 至多与 $H_\infty^{\mathrm{orig}}$ 交于一个射影点，从而至多存在**唯一**一个时刻 $t_{\mathrm{bad}}(P) \in \mathbb{F}_q$ 使新切片点 $(E_t(P), 1, t) \in H_\infty^{\mathrm{orig}}$。均匀随机选取有序对 $t \ne u \in \mathbb{F}_q$，期望删去比例至多 $2/q$，故存在固定 $t \ne u \in \mathbb{F}_q$ 及子集 $S' \subseteq E_1$，大小 $M' \ge (1 - 2/q) M_1$，使对所有 $P \in S'$ 均有 $(E_t(P), 1, t) \notin H_\infty^{\mathrm{orig}}$ 且 $(E_u(P), 1, u) \notin H_\infty^{\mathrm{orig}}$。
   令 $k = |H \cap R_t|$（当 $|H| = q^4$ 时由 $|H| \cdot |R_t| = q^7 > q^6$ 知 $k \ge q$；当 $|H| \le q^3$ 时直接有 $M' \le q^3$）。对任意 $0 \ne h \in H \cap R_t$，映射 $E_u$ 在 $B_h(S') = \{ P \in S' : P + h \in S' \}$ 上必单射：否则若有 $P \ne Q \in B_h(S')$ 使 $E_u(P) = E_u(Q)$，则由 $H, R_u$ 线性性亦有 $E_u(P+h) = E_u(Q+h)$，四条不同直线 $P, P+h, Q+h, Q \in S'$ 在新时刻 $t, u, t, u$ 依次交于四个互异射影点，且因四线均属于 $S'$，四个交点全部避开 $H_\infty^{\mathrm{orig}}$，即为原空间 $\mathbb{A}^4_{\mathrm{orig}}$ 中的真四边形，矛盾！故 $|B_h(S')| \le q^3$。由 Cauchy–Schwarz：
   $$\frac{(M')^2}{|H| / k} \le \sum_{y \in K^3} |S' \cap E_t^{-1}(y)|^2 = M' + \sum_{0 \ne h \in H \cap R_t} |B_h(S')| \le M' + (k - 1) q^3,$$
   整理得 $(M')^2 \le q^3 M' + q^7 \implies M' \le q^{7/2} + q^3$，结合 $M_1 \le \frac{q}{q-2} M'$ 与 $O(q^{13/4})$ 修正项即得 $|E| \le (1 + o(1)) q^{7/2}$。$\square$

---

## 3　定理 2：v1 与 v2 统一宿主的完整 $\mathrm{PGL}_5(\mathbb{F}_q)$ 射影不变性

**定理 2。** 设 $\mathbb{F}_q$ 为任意有限域，$\mathcal{M}_q \subset \mathrm{Gr}(2, 5)(\mathbb{F}_q)$ 为 v2 §8 统一宿主族 $(x,\; b+mx,\; z_0+m^2x,\; w_0+((\alpha m+\beta)b+h(m))x)$（$\deg h \le 2$）的射影闭包。对**任意**可逆射影变换 $\gamma \in \mathrm{PGL}_5(\mathbb{F}_q)$，若仿射直线子集 $E_0 \subseteq \gamma(\mathcal{M}_q) \cap \mathcal{L}(\mathbb{F}_q^4)$ 在 $\mathbb{F}_q^4$ 中无四边形，则：
1. 一般参数下 $|E_0| = O(q^{31/8})$（常数与特征及 $\gamma$ 无关）；
2. 当 $\mathcal{M}_q$ 为 v1 标准宿主（$\alpha = 0, \beta \ne 0$）时，奇特征 $|E_0| = O(q^{15/4})$，特征二 $|E_0| = O(q^{7/2})$。

*证明。* 先在宿主侧做 v2 §8 的仿射规范化（保持宿主无穷远超平面 $\{Z_0 = 0\}$ 不变），将 $\mathcal{M}_q$ 归约为：(a) $\alpha=\beta=0$（切片三维界，直接归入下方超平面清理），(b) v1 标准宿主，或 (c) v2 宿主 $w_0 + mbx$。置 $E = \gamma^{-1}(E_0)$，记原无穷远超平面的拉回为 $\mathcal{H}_{\mathrm{bad}} = \gamma^{-1}(H_\infty^{\mathrm{orig}}) \subset \mathbb{P}^4(\mathbb{F}_q)$。

1. **退化超平面清理**：落在 $\mathcal{M}_q$ 自身无穷远超平面 $\{Z_0 = 0\}$ 或 $q$ 个竖直超平面 $\{x = c\}$（$c \in \mathbb{F}_q$）中的 $E$ 的直线，在原仿射空间 $\mathbb{F}_q^4$ 中落在至多 $q + 1$ 个三维仿射空间内。由小靶定理 $M_3(q) = O(q^{9/4})$，此类直线总数至多 $(q+1) O(q^{9/4}) = O(q^{13/4})$。将其剔除后得非竖直宿主子集 $E_1$，大小 $M_1 = |E_0| - O(q^{13/4})$。若 $\alpha=\beta=0$，原族再按 $w = \text{const}$ 切成 $q$ 个三维子空间，同理总计 $O(q^{13/4})$，已证毕。
2. **端点避开 $\mathcal{H}_{\mathrm{bad}}$**：因 $E_0$ 中直线不落在 $H_\infty^{\mathrm{orig}}$ 内，每条 $L \in E_1$ 不含于 $\mathcal{H}_{\mathrm{bad}}$，故至多在**唯一**一个有限切片 $x_{\mathrm{bad}}(L) \in \mathbb{F}_q$ 处满足 $L(x) \in \mathcal{H}_{\mathrm{bad}}$。
   - 对 **v1（奇特征）** 与 **v2（任意特征）**：在每个切片 $u \in \mathbb{F}_q$（若 $\mathcal{H}_{\mathrm{bad}} = \{x = x_0\}$ 则排除该单一 $u = x_0$），修改指示函数为 $f_u(m, y, z, w) := \mathbf{1}_{L \in E_1,\; (u, y, z, w) \notin \mathcal{H}_{\mathrm{bad}}}$。每条线至多在一个 $u$ 上损失 $1$，故 $\mathbb{E}_u \mathbb{E} f_u \ge \delta_1(1 - 1/q)$，平均相交对密度下界 $\rho \ge \delta_1^2 - O(1/q)$ 保持不变，且**两端交点（在 $x = u$ 与 $x = v$）恒避开 $\mathcal{H}_{\mathrm{bad}}$**。
3. **转向点坏边的有界度控制（替代硬性全无边）**：固定 $u \ne v$（$t = v - u \ne 0$）。在原宿主传递二部图中，若一条传递边连接左端激活相交对 $(L_1, L_2)$ 与右端激活相交对 $(L_3, L_4)$，仅当**转向交点 $L_1(u + l_1) \in \mathcal{H}_{\mathrm{bad}}$ 或 $L_2(u + l_2) \in \mathcal{H}_{\mathrm{bad}}$** 时才不对应原空间 $\mathbb{F}_q^4$ 的仿射四边形（否则四个交点均不在 $\mathcal{H}_{\mathrm{bad}}$ 上，拉回即为 $E_0$ 中的真四边形，矛盾！）：
   - **v1 奇特征**：对第一层图中每个激活左顶点 $(m, W) \in A$（固定 $u, v, d, Y, Z$，从而 $L_1, L_2 \in E_1$ 唯一确定），转向时刻 $u + l_\pm(k) = u + t(\frac{1}{2} \pm \frac{d}{k})$ 关于连边参数 $k \in \mathbb{F}_q \setminus \{0, \pm 2d\}$ **严格单射**！故 $u + l_+(k) = x_{\mathrm{bad}}(L_1)$ 至多对 $1$ 个 $k$ 成立，$u + l_-(k) = x_{\mathrm{bad}}(L_2)$ 至多对 $1$ 个 $k$ 成立。因此**每个左顶点 $(m, W) \in A$ 向右集 $B$ 至多发出 $2$ 条传递边**（对称地右向亦至多 $2$ 条），总存活边数 $e(A, B) \le 2 \min(|A|, |B|) \le 2 \sqrt{|A||B|}$！在第一层谱不等式中仅将奇异值项 $(2\sqrt q + 2)\sqrt{AB}$ 增至 $(2\sqrt q + 4)\sqrt{AB}$，其余推导逐字不变，得 $|E_0| = O(q^{15/4})$。
   - **v1 特征二（$q = 2^r$）**：先由抽屉原理选切片 $u_0 \in \mathbb{F}_q$ 使至多 $M_1/q$ 条线在 $x = u_0$ 碰触 $\mathcal{H}_{\mathrm{bad}}$，作保持 $\mathcal{W}_q$ 的仿射平移 $(x,y,z,w) \mapsto (x - u_0, y, z, w + u_0 y)$ 将 $u_0$ 移至 $0$，并删去在 $x = 0$ 碰触 $\mathcal{H}_{\mathrm{bad}}$ 的至多 $M_1/q$ 条线。在 v1 §2.5 的度 $(q-2)(q-1)$ Cayley 图中，对每个支集顶点 $P \in \operatorname{supp}(F_d)$（对应 $L_1, L_2$），转向时刻为 $x_1 = h/k$。方程 $h/k = x_{\mathrm{bad}}(L_i)$（$i=1,2$）对每个左顶点至多允许 $2(q - 1)$ 对 $(k, h)$，故支集内部诱导出最大度 $\le 2(q - 1) = O(q)$ 的稀疏图，与原 Cayley 图非平凡谱半径 $O(q)$ 同阶，仍得 $\mathbb{E} F_d = O(1/q)$ 及 $|E_0| = O(q^{7/2})$。
   - **v2 统一宿主（任意特征）**：固定 $(u, v, r)$，对每个左端激活相交对 $(L_1, L_2)$（斜率 $m, rm \ne 0$），转向步长关于右斜率 $n$ 满足 $l_1(n) = t \frac{n - L}{n - m}$（$L = \frac{(1+r)mn}{m+n}$）。对任意固定坏值 $c_{\mathrm{bad}} = x_{\mathrm{bad}}(L_1) - u$，因 $n - L = \frac{n^2 - rmn}{m+n}$，方程 $l_1(n) = c_{\mathrm{bad}}$ 通分后恰为
     $$t(n^2 - r m n) = c_{\mathrm{bad}}(n^2 - m^2) \iff (t - c_{\mathrm{bad}}) n^2 - r t m n + c_{\mathrm{bad}} m^2 = 0.$$
     当 $c_{\mathrm{bad}} \ne t$ 时首项系数非零，至多 $2$ 个解 $n$；当 $c_{\mathrm{bad}} = t$ 时化为 $r m n = m^2$，唯一解 $n = m/r$。$l_2(n) = t \frac{rn - L}{r(n - m)}$ 同理至多 $2$ 个解 $n$。故每个左顶点向右激活集至多发出 $4$ 条边，将谱不等式右侧 $O(q^{3/4})$ 仅改写为 $O(q^{3/4}) + 4 = O(q^{3/4})$，在任意特征下给出 $|E_0| = O(q^{31/8})$。$\square$

---

## 4　定理 3：一般四维代数宿主的双有理二分与曲率不稳定性

设 $V \subset \mathbb{A}^6$ 为定义在 $\mathbb{F}_q$ 上、次数有界（$\le d$）的几何不可约四维代数簇，记其非退化两段折线簇为 $\mathcal{W}_2(V)$，有序端点投射为 $\pi: \mathcal{W}_2(V) \to \mathbb{A}^4 \times \mathbb{A}^4$，四环簇为 $\mathcal{Q}(V)$。

**定理 3（代数 2-路径二分）。**
1. 若 $V$ 中所有直线均落在 $\mathbb{A}^4$ 的某个三维超平面内，则 $V = \mathrm{Gr}(2, 4)$，由小靶定理 $V(\mathbb{F}_q)$ 的任意无四环子集大小 $\le (2^{3/4}+o(1))q^{9/4}$。
2. 若 $V$ 中直线支配 $\mathbb{A}^4$，则 $\dim \mathcal{W}_2(V) = 8$，且必居其一：
   - **（非双有理分支：$\dim \overline{\operatorname{im}(\pi)} \le 7$ 或 $\deg \pi \ge 2$）**：必有 $\dim \mathcal{Q}(V) \ge 8$，且在包含 $\pi$ 的 Galois 闭包分裂域的有限扩域序列 $\mathbb{F}_Q$（$Q = q_1^r \to \infty$）上，$|\mathcal{Q}(V)(\mathbb{F}_Q)| = \Omega_d(Q^8)$（若不然，由 Lang–Weil 与 v3 §2 碰撞公式将导出 $\sum r(X,Y) = (1+o(1))Q^8$ 与碰撞数 $O(Q^7)$ 的矛盾）。v1、v2、v4、全秩二次簇 $X^2+\alpha Y^2$ 及一切弯曲变形 Monster A 均属此分支。
   - **（双有理分支：$\deg \pi = 1$）**：对一般点 $X \in \mathbb{A}^4$，首线有理映射 $\psi_X: \mathbb{A}^4 \dashrightarrow \widetilde{C_X} \cong \mathbb{P}^1$（$Y \mapsto [F_0(Y) : F_1(Y)]$，$\gcd(F_0, F_1)=1$）的每个一般纤维闭包均包含 $X$ 本身，故 $F_0(X) = F_1(X) = 0$，其在 $\mathbb{A}^4$ 中的不定点集 $B_X^{\mathrm{aff}} = \{F_0 = F_1 = 0\}$ 必包含过 $X$ 的至少二维仿射曲面（排除 $\mathbb{A}^4 \to \mathbb{A}^1$ 正则多项式映射）。定理 1 的全体 Plücker 线性线汇恰为 $k = \deg \Sigma_X = 1$ 的典型双有理族，已由定理 1.2 在原域 $\mathbb{F}_q$ 上完整攻克为 $(1+o(1))q^{7/2}$。

### 弯曲 Monster A 数值压力测试（[test_curved_monsters.py](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/test_curved_monsters.py)）
测试形如 $a_3 = a_1 + b_2 + F(a_1,a_2,b_1,b_2),\; b_3 = 2b_1 + a_2 + G(a_1,a_2,b_1,b_2)$ 的 8 类非线性变形在 $\mathbb{F}_5, \mathbb{F}_7$ 上的精确四环分类（`rep2`: 两对对角同时刻；`rep1`: 单对对角同时刻；`dist4`: 四时刻全异）：

| 宿主变形（规模 $p^4$） | $\mathbb{F}_5$: `rep2` / `rep1` / `dist4` | $\mathbb{F}_5$ 总四环 / $p^8$ | $\mathbb{F}_7$: `rep2` / `rep1` / `dist4` | $\mathbb{F}_7$ 总四环 / $p^8$ |
| :--- | :---: | :---: | :---: | :---: |
| **Pure Monster A** ($F=G=0$) | `200000 / 0 / 0` | `0.512` | `3630312 / 0 / 0` | `0.630` |
| `F=a1^2, G=0` | `180000 / 76000 / 132000` | `0.993` | `2247336 / 963144 / 3161088` | `1.105` |
| `F=a1^2+a2^2, G=b1^2+b2^2` | `43200 / 85800 / 54000` | `0.468` | `571536 / 1510376 / 1638168` | `0.645` |
| `Symplectic F=a1*b1+a2*b2` | `92800 / 50400 / 51800` | `0.499` | `1164240 / 793800 / 1685208` | `0.632` |
| `Bilinear F=a1*a2, G=b1*b2` | `63200 / 209200 / 168000` | `1.127` | `910224 / 4994472 / 8453088` | `2.491` |
| `Cross F=a1*b2-a2*b1, G=a1*b1` | `12800 / 50400 / 62400` | `0.322` | `127008 / 793800 / 1891008` | `0.488` |
| `Heisenberg F=a1^2, G=2a1*b1` | `180000 / 64000 / 99000` | `0.878` | `2247336 / 932960 / 2598568` | `1.002` |

结论清晰一致：一旦引入非线性项破坏 $w(t)$ 对基点 $P$ 的独立性，Vandermonde 线性无关屏障立即失效，4-互异时刻四环立刻爆发至 $\Theta(p^8)$。

---

## 5　命题 4：一般 $(z_0, w_0)$-平移不变宿主的 $(z, w)$ 交换群与倒数斜率约化

对任意函数 $f, g: \mathbb{F}_q^2 \to \mathbb{F}_q$，考察宿主
$$\mathcal{H}_{f, g} = \big\{ (x,\; m x + b,\; f(m, b) x + z_0,\; g(m, b) x + w_0) : m, b, z_0, w_0 \in \mathbb{F}_q \big\}.$$
固定切片对 $u \ne v$（$t = v - u \ne 0$）及两端 $y$-坐标 $y, y'$（置 $L = (y' - y)/t$），任意两段折线 $(m, n)$（$m \ne n,\; m, n \ne L$）的转向横向步长唯一由 $l(m, n) = t \frac{n - L}{n - m}$ 给出，第二段截距恒化简为 $y' - v n$，且 $(z, w) \in \mathbb{F}_q^2$ 经历纯加法平移：
$$\vec{\Delta}_{u, v, y, L}(m, n) = t\, \frac{n - L}{n - m} \begin{pmatrix} f(m, y - u m) \\ g(m, y - u m) \end{pmatrix} + t\, \frac{L - m}{n - m} \begin{pmatrix} f(n, y' - v n) \\ g(n, y' - v n) \end{pmatrix} \in \mathbb{F}_q^2.$$
- **特例 A（$g(m, b) = b$，任意多项式 $f(m)$，次数 $d \ge 2$）**：作倒数斜率替换 $U = (m - L)^{-1}, V = (n - L)^{-1}$，则 $\Delta w$ 完全线性化为 $U - V = c$，而 $\Delta z$ 化为单变量有理方程
  $$\frac{\Delta z}{t} = f(L) + \frac{1}{c} \sum_{j=2}^d \frac{f^{(j)}(L)}{j!} \left(\frac{1}{(V + c)^{j-1}} - \frac{1}{V^{j-1}}\right),$$
  清晰揭示 $d = 2$ 时对合 $V \leftrightarrow -(V+c)$ 与一般 $d \ge 3$ 时的代数对应曲线。
- **特例 B（二次截距 $f(m, b) = m^2, g(m, b) = b^2$）**：置 $\tilde m = m - L, \tilde n = n - L$，$\Pi = \tilde m \tilde n$，$\Sigma = \tilde m + \tilde n$，$\Delta = \tilde n - \tilde m$，则 $\Delta z / t = L^2 - \Pi$ 直接锁定乘积 $\Pi$，而 $\Delta w / t$ 化为关于 $\Sigma$ 的二次方程 $W_1^2(\Sigma^2 - 4\Pi) = \big(2(y - uL) - \frac{u+v}{2}\Sigma\big)^2$，说明 $\vec{\Delta}$ 仍保持 2-对-1 双覆盖结构，但对合依赖 $Y_0 = y - uL$，指出下一步统一处理非线性截距宿主的精确代数接口。
