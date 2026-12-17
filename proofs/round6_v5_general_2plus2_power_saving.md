# Conlon 第六轮后续 · v5 宿主一般 2+2 无四边形染色的幂次节省上界

2026-12-16。承接 [conlon_round6_three_constraints.md](conlon_round6_three_constraints.md) §3.4 与 §5.2。**一般情形的 Conlon 猜想 $M_4(q)=o(q^4)$ 与一般线族的 $\iota^{2+2}(q)=o(q^6)$ 仍未完成。** 本稿仅解决第六轮 §3.4（第 181 行）与 §5.2（第 223 行）留下的具体公开问题：证明 `v5` 宿主在**任意一般（非斜率、允许部分线不染色）** `2+2` 无四边形二染色下恒有 $I_{RB} < q^{11/2} = o(q^6)$。

标记约定（沿用第六轮与 Behrend 探针稿）：**【已证】**（本稿给出完整初等证明，待独立复核）、**【已证·引用】**（归约至经典定理并逐条核对适用前提）、**【数值】**（小域精确计算，不作渐近依据）。

---

## 0. 结论与范围边界

设 $K = \mathbb{F}_q$ 为任意奇特征有限域（$q = p^r \ge 3$，$p$ 为奇素数），$\mathcal{H}$ 为 [routeA_v5_multicoord_obstruction.md](routeA_v5_multicoord_obstruction.md) §2 与第六轮 §2.2 中的 `v5` 宿主：
$$
\mathcal{H} \;=\; \big\{L(a, b, d, e) : (a, b, d, e) \in K^4\big\}, \qquad L(a, b, d, e) \;=\; \big\{(x,\;\; a x + b,\;\; a^2 x + d,\;\; b x + e) \;:\; x \in K\big\}.
$$
设 $\mathcal{R}, \mathcal{B} \subseteq \mathcal{H}$（$\mathcal{R} \cap \mathcal{B} = \emptyset$）为 $\mathcal{H}$ 中任意两个不交子族（不要求 $\mathcal{R} \sqcup \mathcal{B} = \mathcal{H}$，即允许任意删线或留白），记点度为 $d_R(X), d_B(X)$，红蓝相交线对数为 $I_{RB}(\mathcal{R}, \mathcal{B}) = \sum_{X \in K^4} d_R(X) d_B(X)$。称 $(\mathcal{R}, \mathcal{B})$ 为 **`2+2` 无四边形**，若 $\mathcal{R} \sqcup \mathcal{B}$ 中不存在恰含两红两蓝（无论交替型 `RBRB` 还是成对型 `RRBB`）的非退化几何四边形（四条不同直线循环交于四个不同有限点）。

1. **主定理（定理 1，【已证】+【已证·引用】）。** 对一切奇素数幂 $q \ge 3$ 及 `v5` 宿主 $\mathcal{H}$ 的任意 `2+2` 无四边形二染色子族 $(\mathcal{R}, \mathcal{B})$，恒有
   $$
   I_{RB}(\mathcal{R}, \mathcal{B}) \;<\; q^{11/2} \;=\; o(q^6).
   $$
   更精确地，当 $q \ge 5$ 为奇素数幂时，记交换群 $G = (K, +) \times (K^\times, \times)$ 上由
   $$
   \Gamma_q \;=\; \left\{\left(\delta,\;\; \frac{1 + \delta}{1 - \delta}\right) \;:\; \delta \in K \setminus \{0, 1, -1\}\right\}
   $$
   生成的 $(q - 3)$-正则无向 Cayley 图为 $\mathcal{G}_q = \mathrm{Cay}(G, \Gamma_q)$，其独立数为 $\alpha(\mathcal{G}_q)$，则
   $$
   I_{RB}(\mathcal{R}, \mathcal{B}) \;\le\; \frac{1}{2}\, q^4\, \alpha(\mathcal{G}_q) \;\le\; \frac{1}{2}\, q^5(q - 1)\, \frac{2\sqrt{q} + 1}{q - 2 + 2\sqrt{q}} \;<\; q^{11/2}.
   $$
2. **推论（推论 2，【已证】+【已证·引用】）。** `v5` 宿主 $\mathcal{H}$ 的任意（一般、非斜率）无四边形子族 $\mathcal{L} \subseteq \mathcal{H}$ 满足
   $$
   |\mathcal{L}| \;\le\; \big(\sqrt{2} + o(1)\big)\, q^{15/4} \;=\; o(q^4).
   $$
   （作为对照，第六轮 §3.4 在 $q = p_0^2$ 时由 Sidon 斜率集给出的 `v5` 无四边形子族下界为 $\Theta(q^{7/2})$。）
3. **关键机制说明。**
   * **同时使用交替与成对两半，且避开未染色线干扰。** 第六轮 §2.4 证明仅禁交替型（如 `A2`，其宿主恰为 `v5`）或仅禁成对型都允许 $I_{RB} \asymp q^6$；第六轮 §3.4 指出沿单对红蓝夹角做分点对合计数还会受未染色线干扰。本稿在任意基点 $X_0$ 处只收集每条已染色线 $\ell_0(s)$（$s \in R_0 \sqcup B_0$）上的**异色邻线集** $S_s(X_0)$（未染色线完全不进入集合），此时：
     * 对**异色**夹角 $(s_1, s_2) \in R_0 \times B_0$（或 $B_0 \times R_0$），分点对合不相交 $\Psi_{s_1 \to s_2}(S_{s_1}) \cap S_{s_2} = \emptyset$ 由**交替型 `RBRB`** 禁止保证；
     * 对**同色**夹角 $(s_1, s_2) \in R_0 \times R_0$（或 $B_0 \times B_0$），同一不相交条件 $\Psi_{s_1 \to s_2}(S_{s_1}) \cap S_{s_2} = \emptyset$ 由**成对型 `RRBB`** 禁止保证。
     两半合并后，$S_s(X_0)$ 在**一切**已染色斜率对 $s_1 \ne s_2 \in R_0 \sqcup B_0$ 之间两两互斥，并在相对斜率 $k = m - s \in K^\times$ 切片上精确解耦为交换群 Cayley 图 $\mathcal{G}_q$ 的独立集。
4. **范围边界（不夸大定位）。**
   * 本稿结论严格局限于 `v5` 宿主 $\mathcal{H}$，**不能**直接推广至一般线族 $\iota^{2+2}(q) = o(q^6)$：证明用到了 $\mathcal{H}$ 在 $K^4$ 上的点传递仿射自同构群 $\Phi_{X_0}$ 以及 $\Psi_{s_1 \to s_2}$ 对相对斜率 $k = m - s$ 的不变量结构，一般无四边形线族或一般 `2+2` 线族不具备这种宿主代数对称性。
   * 在 `v5` 宿主内部，本稿给出 $o(q^6)$ 的幂次节省界 $q^{11/2}$，但未达到第六轮 §3.5 猜测的 $O(q^5)$。§4 给出精确小域独立数 $\alpha(\mathcal{G}_q)$（【数值】：$q = 5, 7, 9, 11$ 时 $\alpha(\mathcal{G}_q) = 10, 16, 27, 39$，严格大于极值斜率染色对应的 $2(q - 1) = 8, 12, 16, 20$），证明单基点 Cayley 图松弛本身确实存在超过 $2(q - 1)$ 的独立集；若要在 `v5` 上进一步将 $q^{11/2}$ 压至 $O(q^5)$，必须耦合不同基点 $X_0$ 之间的全局染色一致性。

---

## 1. 传递规范自同构与星形异色邻线双计数

先核对 `v5` 宿主的基本关联性质与点传递仿射对称性。对 $L(a, b, d, e) \in \mathcal{H}$，$x = 0$ 处点为 $(0, b, d, e)$，$x = 1$ 处第二坐标减去 $b$ 为 $a$，故参数映射 $(a, b, d, e) \mapsto L(a, b, d, e)$ 单射，$|\mathcal{H}| = q^4$。若两条线共享两个不同点，其投影时刻 $x_1 \ne x_2$ 必不同（每条线在每个 $x \in K$ 处恰有一点），三个仿射线性坐标 $a x + b, a^2 x + d, b x + e$ 在两点处相等从而恒等，两线重合；故 $\mathcal{H}$ 中两条不同直线至多交于一点。对任意点 $X_0 = (x_0, y_0, z_0, w_0) \in K^4$ 与任意斜率 $a \in K$，依次解 $b = y_0 - a x_0$、$d = z_0 - a^2 x_0$、$e = w_0 - b x_0$，知过每点每个斜率恰有一条宿主线。

### 引理 1.1（传递仿射规范自同构，【已证】）

对任意基点 $X_0 = (x_0, y_0, z_0, w_0) \in K^4$，定义仿射变换 $\Phi_{X_0} : K^4 \to K^4$ 为
$$
\Phi_{X_0}(x, y, z, w) \;:=\; \big(x - x_0,\;\; y - y_0,\;\; z - z_0,\;\; w + x_0(y - y_0) - y_0(x - x_0) - w_0\big).
\tag{1.1}
$$
则 $\Phi_{X_0} \in \mathrm{AGL}_4(K)$ 是可逆仿射变换，$\Phi_{X_0}(X_0) = (0, 0, 0, 0)$，且 $\Phi_{X_0}$ 保持斜率 $a$ 地将 $\mathcal{H}$ 映为自身：
$$
\Phi_{X_0}\big(L(a, b, d, e)\big) \;=\; L(a, b', d', e'),
\tag{1.2}
$$
其中
$$
b' = a x_0 + b - y_0, \qquad d' = a^2 x_0 + d - z_0, \qquad e' = b x_0 + e + x_0 b' - w_0.
$$

*证明。* 在平移坐标 $(x - x_0, y - y_0, z - z_0, w - w_0)$ 下，$\Phi_{X_0}$ 为主对角线全为 $1$ 的下三角线性变换（行列式为 $1$），故 $\Phi_{X_0} \in \mathrm{AGL}_4(K)$，且 $\Phi_{X_0}(X_0) = (0, 0, 0, 0)$。对 $L(a, b, d, e)$ 上的点 $(x, a x + b, a^2 x + d, b x + e)$，令 $t = x - x_0 \in K$（即 $x = t + x_0$），代入 $(1.1)$：
* 第一坐标为 $t$；
* 第二坐标为 $a(t + x_0) + b - y_0 = a t + b'$；
* 第三坐标为 $a^2(t + x_0) + d - z_0 = a^2 t + d'$；
* 第四坐标为
  $$
  b(t + x_0) + e + x_0(a t + b') - y_0 t - w_0 \;=\; (b + a x_0 - y_0)\, t + (b x_0 + e + x_0 b' - w_0) \;=\; b' t + e'.
  $$
当 $x$ 取遍 $K$ 时 $t$ 取遍 $K$，故像集恰为 $L(a, b', d', e')$。映射 $(a, b, d, e) \mapsto (a, b', d', e')$ 同样是可逆下三角仿射变换，故 $\Phi_{X_0}(\mathcal{H}) = \mathcal{H}$。$\square$

---

在原点 $O = (0, 0, 0, 0)$ 处，过 $O$ 的 $q$ 条宿主线为
$$
\ell_0(s) \;:=\; L(s, 0, 0, 0) \;=\; \big\{(x,\; s x,\; s^2 x,\; 0) : x \in K\big\} \qquad (s \in K).
$$
对固定 $s \in K$，若 $L(m, b, d, e) \in \mathcal{H} \setminus \{\ell_0(s)\}$ 与 $\ell_0(s)$ 交于异于 $O$ 的点 $P$，则 $P$ 的时刻 $x \in K^\times$，且斜率 $m \ne s$（否则过 $P$ 同斜率的宿主线唯一，必与 $\ell_0(s)$ 重合）。由 $P = (x, s x, s^2 x, 0) \in L(m, b, d, e)$ 唯一解得
$$
b = (s - m)x, \qquad d = (s^2 - m^2)x, \qquad e = -b x = -(s - m)x^2.
$$
反之，对任意 $(x, m) \in K^\times \times (K \setminus \{s\})$，定义
$$
L_s(x, m) \;:=\; L\big(m,\;\; (s - m)x,\;\; (s^2 - m^2)x,\;\; -(s - m)x^2\big) \;\in\; \mathcal{H},
\tag{1.3}
$$
则 $L_s(x, m) \ne \ell_0(s)$，与 $\ell_0(s)$ 唯一交于点 $(x, s x, s^2 x, 0) \ne O$，且由首参数 $m$ 与 $x = b / (s - m)$ 知 $(x, m) \mapsto L_s(x, m)$ 是从 $K^\times \times (K \setminus \{s\})$ 到 $\{L \in \mathcal{H} \setminus \{\ell_0(s)\} : L \cap \ell_0(s) \in \ell_0(s) \setminus \{O\}\}$ 的双射。

对给定的 $(\mathcal{R}, \mathcal{B})$ 及每个基点 $X_0 \in K^4$，令 $\mathcal{R}^{(X_0)} := \Phi_{X_0}(\mathcal{R})$，$\mathcal{B}^{(X_0)} := \Phi_{X_0}(\mathcal{B})$。由于 $\Phi_{X_0} \in \mathrm{AGL}_4(K)$ 保持直线与交点关系，$(\mathcal{R}^{(X_0)}, \mathcal{B}^{(X_0)})$ 同样是 $\mathcal{H}$ 的 `2+2` 无四边形二染色子族。记 $X_0$ 处的红、蓝斜率集及其不交并为
$$
R_0(X_0) := \{s \in K : \ell_0(s) \in \mathcal{R}^{(X_0)}\}, \qquad B_0(X_0) := \{s \in K : \ell_0(s) \in \mathcal{B}^{(X_0)}\}, \qquad D_0(X_0) := R_0(X_0) \sqcup B_0(X_0).
$$
对每个已染色斜率 $s \in D_0(X_0)$，只收集沿 $\ell_0(s) \setminus \{O\}$ 与之相交的**异色**线参数集：
$$
S_s(X_0) \;:=\;
\begin{cases}
\big\{(x, m) \in K^\times \times (K \setminus \{s\}) : L_s(x, m) \in \mathcal{B}^{(X_0)}\big\}, & s \in R_0(X_0), \\[4pt]
\big\{(x, m) \in K^\times \times (K \setminus \{s\}) : L_s(x, m) \in \mathcal{R}^{(X_0)}\big\}, & s \in B_0(X_0).
\end{cases}
\tag{1.4}
$$

### 引理 1.2（全局异色邻线双计数恒等式，【已证】）

对任意不交子族 $\mathcal{R}, \mathcal{B} \subseteq \mathcal{H}$（无需无四边形假设，亦无需 $\mathcal{R} \sqcup \mathcal{B} = \mathcal{H}$），恒有
$$
\sum_{X_0 \in K^4} \sum_{s \in D_0(X_0)} \big|S_s(X_0)\big| \;=\; 2(q - 1)\, I_{RB}(\mathcal{R}, \mathcal{B}).
\tag{1.5}
$$

*证明。* 对三元组集合
$$
\mathcal{T} \;:=\; \big\{(X_0, L_R, L_B) \in K^4 \times \mathcal{R} \times \mathcal{B} \;:\; L_R \cap L_B = \{P\}\text{（某 }P \in K^4\text{）且 } X_0 \in (L_R \cup L_B) \setminus \{P\}\big\}
$$
做双计数。

1. **先固定 $(L_R, L_B)$：** $\mathcal{H}$ 中不同直线至多交于一点，故相交对 $(L_R, L_B) \in \mathcal{R} \times \mathcal{B}$ 的总数恰为 $\sum_{P \in K^4} d_R(P) d_B(P) = I_{RB}(\mathcal{R}, \mathcal{B})$。对每对交于 $P$ 的 $(L_R, L_B)$，集合 $L_R \setminus \{P\}$ 与 $L_B \setminus \{P\}$ 不交且各含 $q - 1$ 个点，故恰有 $2(q - 1)$ 个 $X_0$，得 $|\mathcal{T}| = 2(q - 1)\, I_{RB}(\mathcal{R}, \mathcal{B})$。
2. **先固定 $X_0 \in K^4$：** 施以双射 $\Phi_{X_0}$ 将 $X_0$ 映至 $O$。三元组 $(X_0, L_R, L_B) \in \mathcal{T}$ 满足 $X_0 \notin L_R \cap L_B$，故互斥地分成两类：
   * $X_0 \in L_R \setminus \{P\}$：此时 $\Phi_{X_0}(L_R) = \ell_0(s)$ 对应唯一的 $s \in R_0(X_0)$，而 $\Phi_{X_0}(L_B) \in \mathcal{B}^{(X_0)}$ 与 $\ell_0(s)$ 交于 $\Phi_{X_0}(P) \ne O$，故唯一写成 $L_s(x, m)$，其中 $(x, m) \in S_s(X_0)$；
   * $X_0 \in L_B \setminus \{P\}$：同理 $\Phi_{X_0}(L_B) = \ell_0(s)$ 对应唯一的 $s \in B_0(X_0)$，而 $\Phi_{X_0}(L_R) \in \mathcal{R}^{(X_0)}$ 唯一写成 $L_s(x, m)$，其中 $(x, m) \in S_s(X_0)$。

   两类合计恰为 $\sum_{s \in D_0(X_0)} |S_s(X_0)|$，对 $X_0 \in K^4$ 求和即得 $(1.5)$。$\square$

---

## 2. 分点对合闭合与相对斜率 Cayley 图归约

本节起设 $q \ge 5$ 为奇素数幂（$q = 3$ 情形在 §3 末尾单独一行验证）。

### 引理 2.1（原点星形对之间的显式四边形闭合算子，【已证】）

设 $K = \mathbb{F}_q$（$q \ge 5$ 为奇素数幂），$s_1 \ne s_2 \in K$。对任意 $x_4 \in K^\times$ 与 $m \in K \setminus \{s_1,\, s_2,\, 2 s_1 - s_2\}$，定义
$$
\Psi_{s_1 \to s_2}(x_4,\; m) \;:=\; \big(x_2,\; m_3\big) \;=\; \left(\frac{m + s_2 - 2 s_1}{m - s_2}\, x_4,\;\;\; m + s_2 - s_1\right).
\tag{2.1}
$$
则 $(x_2, m_3) \in K^\times \times (K \setminus \{s_2\})$，且四条宿主线
$$
L_1 = \ell_0(s_1), \qquad L_2 = \ell_0(s_2), \qquad L_3 = L_{s_2}(x_2, m_3), \qquad L_4 = L_{s_1}(x_4, m)
$$
两两不同，并循环交于四个两两不同的有限点 $X_1, X_2, X_3, X_4 \in K^4$（即构成非退化几何四边形）。

*证明。* 由 $m \notin \{s_1, s_2, 2 s_1 - s_2\}$ 及 $x_4 \ne 0$，分母 $m - s_2 \ne 0$，分子 $m + s_2 - 2 s_1 \ne 0$，故 $x_2 \in K^\times$；又 $m_3 - s_2 = m - s_1 \ne 0$，故 $m_3 \in K \setminus \{s_2\}$，$L_3 = L_{s_2}(x_2, m_3)$ 良定义。

记相对斜率 $k := m - s_1 \in K^\times$，则 $s_1 - m = s_2 - m_3 = -k \ne 0$。由 $(1.3)$：
* $L_4 = L(m, b_4, d_4, e_4)$，其中 $b_4 = -k x_4$，$d_4 = -(s_1 + m) k x_4$，$e_4 = k x_4^2$；
* $L_3 = L(m_3, b_3, d_3, e_3)$，其中 $b_3 = -k x_2$，$d_3 = -(s_2 + m_3) k x_2$，$e_3 = k x_2^2$。

先验证 $L_3$ 与 $L_4$ 在时刻
$$
x_3 \;:=\; x_2 + x_4 \;=\; \left(\frac{m + s_2 - 2 s_1}{m - s_2} + 1\right) x_4 \;=\; \frac{2(m - s_1)}{m - s_2}\, x_4 \;=\; \frac{2 k}{m - s_2}\, x_4
\tag{2.2}
$$
处相交于同一点 $X_3$。注意 $x_2 - x_4 = \frac{2(s_2 - s_1)}{m - s_2} x_4$，而 $m - m_3 = s_1 - s_2 \ne 0$，因此
$$
(m - m_3) x_3 \;=\; (s_1 - s_2) \cdot \frac{2 k}{m - s_2} x_4 \;=\; -k \cdot \frac{2(s_2 - s_1)}{m - s_2} x_4 \;=\; -k(x_2 - x_4) \;=\; b_3 - b_4,
$$
即 $L_4$ 与 $L_3$ 在 $x_3$ 处的第二坐标相等：$m x_3 + b_4 = m_3 x_3 + b_3$。对第三坐标，利用 $m^2 - m_3^2 = (m + m_3)(m - m_3)$ 及上式：
$$
(m^2 - m_3^2) x_3 \;=\; (m + m_3)(b_3 - b_4) \;=\; (2 m + s_2 - s_1)(-k)(x_2 - x_4) \;=\; \frac{-2 k (s_2 - s_1)(2 m + s_2 - s_1)}{m - s_2}\, x_4,
$$
另一方面
$$
d_3 - d_4 \;=\; (-k)\big[(m + 2 s_2 - s_1) x_2 - (m + s_1) x_4\big] \;=\; \frac{-k x_4}{m - s_2}\big[(m + 2 s_2 - s_1)(m + s_2 - 2 s_1) - (m + s_1)(m - s_2)\big].
$$
展开方括号：
$$
(m^2 + 3 m s_2 - 3 m s_1 + 2 s_2^2 - 5 s_1 s_2 + 2 s_1^2) - (m^2 + m s_1 - m s_2 - s_1 s_2) \;=\; 4 m(s_2 - s_1) + 2(s_2 - s_1)^2 \;=\; 2(s_2 - s_1)(2 m + s_2 - s_1),
$$
故 $(m^2 - m_3^2) x_3 = d_3 - d_4$，第三坐标相等。对第四坐标，直接利用 $x_3 = x_2 + x_4$：
$$
b_4 x_3 + e_4 \;=\; -k x_4(x_3 - x_4) \;=\; -k x_4 x_2 \;=\; -k x_2(x_3 - x_2) \;=\; b_3 x_3 + e_3,
$$
第四坐标亦相等。故 $X_3 := L_3(x_3) = L_4(x_3) \in L_3 \cap L_4$。

再验证四交点与四直线互异。四个循环交点 $X_1 = O \in L_1 \cap L_2$、$X_2 \in L_2 \cap L_3$、$X_3 \in L_3 \cap L_4$、$X_4 \in L_4 \cap L_1$ 的第一坐标依次为 $x_1 = 0, x_2, x_3, x_4$。因 $\operatorname{char}(K) \ne 2$（即 $2 \ne 0$）、$x_4 \ne 0$、$s_1 \ne s_2$ 且 $m \notin \{s_1, s_2, 2 s_1 - s_2\}$：
* $x_4 \ne 0$，$x_2 \ne 0$，$x_3 = \frac{2(m - s_1)}{m - s_2} x_4 \ne 0$；
* $x_2 - x_4 = \frac{2(s_2 - s_1)}{m - s_2} x_4 \ne 0$，$x_3 - x_4 = x_2 \ne 0$，$x_3 - x_2 = x_4 \ne 0$。

故 $\{0, x_2, x_3, x_4\}$ 在 $K$ 中两两不同，从而 $X_1, X_2, X_3, X_4 \in K^4$ 两两不同。最后，$L_1, L_2$ 的第二参数 $b = 0$ 且斜率 $s_1 \ne s_2$，故 $L_1 \ne L_2$；$L_3, L_4$ 的第二参数分别为 $b_3 = -k x_2 \ne 0$ 与 $b_4 = -k x_4 \ne 0$，故 $\{L_1, L_2\} \cap \{L_3, L_4\} = \emptyset$；又 $L_3$ 与 $L_4$ 的斜率差为 $m_3 - m = s_2 - s_1 \ne 0$，故 $L_3 \ne L_4$。四线与四交点均两两互异。$\square$

---

### 引理 2.2（统一 `2+2` 互斥与相对斜率 Cayley 独立集，【已证】）

设 $(\mathcal{R}, \mathcal{B})$ 为 $\mathcal{H}$ 的任意 `2+2` 无四边形二染色子族，$X_0 \in K^4$。

1. **统一互斥性：** 对**任意**两个不同已染色斜率 $s_1 \ne s_2 \in D_0(X_0) = R_0(X_0) \sqcup B_0(X_0)$ 及任意 $(x_4, m) \in S_{s_1}(X_0)$，只要 $m \notin \{s_1, s_2, 2 s_1 - s_2\}$，必有 $\Psi_{s_1 \to s_2}(x_4, m) \notin S_{s_2}(X_0)$。
2. **相对斜率切片解耦：** 对每个非零相对斜率 $k \in K^\times$，令 $u = s / k \in K$，定义交换群 $G = (K, +) \times (K^\times, \times)$ 的子集
   $$
   A^{(k)}(X_0) \;:=\; \big\{(u, x) \in K \times K^\times \;:\; k u \in D_0(X_0) \;\text{ 且 }\; (x,\; k u + k) \in S_{k u}(X_0)\big\}.
   \tag{2.3}
   $$
   则
   $$
   \sum_{k \in K^\times} \big|A^{(k)}(X_0)\big| \;=\; \sum_{s \in D_0(X_0)} \big|S_s(X_0)\big|,
   \tag{2.4}
   $$
   且每个 $A^{(k)}(X_0)$ 都是无向 Cayley 图 $\mathcal{G}_q = \mathrm{Cay}(G, \Gamma_q)$ 中的**独立集**，其中
   $$
   \Gamma_q \;=\; \left\{\left(\delta,\;\; \frac{1 + \delta}{1 - \delta}\right) \;:\; \delta \in K \setminus \{0, 1, -1\}\right\}.
   \tag{2.5}
   $$

*证明。*
1. 反设存在 $s_1 \ne s_2 \in D_0(X_0)$ 及 $(x_4, m) \in S_{s_1}(X_0)$（$m \notin \{s_1, s_2, 2 s_1 - s_2\}$），使得 $(x_2, m_3) := \Psi_{s_1 \to s_2}(x_4, m) \in S_{s_2}(X_0)$。由引理 2.1，$(L_1, L_2, L_3, L_4) = (\ell_0(s_1), \ell_0(s_2), L_{s_2}(x_2, m_3), L_{s_1}(x_4, m))$ 是 $\mathcal{H}$ 中的非退化几何四边形。按 $(s_1, s_2)$ 所在颜色集逐例核对其四边颜色（根据 $(1.4)$ 中 $S_s(X_0)$ 的异色定义）：
   * 若 $s_1, s_2 \in R_0(X_0)$，则 $(L_1, L_2, L_3, L_4)$ 的循环颜色为 $(R, R, B, B)$（成对型 `2+2` 四边形）；
   * 若 $s_1, s_2 \in B_0(X_0)$，则循环颜色为 $(B, B, R, R)$（成对型 `2+2` 四边形）；
   * 若 $s_1 \in R_0(X_0), s_2 \in B_0(X_0)$，则循环颜色为 $(R, B, R, B)$（交替型 `2+2` 四边形）；
   * 若 $s_1 \in B_0(X_0), s_2 \in R_0(X_0)$，则循环颜色为 $(B, R, B, R)$（交替型 `2+2` 四边形）。

   四种情形均产生 $\mathcal{R}^{(X_0)} \sqcup \mathcal{B}^{(X_0)}$ 中的 `2+2` 四边形，与 `2+2` 无四边形假设矛盾。

2. 对任意 $s \in D_0(X_0)$ 与 $(x, m) \in S_s(X_0)$，因 $m \ne s$，令 $k = m - s \in K^\times$、$u = s / k \in K$，即给出 $\bigsqcup_{s \in D_0(X_0)} S_s(X_0)$ 到 $\bigsqcup_{k \in K^\times} A^{(k)}(X_0)$ 的双射，故 $(2.4)$ 成立。

   先核对 $\mathcal{G}_q$ 是无自环无向图：$(0, 1) \notin \Gamma_q$（因 $\delta \ne 0$）；若 $g_\delta = \big(\delta, \frac{1 + \delta}{1 - \delta}\big) \in \Gamma_q$，其在 $G = (K, +) \times (K^\times, \times)$ 中的逆元为 $\big(-\delta, \frac{1 - \delta}{1 + \delta}\big) = g_{-\delta} \in \Gamma_q$，故 $\Gamma_q = \Gamma_q^{-1}$，$|\Gamma_q| = q - 3$。

   最后反设 $A^{(k)}(X_0)$ 中存在相邻顶点 $(u_1, x_4), (u_2, x_2)$，即存在 $\delta \in K \setminus \{0, 1, -1\}$ 使
   $$
   u_2 - u_1 = \delta, \qquad \frac{x_2}{x_4} = \frac{1 + \delta}{1 - \delta}.
   $$
   令 $s_1 = k u_1 \in D_0(X_0)$，$s_2 = k u_2 \in D_0(X_0)$，$m = k u_1 + k = s_1 + k$。因 $k \ne 0$ 且 $\delta \notin \{0, 1, -1\}$：
   * $s_2 - s_1 = k \delta \ne 0$；
   * $m - s_1 = k \ne 0$；
   * $m - s_2 = k(1 - \delta) \ne 0$；
   * $m + s_2 - 2 s_1 = k(1 + \delta) \ne 0$（即 $m \ne 2 s_1 - s_2$）。

   将 $(x_4, m)$ 代入 $(2.1)$：
   $$
   \Psi_{s_1 \to s_2}(x_4, m) \;=\; \left(\frac{k(1 + \delta)}{k(1 - \delta)}\, x_4,\;\; (s_1 + k) + s_2 - s_1\right) \;=\; \big(x_2,\;\; k u_2 + k\big).
   $$
   由 $(u_1, x_4), (u_2, x_2) \in A^{(k)}(X_0)$ 知 $(x_4, m) \in S_{s_1}(X_0)$ 且 $\Psi_{s_1 \to s_2}(x_4, m) = (x_2, k u_2 + k) \in S_{s_2}(X_0)$，与第 1 条矛盾。故 $A^{(k)}(X_0)$ 是 $\mathcal{G}_q$ 的独立集。$\square$

---

## 3. $\mathcal{G}_q$ 的特征标谱、Weil 混合特征标和上界与主定理证明

设 $q = p^r \ge 5$（$p$ 为奇素数）。取 $K = \mathbb{F}_q$ 的标准非平凡加性特征标 $\psi(u) := \exp\!\big(2\pi i \operatorname{Tr}_{K/\mathbb{F}_p}(u)/p\big)$。交换群 $G = (K, +) \times (K^\times, \times)$（阶 $N = q(q - 1)$）的全体特征标为
$$
\gamma_{a, \chi}(u, x) \;=\; \psi(a u)\, \chi(x), \qquad a \in K,\;\; \chi \in \widehat{K^\times},
$$
其中 $\chi_0$ 表示 $K^\times$ 的平凡乘性特征标。无向 Cayley 图 $\mathcal{G}_q = \mathrm{Cay}(G, \Gamma_q)$ 在特征标基下对角化，对应特征值为实数
$$
\lambda_{a, \chi} \;=\; \sum_{\delta \in K \setminus \{0, 1, -1\}} \psi(a \delta)\, \chi\!\left(\frac{1 + \delta}{1 - \delta}\right) \;\in\; \mathbb{R}.
\tag{3.1}
$$

### 引理 3.1（$\mathcal{G}_q$ 的非平凡谱界，【已证】+【已证·引用】）

对任意奇素数幂 $q = p^r \ge 5$：

1. **平凡与边界特征标（【已证】）：**
   * $\lambda_{0, \chi_0} = q - 3$；
   * 当 $a \in K^\times$、$\chi = \chi_0$ 时，$\lambda_{a, \chi_0} = -1 - \psi(a) - \psi(-a) \in [-3, 1]$；
   * 当 $a = 0$、$\chi \ne \chi_0$ 时，$\lambda_{0, \chi} = -1 - \chi(-1) \in \{-2, 0\}$。
2. **混合特征标与 Weil 界（【已证·引用】）：** 当 $a \in K^\times$ 且 $\chi \ne \chi_0$ 时，作双射变量代换 $v = \frac{1 - \delta}{2}$ 即有精确恒等式
   $$
   \lambda_{a, \chi} \;=\; \psi(a) \sum_{v \in K \setminus \{0, 1\}} \psi(-2 a v)\, \chi(1 - v)\,\overline{\chi}(v) \;-\; 1,
   \tag{3.2}
   $$
   且由 Weil 混合特征标和定理得 $|\lambda_{a, \chi}| \le 2\sqrt{q} + 1$。

综上，对一切 $(a, \chi) \ne (0, \chi_0)$，恒有
$$
\big|\lambda_{a, \chi}\big| \;\le\; 2\sqrt{q} + 1.
\tag{3.3}
$$

*证明。*
1. $(a, \chi) = (0, \chi_0)$ 时 $\lambda_{0, \chi_0} = |\Gamma_q| = q - 3$。当 $a \ne 0, \chi = \chi_0$ 时，由 $\sum_{\delta \in K} \psi(a \delta) = 0$ 扣除 $\delta \in \{0, 1, -1\}$ 三项，得 $\lambda_{a, \chi_0} = -\psi(0) - \psi(a) - \psi(-a) = -1 - 2\cos\!\big(2\pi \operatorname{Tr}_{K/\mathbb{F}_p}(a)/p\big) \in [-3, 1]$。当 $a = 0, \chi \ne \chi_0$ 时，因 Möbius 变换 $\delta \mapsto z = \frac{1 + \delta}{1 - \delta}$ 将 $K \setminus \{0, 1, -1\}$ 双射映至 $K^\times \setminus \{1, -1\}$（$\delta = 0 \mapsto 1$，$\delta = -1 \mapsto 0$，$\delta = 1 \mapsto \infty$，$\infty \mapsto -1$），由 $\sum_{z \in K^\times} \chi(z) = 0$ 扣除 $z \in \{1, -1\}$ 两项，得 $\lambda_{0, \chi} = -\chi(1) - \chi(-1) = -1 - \chi(-1) \in \{-2, 0\}$（因 $\chi(-1) \in \{\pm 1\}$）。

2. 设 $a \in K^\times$ 且 $\chi \ne \chi_0$。因 $2 \in K^\times$，仿射变换 $v = \frac{1 - \delta}{2}$（逆变换 $\delta = 1 - 2 v$）给出 $K$ 到自身的双射，其中 $\delta = 1 \leftrightarrow v = 0$，$\delta = -1 \leftrightarrow v = 1$，$\delta = 0 \leftrightarrow v = 2^{-1}$。对任意 $\delta \in K \setminus \{1, -1\}$（即 $v \in K \setminus \{0, 1\}$），
   $$
   \frac{1 + \delta}{1 - \delta} \;=\; \frac{2(1 - v)}{2 v} \;=\; \frac{1 - v}{v}, \qquad \psi(a \delta) \;=\; \psi(a - 2 a v) \;=\; \psi(a)\, \psi(-2 a v).
   $$
   在 $v = 2^{-1}$（对应被排除的 $\delta = 0$）处被加项为 $\psi(a \cdot 0)\chi(1) = 1$，从 $v \in K \setminus \{0, 1\}$ 的和中减去该项即得 $(3.2)$。

   记 $d := \operatorname{ord}(\chi)$；因 $\chi \ne \chi_0$，有 $d \ge 2$ 且 $d \mid (q - 1)$。对一切 $v \in K^\times$，$\overline{\chi}(v) = \chi(v)^{d - 1} = \chi(v^{d - 1})$。按惯例延拓 $\chi(0) = 0$，令多项式
   $$
   f(v) := -2 a v \in K[v], \qquad g(v) := (1 - v)\, v^{d - 1} \in K[v].
   $$
   则在 $v \in \{0, 1\}$ 处 $g(v) = 0$ 从而 $\chi(g(v)) = 0$，故 $(3.2)$ 中的和式写为完整域和
   $$
   S_{a, \chi} \;:=\; \sum_{v \in K \setminus \{0, 1\}} \psi(-2 a v)\, \chi(1 - v)\,\overline{\chi}(v) \;=\; \sum_{v \in K} \psi\big(f(v)\big)\, \chi\big(g(v)\big).
   $$
   逐条核对 **W. M. Schmidt, *Equations over Finite Fields: An Elementary Approach*, Lecture Notes in Mathematics 536, Springer, 1976, Chapter II, Theorem 2G (p. 45)**（原始结果见 **A. Weil, *On some exponential sums*, Proc. Nat. Acad. Sci. USA 34 (1948), 204–207**）的全部前提：
   * $\psi$ 是 $K = \mathbb{F}_q$ 的非平凡加性特征标，$\chi$ 是阶为 $d > 1$ 的乘性特征标（$\chi(0) = 0$）；
   * 因 $2 \ne 0$ 且 $a \ne 0$，$f(v) = -2 a v$ 的次数为 $n = \deg f = 1$，满足 $\gcd(n, p) = \gcd(1, p) = 1$，故对任意 $h(v) \in \overline{K}[v]$ 与 $c \in \overline{K}$ 均有 $f(v) \ne h(v)^p - h(v) + c$（后者次数必为 $0$ 或 $p$ 的正倍数）；
   * $g(v) = (1 - v) v^{d - 1}$ 在代数闭包 $\overline{K}$ 中恰有 $m = 2$ 个互异根 $\{0, 1\}$（且根 $v = 1$ 的重数为 $1 < d$，$g$ 不是 $\overline{K}[v]$ 中多项式的 $d$ 次幂乘常数）。

   由 Schmidt 定理 2G 得
   $$
   \big|S_{a, \chi}\big| \;\le\; (m + n - 1)\,\sqrt{q} \;=\; (2 + 1 - 1)\,\sqrt{q} \;=\; 2\sqrt{q}.
   $$
   代入 $(3.2)$ 并取绝对值得 $|\lambda_{a, \chi}| \le |\psi(a)|\,|S_{a, \chi}| + 1 \le 2\sqrt{q} + 1$。又 $q \ge 5$ 时 $2\sqrt{q} + 1 > 5 > 3$，覆盖第 1 条中的边界值 $[-3, 1]$ 与 $\{-2, 0\}$，故 $(3.3)$ 普遍成立。$\square$

---

### 引理 3.2（$\mathcal{G}_q$ 的独立数谱上界，【已证】+【已证·引用】）

对任意奇素数幂 $q \ge 5$，$\mathcal{G}_q$ 的任意独立集 $A \subseteq G$ 满足
$$
|A| \;\le\; q(q - 1)\, \frac{2\sqrt{q} + 1}{q - 2 + 2\sqrt{q}} \;<\; 2\, q^{3/2}.
\tag{3.4}
$$

*证明。* 若 $A = \emptyset$ 显然成立；设 $|A| > 0$。记 $N = |G| = q(q - 1)$，$d = |\Gamma_q| = q - 3$，$\Lambda = 2\sqrt{q} + 1$。对指示函数 $1_A : G \to \{0, 1\}$，令傅里叶系数为 $\widehat{1_A}(\gamma) := \sum_{g \in A} \overline{\gamma(g)}$（$\gamma \in \widehat{G}$），则 $\widehat{1_A}(\gamma_{0, \chi_0}) = |A|$，且由群特征标正交性有 Parseval 恒等式 $\sum_{\gamma \in \widehat{G}} |\widehat{1_A}(\gamma)|^2 = N |A|$。因 $A$ 在 $\mathrm{Cay}(G, \Gamma_q)$ 中无内部边，对所有 $g_1, g_2 \in A$ 均有 $g_2 g_1^{-1} \notin \Gamma_q$，故
$$
0 \;=\; \sum_{g_1, g_2 \in G} 1_A(g_1)\, 1_A(g_2)\, 1_{\Gamma_q}(g_2 g_1^{-1}) \;=\; \frac{1}{N} \sum_{\gamma \in \widehat{G}} \lambda_\gamma\, \big|\widehat{1_A}(\gamma)\big|^2.
$$
分离平凡特征标 $\gamma_0 = \gamma_{0, \chi_0}$（$\lambda_{\gamma_0} = d$）并应用引理 3.1 的下界 $\lambda_\gamma \ge -\Lambda$（$\gamma \ne \gamma_0$）：
$$
0 \;\ge\; d\, |A|^2 - \Lambda \sum_{\gamma \ne \gamma_0} \big|\widehat{1_A}(\gamma)\big|^2 \;=\; d\, |A|^2 - \Lambda \big(N |A| - |A|^2\big).
$$
两边同除以 $|A| > 0$ 得 $(d + \Lambda) |A| \le \Lambda N$。注意到 $d + \Lambda = (q - 3) + (2\sqrt{q} + 1) = q - 2 + 2\sqrt{q} > 0$，即得 $(3.4)$ 第一式（Hoffman 比值界）。对第二式，直接作差：
$$
2\sqrt{q}\,(q - 2 + 2\sqrt{q}) - (q - 1)(2\sqrt{q} + 1) \;=\; (2 q\sqrt{q} + 4 q - 4\sqrt{q}) - (2 q\sqrt{q} + q - 2\sqrt{q} - 1) \;=\; 3 q - 2\sqrt{q} + 1 \;=\; 2 q + (\sqrt{q} - 1)^2 \;>\; 0,
$$
两边同乘 $\frac{q}{q - 2 + 2\sqrt{q}} > 0$ 即得严格不等式 $(3.4)$。$\square$

---

### 定理 1 与推论 2 的完成（【已证】+【已证·引用】）

**定理 1 的证明。**
* 当 $q = 3$ 时（此时 $\mathcal{H}$ 中四边形总数 $\frac{1}{8} q^5(q - 1)^2(q - 3) = 0$）：在每点 $X \in \mathbb{F}_3^4$ 处，$d_R(X) + d_B(X) \le 3$，故 $d_R(X) d_B(X) \le 2$，从而
  $$
  I_{RB}(\mathcal{R}, \mathcal{B}) \;\le\; 3^4 \cdot 2 \;=\; 162 \;<\; 3^{11/2} \;=\; 243\sqrt{3} \;\approx\; 420.89.
  $$
* 当 $q \ge 5$ 为任意奇素数幂时：对每个 $X_0 \in K^4$ 与每个 $k \in K^\times$，由引理 2.2(2) 与引理 3.2 知 $|A^{(k)}(X_0)| \le \alpha(\mathcal{G}_q) < 2 q^{3/2}$。结合 $(2.4)$ 与引理 1.2 的双计数恒等式 $(1.5)$：
  $$
  2(q - 1)\, I_{RB}(\mathcal{R}, \mathcal{B}) \;=\; \sum_{X_0 \in K^4} \sum_{k \in K^\times} \big|A^{(k)}(X_0)\big| \;\le\; q^4 (q - 1)\, \alpha(\mathcal{G}_q) \;\le\; q^5 (q - 1)^2\, \frac{2\sqrt{q} + 1}{q - 2 + 2\sqrt{q}} \;<\; 2(q - 1)\, q^{11/2}.
  $$
  两边同除以 $2(q - 1) > 0$ 即得
  $$
  I_{RB}(\mathcal{R}, \mathcal{B}) \;\le\; \frac{1}{2}\, q^4\, \alpha(\mathcal{G}_q) \;\le\; \frac{1}{2}\, q^5(q - 1)\, \frac{2\sqrt{q} + 1}{q - 2 + 2\sqrt{q}} \;<\; q^{11/2}. \qquad \square
  $$

**推论 2 的证明。** 设 $\mathcal{L} \subseteq \mathcal{H}$ 为任意无四边形子族，$M = |\mathcal{L}|$。在每个基点 $X_0 \in K^4$ 处，对 $\mathcal{L}^{(X_0)} = \Phi_{X_0}(\mathcal{L})$ 定义过原点的斜率集 $D_0^{\mathrm{mono}}(X_0) = \{s \in K : \ell_0(s) \in \mathcal{L}^{(X_0)}\}$ 及邻线集 $S_s^{\mathrm{mono}}(X_0) = \{(x, m) : L_s(x, m) \in \mathcal{L}^{(X_0)}\}$。完全重复引理 1.2 与引理 2.2 的双计数及闭合论证（将异色对换成 $\mathcal{L}$ 中任意相交无序线对，用单色无四边形代替 `2+2` 无四边形），知相对斜率切片仍为 $\mathcal{G}_q$ 的独立集，且对 $q \ge 5$ 有
$$
\sum_{P \in K^4} \binom{d_{\mathcal{L}}(P)}{2} \;\le\; \frac{1}{2}\, q^4\, \alpha(\mathcal{G}_q) \;<\; q^{11/2}.
$$
另一方面 $\sum_{P \in K^4} d_{\mathcal{L}}(P) = q M$，由 Cauchy–Schwarz 不等式得
$$
\sum_{P \in K^4} \binom{d_{\mathcal{L}}(P)}{2} \;=\; \frac{1}{2}\sum_{P \in K^4} d_{\mathcal{L}}(P)^2 - \frac{1}{2} q M \;\ge\; \frac{(q M)^2}{2 q^4} - \frac{q M}{2} \;=\; \frac{M^2}{2 q^2} - \frac{q M}{2}.
$$
联立两式得 $M^2 - q^3 M < 2 q^{15/2}$，故 $M < \frac{1}{2} q^3 + \sqrt{2 q^{15/2} + \frac{1}{4} q^6} = (\sqrt{2} + o(1)) q^{15/4}$。$\square$

---

## 4. 极值斜率染色零损耗核对与单基点松弛的方法极限

为了定位单基点归约 $I_{RB} \le \frac{1}{2} q^4 \alpha(\mathcal{G}_q)$ 的精确强度，检查已知最优的 `v5` 宿主 `2+2` 无四边形染色——“一斜率全红、其余 $q - 1$ 个斜率全蓝”（$\mathcal{R} = \{L(0, b, d, e)\}$，$\mathcal{B} = \{L(a, b, d, e) : a \in K^\times\}$，$I_{RB} = q^4(q - 1)$）：

1. **双计数与切片完全无代数损耗（【已证】）。** 在每点 $X_0 \in K^4$ 处，$R_0(X_0) = \{0\}$，$B_0(X_0) = K^\times$。对 $s = 0$，一切 $m \ne 0$ 均属蓝线，故 $S_0(X_0) = K^\times \times K^\times$；对 $s \in K^\times$，仅 $m = 0$ 属红线，故 $S_s(X_0) = K^\times \times \{0\}$。对任意固定的相对斜率 $k \in K^\times$，切片 $(2.3)$ 恰为两条满纤维之并：
   $$
   A^{(k)}(X_0) \;=\; \big(\{0\} \times K^\times\big) \;\sqcup\; \big(\{-1\} \times K^\times\big), \qquad \big|A^{(k)}(X_0)\big| \;=\; 2(q - 1).
   $$
   该集合之所以在 $\mathcal{G}_q$ 中无边，恰因为其中任意两点的首坐标差 $\delta = u_2 - u_1 \in \{0, 1, -1\}$ 落在 $\Gamma_q$ 排除的三个退化位移之内；而将 $|A^{(k)}(X_0)| = 2(q - 1)$ 代入 $\frac{1}{2} q^4 |A^{(k)}|$ 恰好还原 $q^4(q - 1)$，无任何常数损耗。
2. **解耦后的单张图 $\mathcal{G}_q$ 本身具有严格大于 $2(q - 1)$ 的独立数（【数值】）。** 对 $q \in \{5, 7, 9, 11\}$ 用精确分支定界求得 $\alpha(\mathcal{G}_q)$（见表 1，由 [verify_round6_v5_general_2plus2.py](../experiments/verify_round6_v5_general_2plus2.py) 复核）：

   | $q$ | 域结构 | $|G| = q(q-1)$ | 正则度 $q-3$ | $2(q-1)$（极值斜率切片） | 精确独立数 $\alpha(\mathcal{G}_q)$ | 精确谱 Hoffman 界 | Weil–Hoffman 界 $(3.4)$ | $2 q^{3/2}$ |
   |---|---|---|---|---|---|---|---|---|
   | 5 | $\mathbb{F}_5$ | 20 | 2 | 8 | **10** | 10.00 | 14.65 | 22.36 |
   | 7 | $\mathbb{F}_7$ | 42 | 4 | 12 | **16** | 19.43 | 25.68 | 37.04 |
   | 9 | $\mathbb{F}_{3^2}$ | 72 | 6 | 16 | **27**（$= q^{3/2}$） | 33.00 | 38.77 | 54.00 |
   | 11 | $\mathbb{F}_{11}$ | 110 | 8 | 20 | **39**（$> q^{3/2}$） | 49.25 | 53.71 | 72.97 |

   特别地，$q = 5$ 时 $\delta \in \{2, 3\}$ 对应的乘子 $\frac{1+\delta}{1-\delta} \in \{2, 3\}$ 全是模 $5$ 非二次剩余，使 $\mathcal{G}_5$ 成为二部图，$\alpha(\mathcal{G}_5) = 10 = \frac{1}{2}|G|$；$q = 9, 11$ 时 $\alpha(\mathcal{G}_q)$ 已达到 $q^{3/2}$ 数值量级（虽小域不决定渐近指数，但作为稀疏 $(q-3)$-正则图，其独立数无论如何严格超出 $2(q - 1)$）。因此，**仅靠固定单基点 $X_0$ 的星形局部约束不可能证明 `v5` 上 $I_{RB} \le q^4(q - 1)$**；若要进一步判断 `v5` 上 $I_{RB}$ 的真确阶究竟是 $\Theta(q^5)$ 还是介于 $q^5$ 与 $q^{11/2}$ 之间，必须引入跨基点 $X_0 \in K^4$ 的染色一致性方程。

---

## 5. 独立核验脚本

脚本 [verify_round6_v5_general_2plus2.py](../experiments/verify_round6_v5_general_2plus2.py) 仅使用 Python 标准库（兼容 Python 3.8+），通过 `--self-test` 执行以下四组确定性核验：

1. **Suite 1（四维几何、传递自同构 $\Phi_{X_0}$ 与闭合算子 $\Psi_{s_1 \to s_2}$，含素域与非素奇扩域）：** 在 $q \in \{5, 7, 9\}$（含 $\mathbb{F}_9 = \mathbb{F}_3[X]/(X^2+1)$）上，验证 $\Phi_{X_0}$ 的保斜率自同构公式 $(1.2)$，并穷举全部合法四元组 $(s_1, s_2, x_4, m)$（$q = 5, 7, 9$ 分别为 `160, 1008, 3456` 组），在四维空间 $K^4$ 中直接检验 $(\ell_0(s_1), \ell_0(s_2), L_{s_2}(\Psi_{s_1 \to s_2}(x_4, m)), L_{s_1}(x_4, m))$ 构成四线互异、四交点互异且 $x_3 = x_2 + x_4$ 的非退化几何四边形。
2. **Suite 2（端到端双计数恒等式、一般部分染色下的 Cayley 独立性与 `A2` 负对照）：** 在 $q \in \{5, 7\}$ 上全枚举 `v5` 宿主的全部几何四边形（分别为 `12500` 与 `302526` 个），对极值斜率染色、含未染色线的 Sidon 部分染色、以及逐线随机贪心生成的**非斜率一般部分 `2+2` 无四边形染色**，逐一遍历全部 $q^4$ 个基点 $X_0 \in K^4$ 与 $q - 1$ 个相对斜率 $k \in K^\times$，验证精确整恒等式 $\sum_{X_0, k} |A^{(k)}(X_0)| = 2(q - 1) I_{RB}$ 及每个 $A^{(k)}(X_0)$ 在 $\mathcal{G}_q$ 中零内部边；同时在第六轮定理 `A2`（仅无交替型、含成对型）上验证双计数恒等式仍成立，但 $A^{(k)}(X_0)$ 在同色夹角对上必然违反 $\mathcal{G}_q$ 独立集条件。
3. **Suite 3（Cayley 图特征标谱、恒等式 $(3.2)$ 与 Weil–Hoffman 界）：** 在奇素数幂 $q \in \{5, 7, 9, 11, 13, 17, 19, 23, 25, 27, 29, 31, 37\}$（含扩域 $\mathbb{F}_9, \mathbb{F}_{25}, \mathbb{F}_{27}$）上遍历全部 $q(q - 1)$ 个特征标，逐项核对边界公式、代换恒等式 $(3.2)$、Weil 界 $|S_{a, \chi}| \le 2\sqrt{q}$、谱界 $|\lambda_{a, \chi}| \le 2\sqrt{q} + 1$ 以及 $(3.4)$。
4. **Suite 4（表 1 的精确独立数 $\alpha(\mathcal{G}_q)$ 复核）：** 在 $q \in \{5, 7, 9, 11\}$ 上精确求解 $\alpha(\mathcal{G}_q) = 10, 16, 27, 39$ 并独立校验极值独立集无内部边。
