# Conlon 第七轮 · 路线 1：三维一般 2+2 试金石的幂次节省证明、五维接触超平面的结构分解与一般幂零宿主 $\mathcal{W}_f$

2026-12-16。承接 [conlon_round7_random_side.md](conlon_round7_random_side.md) §7.2–7.3、§9.1、§9.3 与 [redteam_round7_iota22_constructions_and_bounds.md](redteam_round7_iota22_constructions_and_bounds.md) §2。**四维一般情形的 $\iota^{2+2}_{K_0}(q) = o(q^6)$ 与五维接触超平面 $\{\sigma_3 = \beta_1\}$ 上的 $\iota^{2+2}_{K_0} = o(q^6)$ 仍未完成。** 本稿完成路线 1 的三项具体工作：
1. **无条件证明**三维空间 $\mathbb{F}_q^3$ 中一般真实直线族（允许含任意三角形、覆盖奇偶一切特征）在低度点截断下的 `2+2` 幂次节省界 $\iota^{2+2}_{3\mathrm{D}, K_0}(q) = O(K_0^{7/3} q^{14/3}) = o(q^5)$（全局度数或线数受控时为 $O(K_0^2 q^4)$），通过四维猜想的平行超平面叠层试金石；
2. 给出 **5 维接触超平面 $\mathcal{H}_{\mathrm{contact}} = \{\sigma_3 = \beta_1\}$** 的纤维吹胀结构、无跨壁三角形定理、无度数截断下的 $(\frac{1}{2} + O(q^{-1}))q^6$ 上界、`no-RRBB` 单半的 $q^6 - q^5$ 稠密反例，以及 $(K^5, +)$ 交换谱与 Heisenberg 柱面 $C_\Pi = \mathrm{Cay}(\mathbb{H}_3(K) \times K, \mathcal{S})$ 的精确算子范数，定位为何二阶谱界在 $\mathcal{H}_{\mathrm{contact}}$ 上卡在 Alon–Boppana 临界；
3. 回答第七轮 §7.3 关于**一般二阶幂零宿主 $\mathcal{W}_f$**（如 $f(a) = a^3, a^4$）的问题：对偶抛物线 $K^2$-Cayley 分片在 $\deg f \ge 3$ 时失效，但基点星形传递规范 $\Phi_{X_0}$ 与 $(K^\times, \times)$-等变闭合图 $\mathcal{G}_f$ 对任意函数 $f : K \to K$ 存活。

标记约定：**【已证】**（本稿给出完整初等证明，待独立复核）、**【已证·引用】**（依赖经典定理或仓库内已证引理）、**【数值】**（小域精确计算或搜索，不作渐近依据）。独立核验脚本：[verify_round7_route1_3d_and_contact.py](../experiments/verify_round7_route1_3d_and_contact.py)。

---

## 0. 结论汇总与范围边界

1. **定理 1（三维一般 `2+2` 试金石的幂次节省上界，【已证】）。** 设 $K = \mathbb{F}_q$ 为**任意**有限域（$q \ge 3$ 为任意奇或偶素数幂），$(\mathcal{R}, \mathcal{B})$ 为 $K^3$ 中任意 `2+2` 无四边形的不交真实仿射直线族（允许含任意单色或双色三角形）：
   * **(a) 三维辛/Wenger 宿主 $\mathcal{W}_3$（回答第七轮 §9.3 第 275 行）：** $\mathcal{W}_3 = \{\overline{L}(a, b, e) = \{(x, ax+b, bx+e)\} : (a,b,e) \in K^3\}$ 在任意特征下无三角形，其任意子族的任意 `2+2` 无四边形染色（无需度数截断）满足
     $$
     I_{RB}(\mathcal{R}, \mathcal{B}) \;\le\; \frac{q^3(q^2 + 1)}{2(q - 1)} \;=\; \Big(\frac{1}{2} + O(q^{-1})\Big) q^4 \;=\; o(q^5).
     $$
     因此在 $K^4$ 中平行叠放 $q$ 层三维 Wenger 几何至多给出 $I_{RB} \le (\frac{1}{2} + o(1))q^5 = o(q^6)$，不构成反例。
   * **(b) 全局线数或全局点度受控的一般三维线族：** 对 $K^3$ 中任意 `2+2` 无四边形族 $(\mathcal{R}, \mathcal{B})$，恒有显式不等式
     $$
     I_{RB}(\mathcal{R}, \mathcal{B}) \;\le\; \frac{9}{8}\, q^4 \;+\; \frac{8}{q^2}\big(|\mathcal{R}|^2 + |\mathcal{B}|^2\big) \;+\; 8 q\big(|\mathcal{R}| + |\mathcal{B}|\big).
     $$
     特别地，若 $\max_{X \in K^3}(d_R(X) + d_B(X)) \le K_0 q$（从而 $|\mathcal{R}| + |\mathcal{B}| \le K_0 q^3$），则 $I_{RB}(\mathcal{R}, \mathcal{B}) \le (8 K_0^2 + 8 K_0 + \frac{9}{8})\, q^4 = o(q^5)$。
   * **(c) 仅截断低度点求和的无限制版本：** 按第七轮 §9.1 的定义（允许低度点集 $V_{\mathrm{low}} = \{X \in K^3 : d_R(X) + d_B(X) \le K_0 q\}$ 之外存在任意高度点及任意多直线），对一切素数幂 $q \ge 3$ 与 $K_0 \ge 1$，恒有
     $$
     \iota^{2+2}_{3\mathrm{D}, K_0}(q) \;:=\; \sup_{(\mathcal{R}, \mathcal{B})} \sum_{X \in K^3:\, d_R(X)+d_B(X)\le K_0 q} d_R(X)\, d_B(X) \;\le\; 18\, K_0^{7/3}\, q^{14/3} \;=\; o(q^5).
     $$
     （证明纯属初等射影几何与关联矩阵 Cauchy–Schwarz，不依赖 Weil 界，对特征 $2$ 同样成立。）

2. **定理 2（五维接触超平面 $\mathcal{H}_{\mathrm{contact}} = \{\sigma_3 = \beta_1\}$ 的精确结构、单半反例与谱分解，【已证】+【已证·引用】+【数值】）。** 设 $\mathcal{H}_{\mathrm{contact}} = \{L(a, b, c, d, e) = \{(x, ax+b, cx+d, bx+e)\} : (a,b,c,d,e) \in K^5\}$（共 $q^5$ 条线，每点度数 $q^2$）：
   * **(a) 零跨壁三角形与无截断上界（【已证】）：** 投影 $\pi : L(a,b,c,d,e) \mapsto \overline{L}(a,b,e) \in \mathcal{W}_3$ 将 $\mathcal{H}_{\mathrm{contact}}$ 分解为 $q^3$ 张线不交的二维竖直平面壁 $\Pi_{\overline{L}} \cong K^2$。$\mathcal{H}_{\mathrm{contact}}$ 的**一切**三角形均落在单张二维壁 $\Pi_{\overline{L}}$ 内部（无任何跨壁三角形）。由此，**即使不加任何度数截断或线数上限**（对比全空间 $\iota^{2+2}(K^4) \ge q^6$），$\mathcal{H}_{\mathrm{contact}}$ 的任意 `2+2` 无四边形子族染色恒满足
     $$
     I_{RB}(\mathcal{R}, \mathcal{B}) \;\le\; \frac{q^5(q^2 + 1)}{2(q - 1)} \;+\; 16\, q^5 \;=\; \Big(\frac{1}{2} + O(q^{-1})\Big) q^6.
     $$
   * **(b) 单半 `no-RRBB` 在 $\mathcal{H}_{\mathrm{contact}}$ 上的稠密障碍（【已证】）：** 取 $\mathcal{R} = \{L(0, b, 0, d, e) : (b,d,e) \in K^3\}$（$q^3$ 条两两不交红线）与 $\mathcal{B} = \{L(a, b, c, d, e) : a \in K^\times\}$（$q^4(q-1)$ 条蓝线），则**不含任何成对型 `RRBB` 四边形**，且 $I_{RB} = q^6 - q^5 \asymp q^6$。这说明第七轮定理 5.3（在 `v5` 上仅禁 `RRBB` 即迫使 $I_{RB} = O(q^{11/2})$）在无度数截断的 $\mathcal{H}_{\mathrm{contact}}$ 上不成立（该构造含 $\Theta(q^9)$ 个 `RBRB` 四边形，且点度 $d_B = q(q-1)$，被 `no-RBRB` 或度数截断同时排除）。
   * **(c) 交换群 $(K^5, +)$ 闭式谱与非交换 Heisenberg 柱面分解（【已证】+【已证·引用】，回答第七轮 §7.2）：**
     * $\mathcal{H}_{\mathrm{contact}}$ 的跨壁相交图（$a \ne a'$）恰为交换群 $(K^5, +)$ 上的 $q^2(q-1)$-正则 Cayley 图 $\mathrm{Cay}(K^5, \Gamma_{\mathrm{contact}})$，其全部 $q^5$ 个特征值具有初等闭式 $\lambda(\xi) \in \{q^2(q-1),\, q(q-1),\, q^2,\, 0,\, -q,\, -q^2\}$。
     * 当 $\operatorname{char} K > 3$ 时，按对偶抛物线 $\Pi : b = \alpha a^2 + \beta a + \gamma$（$\alpha \in K^\times$）分片将跨壁相交图分解为 $q^2(q-1)$ 个四维非交换幂零群 Cayley 柱面 $C_\Pi \cong \mathrm{Cay}(\mathbb{H}_3(K) \times K, \mathcal{S})$（顶点数 $q^4$，度数 $D = q(q-1)$），其中全部非退化四边形由闭式非交换关系
       $$
       u_3 = u_1, \quad u_4 = u_2 \quad (u_2 \ne \pm u_1), \qquad v_3 = v_1 + \frac{2(u_1 v_2 - u_2 v_1)}{u_1 + u_2}, \quad v_4 = v_2 - \frac{2(u_1 v_2 - u_2 v_1)}{u_1 + u_2}
       $$
       精确刻画；其中心 Fourier 块满足：当 $\xi_d \ne 0$ 时 $\|M_{\xi_d, \xi_\tau}\|_{\mathrm{op}} = q = \sqrt{D + q}$（Ramanujan 级），当 $\xi_d = 0, \xi_\tau \ne 0$ 时 $\|M_{0, \xi_\tau}\|_{\mathrm{op}} \le q(2\sqrt{q} + 1)$。
   * **(d) 方法极限诚实诊断：** 在度数截断 $d_R + d_B \le K_0 q$ 下，子族在 $C_\Pi$（$q^4$ 顶点）中的规模为 $|R_\Pi|, |B_\Pi| \asymp q^3$，此时即使在 $\xi_d \ne 0$ 的最优谱块上，二阶谱误差 $q\sqrt{|R_\Pi||B_\Pi|} \asymp q^4$ 仍与主项 $\nu|R_\Pi||B_\Pi| \asymp q^4$ 同阶（且将红、蓝分别放入互不相交的平行三维切片 $\{z = d\}$ 可在 $I_{RB} = 0$ 下达到 $|R_\Pi| = |B_\Pi| = \frac{1}{2}q^3$，说明无法仅靠压缩 $|R_\Pi||B_\Pi|$ 闭合）。小域在线搜索（【数值】：$p = 3, 5$ 上无截断与截断搜索最高值均为 $0.32$–$0.73\, p^5$）未见超 $q^5$ 迹象，但 **$\iota^{2+2}_{K_0}(\mathcal{H}_{\mathrm{contact}}) = o(q^6)$ 的严格证明仍需结合上述四步非交换闭合关系做四阶分析，本稿不声称已闭合该上界**。

3. **定理 3（一般二阶幂零宿主 $\mathcal{W}_f$ 的星形等变归约，【已证】+【数值】，回答第七轮 §7.3）。** 对**任意**函数 $f : K \to K$，二阶幂零宿主 $\mathcal{W}_f = \{L(a, b, f(a), d, e) : (a,b,d,e) \in K^4\} \subset \mathcal{H}_{\mathrm{contact}}$ 均保持传递规范群 $\Phi_{X_0}$，从而 $I_{RB}(\mathcal{R}, \mathcal{B}) \le \frac{q^4}{2(q-1)}\alpha(\mathcal{G}_f)$，其中原点星形闭合图 $\mathcal{G}_f$（顶点数 $q(q-1)^2$）对任意 $f$ 均与乘性群 $(K^\times, \times)$ 交换，按乘性特征标 $\chi \in \widehat{K^\times}$ 分块对角化为 $q - 1$ 个 $q(q-1) \times q(q-1)$ 厄米块 $M_\chi^{(f)}$。当 $\deg f \ge 3$（如 $f(a) = a^3$）时，四边形四斜率不再满足 $a_1 + a_3 = a_2 + a_4$，第七轮 §5 的对偶抛物线 $K^2$-Cayley 分片失效；但数值谱计算（【数值】：$p \in \{7, 11, 13, 17, 19\}$ 上 $f = a^3, a^4$ 的 Hoffman 比值从 $0.54$ 单调降至 $0.360$，与 `v5` 的 $0.363$ 持平）显示 $\mathcal{G}_f$ 仍具同阶谱扩张。

---

## 1. 定理 1 的证明：三维一般 `2+2` 试金石 $\iota^{2+2}_{3\mathrm{D}, K_0}(q) = o(q^5)$

### 1.1 二维仿射平面中的 `2+2` 双色三角形引理（【已证】）

**引理 1.1（二维平面扇束坍缩与双色三角形上界，【已证】）。** 设 $K = \mathbb{F}_q$（$q \ge 2$ 为任意素数幂），$\Pi \cong K^2$ 为二维仿射平面，$\mathcal{R}_\Pi, \mathcal{B}_\Pi$ 为 $\Pi$ 中两组不交的仿射直线集，记 $r = |\mathcal{R}_\Pi|$，$b = |\mathcal{B}_\Pi|$。若 $(\mathcal{R}_\Pi, \mathcal{B}_\Pi)$ 不含 `2+2` 四边形（既无 `RBRB` 亦无 `RRBB`），则：

1. **扇束排他性：** 若存在点 $P_0 \in \Pi$ 使过 $P_0$ 的红线数 $d_{R, \Pi}(P_0) \ge 5$，则 $\mathcal{B}_\Pi$ 中**至多有一条**蓝线不经过 $P_0$（对偶地，若 $d_{B, \Pi}(P_0) \ge 5$，则 $\mathcal{R}_\Pi$ 中至多有一条红线不经过 $P_0$）。
2. **双色三角形界：** $\Pi$ 中颜色模式为 `(R, B, B)` 与 `(R, R, B)` 的非退化几何三角形个数满足
   $$
   T_{R B B}(\mathcal{R}_\Pi, \mathcal{B}_\Pi) \;\le\; 2\, b(b - 1) + 2\, r b, \qquad T_{R R B}(\mathcal{R}_\Pi, \mathcal{B}_\Pi) + T_{R B B}(\mathcal{R}_\Pi, \mathcal{B}_\Pi) \;\le\; 4\big(r^2 + b^2\big).
   \tag{1.1}
   $$
3. **单平面红蓝交点数绝对上界：** 无需任何度数假设，恒有
   $$
   I_{RB}(\mathcal{R}_\Pi, \mathcal{B}_\Pi) \;\le\; 16\, q^2.
   \tag{1.2}
   $$

*证明。*
1. 设 $P_0 \in \Pi$ 上有至少 $5$ 条不同红线 $L_1, \dots, L_5 \in \mathcal{R}_\Pi$，反设存在两条不同蓝线 $N_1 \ne N_2 \in \mathcal{B}_\Pi$ 均不经过 $P_0$：
   * **情形 A（$N_1 \parallel N_2$）：** $N_1, N_2$ 在 $\Pi$ 中平行且不交。过 $P_0$ 的 $5$ 条红线中至多 $1$ 条与 $N_1, N_2$ 同向平行，任取其余两条不同红线 $L_1 \ne L_2$。则 $L_i$ 与 $N_j$ 均唯一交于有限点 $A_{ij} = L_i \cap N_j$（$i, j \in \{1, 2\}$）。因 $N_1 \cap N_2 = \emptyset$，$\{A_{11}, A_{21}\} \cap \{A_{12}, A_{22}\} = \emptyset$；因 $L_1 \cap L_2 = \{P_0\}$ 且 $P_0 \notin N_1 \cup N_2$，$A_{11} \ne A_{21}$ 且 $A_{12} \ne A_{22}$。故 $(L_1, N_1, L_2, N_2)$ 循环交于四个互异点 $(A_{11}, A_{21}, A_{22}, A_{12})$，构成 `RBRB` 四边形，矛盾。
   * **情形 B（$N_1 \nparallel N_2$）：** $N_1$ 与 $N_2$ 交于唯一有限点 $W \in \Pi$；由 $P_0 \notin N_1$ 知 $W \ne P_0$。过 $P_0$ 的 $5$ 条红线中，至多 $1$ 条平行于 $N_1$，至多 $1$ 条平行于 $N_2$，至多 $1$ 条经过 $W$（即直线 $P_0 W$）。因 $5 - 3 = 2$，必有两条不同红线 $L_1 \ne L_2$ 既不经过 $W$，亦不平行于 $N_1, N_2$。令 $X_2 = L_2 \cap N_2$，$X_4 = N_1 \cap L_1$。由 $P_0 \notin N_1 \cup N_2$ 知 $X_2, X_4 \ne P_0$；由 $W \notin L_1 \cup L_2$ 知 $X_2, X_4 \ne W$；又 $X_2 \in L_2, X_4 \in L_1$ 且 $L_1 \cap L_2 = \{P_0\}$，故 $X_2 \ne X_4$。于是 $(L_1, L_2, N_2, N_1)$ 循环交于四个互异点 $(P_0, X_2, W, X_4)$，构成 `RRBB` 四边形，矛盾。

2. 证明 $(1.1)$ 第一式。先调用星扇引理（[redteam_round7_iota22_constructions_and_bounds.md](redteam_round7_iota22_constructions_and_bounds.md) 定理 1 第 2 部分证明末尾，为自包含在此复核三行）：对 $\mathcal{B}_\Pi$ 中任意相交蓝线对 $\{M_1, M_2\}$（$M_1 \cap M_2 = \{Z\}$），记与之构成 `R-B-B` 三角形的红线集为 $\mathcal{R}^*(M_1, M_2) = \{L \in \mathcal{R}_\Pi : Z \notin L,\; L \nparallel M_1,\; L \nparallel M_2\}$。对其中任意两条不同红线 $L, L'$，它们必在 $M_1 \setminus \{Z\}$ 或 $M_2 \setminus \{Z\}$ 上共点（否则四个交点互异，$(L, M_1, L', M_2)$ 为 `RBRB` 四边形；特别地 $L$ 与 $L'$ 不能平行）。若 $|\mathcal{R}^*(M_1, M_2)| \ge 2$，不可能同时出现一条红线过 $A_1 \in M_1$、第二条过 $A_1$、第三条不过 $A_1$ 而过前两条在 $M_2$ 上的交点之一（后两条将失去公共交点而构成 `RBRB`），故 $\mathcal{R}^*(M_1, M_2)$ 中全体红线必共过**同一个**有限点 $P_* \in (M_1 \cup M_2) \setminus \{Z\}$，从而 $|\mathcal{R}^*(M_1, M_2)| \le d_{R, \Pi}(P_*)$。

   分两种情形统计 $T_{R B B}(\mathcal{R}_\Pi, \mathcal{B}_\Pi)$：
   * **情形 I（对一切 $P \in \Pi$ 有 $d_{R, \Pi}(P) \le 4$）：** 每对相交蓝线至多配 $4$ 条红线，相交蓝线对数 $\le \binom{b}{2}$，故 $T_{R B B} \le 4\binom{b}{2} = 2 b(b - 1)$。
   * **情形 II（存在 $P_0 \in \Pi$ 使 $d_{R, \Pi}(P_0) \ge 5$）：** 由第 1 条，$\mathcal{B}_\Pi$ 中至多 $1$ 条蓝线不过 $P_0$。
     * 若 $d_{B, \Pi}(P_0) \ge 5$，对偶地 $\mathcal{R}_\Pi$ 中亦至多 $1$ 条红线不过 $P_0$。三线同过 $P_0$ 不构成三角形，故每个 `R-B-B` 三角形 $(L, M_1, M_2)$ 或者由唯一不过 $P_0$ 的红线配一对蓝线（至多 $\binom{b}{2}$ 个），或者含唯一不过 $P_0$ 的蓝线 $N_*$ 配另一条蓝线与任一红线（至多 $(b - 1) r$ 个），合计 $\le \binom{b}{2} + r b \le 2 b(b - 1) + 2 r b$。
     * 若 $d_{B, \Pi}(P_0) \le 4$，则 $b = |\mathcal{B}_\Pi| \le d_{B, \Pi}(P_0) + 1 \le 5$。当 $b \le 1$ 时 $T_{R B B} = 0$；当 $2 \le b \le 5$ 时 $\binom{b}{2} = \frac{b - 1}{2} b \le 2 b$，每对蓝线至多配 $r$ 条红线，故 $T_{R B B} \le \binom{b}{2} r \le 2 r b$。

   故 $(1.1)$ 第一式恒成立；将红蓝互换相加并利用 $4 r b \le 2(r^2 + b^2)$ 即得第二式。

3. 证明 $(1.2)$：若对一切 $P \in \Pi$ 均有 $d_{R, \Pi}(P) \le 4$ 且 $d_{B, \Pi}(P) \le 4$，则 $I_{RB}(\Pi) = \sum_{P \in \Pi} d_{R, \Pi}(P) d_{B, \Pi}(P) \le q^2 \cdot 16 = 16 q^2$。否则不妨设某点 $P_0$ 有 $d_{R, \Pi}(P_0) \ge 5$：若 $d_{B, \Pi}(P_0) \le 4$，则 $b \le 5$，每条蓝线至多与 $r \le q^2 + q$ 条红线相交，故 $I_{RB}(\Pi) \le 5(q^2 + q) \le 10 q^2 < 16 q^2$（$q \ge 2$）；若 $d_{B, \Pi}(P_0) \ge 5$，则 $r \le (q + 1) + 1 = q + 2$ 且 $b \le q + 2$，故 $I_{RB}(\Pi) \le (q + 2)^2 \le 4 q^2 < 16 q^2$（$q \ge 2$）。$\square$

---

### 1.2 $\mathrm{PG}(3, q)$ 线面二阶矩不等式与 $\mathrm{AG}(3, q)$ 点线方差恒等式（【已证】）

**引理 1.2（三维空间线面二阶矩与点线截断方差，【已证】）。** 设 $K = \mathbb{F}_q$（$q \ge 2$ 为任意素数幂）。

1. **线面二阶矩：** 对 $K^3$ 中任意仿射直线集 $\mathcal{A}$，$M = |\mathcal{A}|$，记每张二维仿射平面 $\Pi \subset K^3$ 所含 $\mathcal{A}$ 中直线数为 $a_\Pi := |\{L \in \mathcal{A} : L \subset \Pi\}|$，则
   $$
   \sum_{\Pi \subset K^3} a_\Pi^2 \;\le\; \frac{q + 1}{q^2 + 1}\, M^2 \;+\; (q^2 + q)\, M.
   \tag{1.3}
   $$
2. **点线关联方差：** 对任意点子集 $V \subseteq K^3$，记 $\alpha := |V| / q^3 \in [0, 1]$，则遍历 $K^3$ 的全部 $q^2(q^2 + q + 1)$ 条仿射直线 $L$ 有精确恒等式
   $$
   \sum_{L \in \mathrm{Lines}(K^3)} \big(|L \cap V| - \alpha q\big)^2 \;=\; \alpha(1 - \alpha)\, q^3 (q^2 + q).
   \tag{1.4}
   $$

*证明。*
1. 将 $K^3 = \mathrm{AG}(3, q)$ 嵌入射影空间 $\mathrm{PG}(3, q)$。$\mathrm{PG}(3, q)$ 共有 $N_L = (q^2 + 1)(q^2 + q + 1)$ 条射影直线与 $N_P = (q + 1)(q^2 + 1) = q^3 + q^2 + q + 1$ 张射影平面；每条射影直线属于 $q + 1$ 张射影平面，每张射影平面含 $q^2 + q + 1$ 条射影直线，且**任意两张不同射影平面恰交于 $1$ 条射影直线**。记线-面关联矩阵为 $J \in \{0, 1\}^{N_L \times N_P}$，则
   $$
   J \mathbf{1}_{N_P} = (q + 1)\mathbf{1}_{N_L}, \qquad J^\top \mathbf{1}_{N_L} = (q^2 + q + 1)\mathbf{1}_{N_P}, \qquad J^\top J = (q^2 + q) I_{N_P} + \mathbf{1}_{N_P} \mathbf{1}_{N_P}^\top.
   $$
   将 $\mathcal{A}$ 视为 $\mathrm{PG}(3, q)$ 直线子集（无穷远平面上取值为 $0$），写指示向量为正交分解 $1_{\mathcal{A}} = \frac{M}{N_L} \mathbf{1}_{N_L} + v$，其中 $\langle v, \mathbf{1}_{N_L} \rangle = 0$，$\|v\|_2^2 = M - \frac{M^2}{N_L} \le M$。令 $y := J^\top v \in \mathbb{R}^{N_P}$，则 $\langle y, \mathbf{1}_{N_P} \rangle = \langle v, J \mathbf{1}_{N_P} \rangle = (q + 1)\langle v, \mathbf{1}_{N_L} \rangle = 0$，从而
   $$
   \langle J^\top \mathbf{1}_{N_L},\; y \rangle = (q^2 + q + 1)\langle \mathbf{1}_{N_P}, y \rangle = 0, \qquad \|J y\|_2^2 = \langle y, J^\top J y \rangle = (q^2 + q)\|y\|_2^2.
   $$
   由 Cauchy–Schwarz，$\|y\|_2^4 = \langle v, J y \rangle^2 \le \|v\|_2^2 \|J y\|_2^2 = (q^2 + q)\|v\|_2^2 \|y\|_2^2$，故 $\|y\|_2^2 \le (q^2 + q)\|v\|_2^2 \le (q^2 + q) M$。于是
   $$
   \sum_{\Pi \subset K^3} a_\Pi^2 \;\le\; \|J^\top 1_{\mathcal{A}}\|_2^2 \;=\; \frac{M^2}{N_L^2} \|J^\top \mathbf{1}_{N_L}\|_2^2 + \|y\|_2^2 \;\le\; \frac{M^2 N_P (q^2 + q + 1)^2}{(q^2 + 1)^2 (q^2 + q + 1)^2} + (q^2 + q) M \;=\; \frac{q + 1}{q^2 + 1}\, M^2 + (q^2 + q) M.
   $$

2. $K^3$ 中每点在 $q^2 + q + 1$ 条直线上，任意两个不同点唯一确定 $1$ 条直线，故
   $$
   \sum_L |L \cap V| = (q^2 + q + 1)|V| = \alpha q^3(q^2 + q + 1), \qquad \sum_L \binom{|L \cap V|}{2} = \binom{|V|}{2} = \frac{\alpha q^3(\alpha q^3 - 1)}{2}.
   $$
   由 $|L \cap V|^2 = 2\binom{|L \cap V|}{2} + |L \cap V|$ 得 $\sum_L |L \cap V|^2 = \alpha^2 q^6 + \alpha q^5 + \alpha q^4$。减去均值项 $q^2(q^2 + q + 1)(\alpha q)^2 = \alpha^2(q^6 + q^5 + q^4)$，即得 $(1.4)$。$\square$

---

### 1.3 定理 1 的完成（【已证】）

*证明。*
* **(a) 三维辛/Wenger 宿主 $\mathcal{W}_3$：** 对任意基点 $X_0 = (x_0, y_0, w_0) \in K^3$，仿射变换 $(x, y, w) \mapsto (x - x_0,\; y - y_0,\; w + x_0(y - y_0) - y_0(x - x_0) - w_0)$ 将 $X_0$ 移至原点 $\overline{O} = (0, 0, 0)$ 并保持 $\mathcal{W}_3$。过 $\overline{O}$ 的两条不同宿主线 $\overline{\ell}_1 = \{(x, a_1 x, 0)\}$ 与 $\overline{\ell}_2 = \{(x, a_2 x, 0)\}$（$a_1 \ne a_2$）均落在平面 $\{w = 0\}$ 内；任何在时刻 $x_1 \ne 0$ 遇 $\overline{\ell}_1$ 的其他宿主线 $\overline{L}(m, b, e)$ 必有 $b = (a_1 - m)x_1 \ne 0$ 且 $e = -b x_1$，其第三坐标 $b(x - x_1)$ 仅在 $x = x_1$ 处为零，而在 $x = x_1$ 处第二坐标 $a_1 x_1 \ne a_2 x_1$，故不可能与 $\overline{\ell}_2 \setminus \{\overline{O}\}$ 相交。因此 $\mathcal{W}_3$ 在**任意特征**下严格无三角形。

  对 $\mathcal{W}_3$ 的任意 `2+2` 无四边形子族 $(\mathcal{R}, \mathcal{B})$，收集全体 $(q - 1)^2 I_{RB}$ 个四元组 $(L_R, M_B, Y, Z)$（$\{X\} = L_R \cap M_B$，$Y \in L_R \setminus \{X\}$，$Z \in M_B \setminus \{X\}$）。因 $\mathcal{W}_3$ 无三角形，$\{Y, Z\}$ 不可能共属于 $\mathcal{W}_3$ 的任何直线（否则 $(L_R, M_B, YZ)$ 构成 $\mathcal{W}_3$ 的三角形），且完全重复 [redteam_round7_iota22_constructions_and_bounds.md](redteam_round7_iota22_constructions_and_bounds.md) 定理 1 第 2 部分的端点映射单射论证（此处 $T_{RRB} = T_{RBB} = 0$，纤维大小恒 $\le 1$），映射 $(L_R, M_B, Y, Z) \mapsto \{Y, Z\}$ 单射落入 $K^3$ 中不共属于 $\mathcal{W}_3$ 直线的无序点对集，后者的大小恰为 $\binom{q^3}{2} - q^3\binom{q}{2} = \frac{1}{2} q^3(q - 1)(q^2 + 1)$。两边同除以 $(q - 1)^2$ 即得 $I_{RB} \le \frac{q^3(q^2 + 1)}{2(q - 1)}$。

* **(b) 一般三维线族的显式线数上界：** 对 $K^3$（$q \ge 3$）中任意 `2+2` 无四边形族 $(\mathcal{R}, \mathcal{B})$，在 $K^3$ 上直接应用端点打包不等式（[redteam_round7_iota22_constructions_and_bounds.md](redteam_round7_iota22_constructions_and_bounds.md) 定理 1 第 2 部分，将点空间 $K^4$ 换为 $K^3$，证明逐字相同）：
  $$
  (q - 1)^2\, I_{RB}(\mathcal{R}, \mathcal{B}) \;-\; (q - 2)\big(T_{R R B} + T_{R B B}\big) \;\le\; \binom{q^3}{2} \;=\; \frac{q^3(q^3 - 1)}{2}.
  \tag{1.5}
  $$
  每个非退化几何三角形唯一张成一张二维仿射平面 $\Pi \subset K^3$，故由引理 1.1 之 $(1.1)$ 与引理 1.2 之 $(1.3)$：
  $$
  T_{R R B} + T_{R B B} \;=\; \sum_{\Pi \subset K^3} \big(T_{R R B}(\Pi) + T_{R B B}(\Pi)\big) \;\le\; 4\sum_{\Pi \subset K^3} \big(r_\Pi^2 + b_\Pi^2\big) \;\le\; \frac{4(q + 1)}{q^2 + 1}\big(|\mathcal{R}|^2 + |\mathcal{B}|^2\big) + 4(q^2 + q)\big(|\mathcal{R}| + |\mathcal{B}|\big).
  $$
  当 $q \ge 3$ 时，$\frac{q + 1}{q^2 + 1} \le \frac{2}{q}$，$q^2 + q \le 2 q^2$，$\frac{q - 2}{(q - 1)^2} < \frac{1}{q}$，且 $\frac{q^3(q^3 - 1)}{2(q - 1)^2} < \frac{q^6}{2(q - 1)^2} \le \frac{9}{8} q^4$（因 $q/(q-1) \le 3/2$）。代入 $(1.5)$ 并同除以 $(q - 1)^2$ 即得定理 1(b)。

* **(c) 无限制低度点截断 $\iota^{2+2}_{3\mathrm{D}, K_0}(q)$：** 记 $V_{\mathrm{low}} = \{X \in K^3 : d_R(X) + d_B(X) \le K_0 q\}$，$\alpha = |V_{\mathrm{low}}| / q^3 \in [0, 1]$，$I := \sum_{X \in V_{\mathrm{low}}} d_R(X) d_B(X)$。
  * 若 $3 \le q < 8 K_0$：每点 $X \in V_{\mathrm{low}}$ 上 $d_R(X) d_B(X) \le \frac{1}{4} K_0^2 q^2$，故 $I \le \frac{1}{4} K_0^2 q^5 < \frac{1}{4} K_0^2 (8 K_0)^{1/3} q^{14/3} = \frac{1}{2} K_0^{7/3} q^{14/3} < 18 K_0^{7/3} q^{14/3}$。
  * 若 $q \ge 8 K_0$：若 $\alpha \le K_0^{-1/3} q^{-1/3}$，同样由点度平凡界得 $I \le (\alpha q^3)\frac{1}{4} K_0^2 q^2 \le \frac{1}{4} K_0^{5/3} q^{14/3}$。现设 $\alpha > K_0^{-1/3} q^{-1/3}$，令 $\delta := \alpha K_0^{1/3} q^{-1/3}$。由 $q \ge 8 K_0$ 知 $\delta \le \frac{1}{2}\alpha$（从而 $\alpha - \delta \ge \frac{1}{2}\alpha$），且 $\delta q > q^{1/3} \ge 2$。定义截断高命中子族
    $$
    \mathcal{R}_* := \{L \in \mathcal{R} : |L \cap V_{\mathrm{low}}| \ge \delta q\}, \qquad \mathcal{B}_* := \{M \in \mathcal{B} : |M \cap V_{\mathrm{low}}| \ge \delta q\}.
    $$
    一方面，凡属于 $\mathcal{E}_{\mathrm{bad}} := (\mathcal{R} \setminus \mathcal{R}_*) \sqcup (\mathcal{B} \setminus \mathcal{B}_*)$ 的直线均满足 $|L \cap V_{\mathrm{low}}| < \delta q \le \frac{1}{2}\alpha q$。由引理 1.2 之 $(1.4)$ 及 $q^2 + q \le \frac{4}{3} q^2$（$q \ge 3$）：
    $$
    |\mathcal{E}_{\mathrm{bad}}| \cdot \Big(\frac{1}{2}\alpha q\Big)^2 \;<\; \sum_{L \in \mathrm{Lines}(K^3)} \big(|L \cap V_{\mathrm{low}}| - \alpha q\big)^2 \;\le\; \frac{4}{3} \alpha q^5 \;\Longrightarrow\; |\mathcal{E}_{\mathrm{bad}}| \;<\; \frac{16}{3\alpha}\, q^3.
    $$
    删去 $\mathcal{E}_{\mathrm{bad}}$ 对 $I$ 的损失至多为
    $$
    \sum_{X \in V_{\mathrm{low}}} \big(d_B(X) d_{\mathcal{R} \setminus \mathcal{R}_*}(X) + d_R(X) d_{\mathcal{B} \setminus \mathcal{B}_*}(X)\big) \;\le\; K_0 q \sum_{L \in \mathcal{E}_{\mathrm{bad}}} |L \cap V_{\mathrm{low}}| \;<\; K_0 q \cdot \frac{16}{3\alpha} q^3 \cdot (\delta q) \;=\; \frac{16}{3}\, K_0^{4/3}\, q^{14/3}.
    $$
    另一方面，作为 $(\mathcal{R}, \mathcal{B})$ 的子族，$(\mathcal{R}_*, \mathcal{B}_*)$ 仍无 `2+2` 四边形，且
    $$
    |\mathcal{R}_*| + |\mathcal{B}_*| \;\le\; \frac{1}{\delta q} \sum_{X \in V_{\mathrm{low}}} \big(d_R(X) + d_B(X)\big) \;\le\; \frac{\alpha K_0 q^4}{\delta q} \;=\; K_0^{2/3}\, q^{10/3}.
    $$
    对 $(\mathcal{R}_*, \mathcal{B}_*)$ 应用定理 1(b)，并利用 $q \ge 8 \implies q^{1/3} \ge 2$ 及 $K_0 \ge 1$：
    $$
    I_{RB}(\mathcal{R}_*, \mathcal{B}_*) \;\le\; \frac{9}{8} q^4 + \frac{8}{q^2}\big(K_0^{2/3} q^{10/3}\big)^2 + 8 q\big(K_0^{2/3} q^{10/3}\big) \;\le\; \Big(\frac{9}{32} + 8 + 4\Big) K_0^{4/3}\, q^{14/3}.
    $$
    加上删线损失 $\frac{16}{3} K_0^{4/3} q^{14/3}$，系数和为 $\frac{16}{3} + 12 + \frac{9}{32} < 18$，故 $I \le 18 K_0^{4/3} q^{14/3} \le 18 K_0^{7/3} q^{14/3}$。$\square$

---

## 2. 定理 2 的证明：五维接触超平面 $\mathcal{H}_{\mathrm{contact}}$ 的结构与谱分解

### 2.1 $\mathcal{W}_3$ 纤维吹胀、零跨壁三角形与无截断 $(\frac{1}{2}+o(1))q^6$ 上界（【已证】）

考虑投影 $\pi_{x y w} : K^4 \to K^3$，$(x, y, z, w) \mapsto (x, y, w)$。每条线 $L(a, b, c, d, e) = \{(x, ax+b, cx+d, bx+e)\} \in \mathcal{H}_{\mathrm{contact}}$ 投影为三维辛宿主线 $\overline{L}(a, b, e) = \{(x, ax+b, bx+e)\} \in \mathcal{W}_3$。对每条基线 $\overline{L} = \overline{L}(a, b, e) \in \mathcal{W}_3$，原像 $\Pi_{\overline{L}} := \pi_{x y w}^{-1}(\overline{L}) = \{(x, ax+b, z, bx+e) : (x, z) \in K^2\}$ 是 $K^4$ 中的二维仿射平面，而落在其上的宿主线族 $\{L(a, b, c, d, e) : (c, d) \in K^2\}$ 恰为 $\Pi_{\overline{L}} \cong K^2_{(x, z)}$ 中全体非竖直仿射直线 $z = c x + d$。

* **零跨壁三角形：** 设 $(L_1, L_2, L_3)$ 为 $\mathcal{H}_{\mathrm{contact}}$ 中任意非退化三角形，基线为 $\overline{L}_i = \pi(L_i) \in \mathcal{W}_3$。若三条基线互异，它们在 $K^3$ 中的交点不可能有两点重合（若 $\pi_{x y w}(L_1 \cap L_2) = \pi_{x y w}(L_1 \cap L_3)$，则两交点在 $L_1$ 上有相同 $x$ 坐标，必为 $K^4$ 中同一点，退化），从而 $(\overline{L}_1, \overline{L}_2, \overline{L}_3)$ 构成 $\mathcal{W}_3$ 的三角形，与 §1.3(a) 中 $\mathcal{W}_3$ 无三角形矛盾；若恰有两条基线相同（如 $\overline{L}_1 = \overline{L}_2 \ne \overline{L}_3$），则 $\overline{L}_3$ 与 $\overline{L}_1$ 仅交于单一基点 $\overline{X}_*$，迫使 $L_1 \cap L_3$ 与 $L_2 \cap L_3$ 在 $L_3$ 上具有同一 $x$ 坐标从而重合，亦退化。故必有 $\overline{L}_1 = \overline{L}_2 = \overline{L}_3$，即 $\mathcal{H}_{\mathrm{contact}}$ 的所有三角形均位于单张二维壁 $\Pi_{\overline{L}}$ 内。
* **无截断 `2+2` 上界：** 对 $\mathcal{H}_{\mathrm{contact}}$ 的任意 `2+2` 无四边形子族 $(\mathcal{R}, \mathcal{B})$，将相交红蓝对分为同壁（$\overline{L}_R = \overline{M}_B$）与跨壁（$\overline{L}_R \ne \overline{M}_B$）两部分：
  1. 同壁部分：在每张二维平面 $\Pi_{\overline{L}} \cong K^2$（共 $q^3$ 张）上直接应用引理 1.1 之 $(1.2)$，得 $I_{RB}^{\mathrm{vert}}(\mathcal{R}, \mathcal{B}) = \sum_{\overline{L} \in \mathcal{W}_3} I_{RB}(\Pi_{\overline{L}}) \le 16 q^5$。
  2. 跨壁部分：对每个跨壁交点 $X = L_R \cap M_B$（$\overline{L}_R \ne \overline{M}_B$）及 $Y \in L_R \setminus \{X\}$、$Z \in M_B \setminus \{X\}$，考虑无序端点对 $\{Y, Z\} \subset K^4$。若两个不同四元组给出同一 $\{Y, Z\}$，按 [redteam_round7_iota22_constructions_and_bounds.md](redteam_round7_iota22_constructions_and_bounds.md) 定理 1 第 2 部分，不产生 `2+2` 四边形的唯一可能是二者共用红线或共用蓝线并构成双色三角形；但共用一条边与另一侧两条边形成三角形会迫使三线同属一张壁 $\Pi_{\overline{L}}$，与跨壁假设 $\overline{L}_R \ne \overline{M}_B$ 矛盾！故跨壁四元组到 $\{Y, Z\}$ 的映射**严格单射**，且投影 $\{\overline{Y}, \overline{Z}\} \subset K^3$ 不共属于 $\mathcal{W}_3$ 的任何基线（共 $\frac{1}{2} q^3(q - 1)(q^2 + 1)$ 对基点，每对上方 $q^2$ 对纤维点），除以 $(q - 1)^2$ 即得 $I_{RB}^{\mathrm{cross}}(\mathcal{R}, \mathcal{B}) \le \frac{q^5(q^2 + 1)}{2(q - 1)}$。两项相加即证定理 2(a)。

---

### 2.2 单半 `no-RRBB` 的 $q^6 - q^5$ 稠密反例（【已证】）

取 $\mathcal{R} = \{L(0, b, 0, d, e) : (b, d, e) \in K^3\}$，$\mathcal{B} = \{L(a, b, c, d, e) : a \in K^\times,\; (b, c, d, e) \in K^4\}$。
* 若 $L(0, b, 0, d, e)$ 与 $L(0, b', 0, d', e')$ 在某 $x \in K$ 相交，则 $b = b'$，$d = d'$，$b x + e = b x + e' \implies e = e'$，故 $\mathcal{R}$ 中 $q^3$ 条红线两两不交（将 $K^4$ 划分为平行/展形线族），任何两点间无红红两步路（$W_R \equiv 0$），从而**不含任何 `RRBB` 四边形**。
* 在每点 $X = (x_0, y_0, z_0, w_0) \in K^4$ 处，恰有 $d_R(X) = 1$ 条红线（$(a, c) = (0, 0)$）与 $d_B(X) = q(q - 1)$ 条蓝线（$a \in K^\times, c \in K$），故 $I_{RB}(\mathcal{R}, \mathcal{B}) = q^4 \cdot 1 \cdot q(q - 1) = q^6 - q^5$。$\square$

---

### 2.3 $(K^5, +)$ 交换谱与 Heisenberg 柱面 $C_\Pi$ 分解（【已证】+【已证·引用】）

**跨壁交换群 Cayley 谱：** $L(a, b, c, d, e)$ 与 $L(a', b', c', d', e')$（$a' - a = u \in K^\times$）在 $K^4$ 中相交，当且仅当交点时刻 $x = -(b' - b)/(a' - a) = -s/u$（记 $s = b' - b, v = c' - c$）满足 $d' - d = -(c' - c)x = v s / u$ 且 $e' - e = -(b' - b)x = s^2 / u$。连接条件仅依赖差向量，故跨壁相交图恰为交换群 $(K^5, +)$ 上的无向 Cayley 图 $\mathrm{Cay}(K^5, \Gamma_{\mathrm{contact}})$，其中 $\Gamma_{\mathrm{contact}} = \{(u, s, v, v s / u, s^2 / u) : u \in K^\times, s, v \in K\}$。对任意频率 $\xi = (\xi_1, \dots, \xi_5) \in K^5$，作双射代换 $s = u t$（$t \in K$）：
$$
\lambda(\xi) \;=\; \sum_{u \in K^\times} \sum_{t \in K} \psi\!\big(u(\xi_1 + \xi_2 t + \xi_5 t^2)\big) \sum_{v \in K} \psi\!\big(v(\xi_3 + \xi_4 t)\big).
\tag{2.1}
$$
内层对 $v$ 求和当且仅当 $\xi_3 + \xi_4 t = 0$ 时为 $q$（否则为 $0$），对 $u \in K^\times$ 求和当且仅当 $\xi_1 + \xi_2 t + \xi_5 t^2 = 0$ 时为 $q - 1$（否则为 $-1$），直接读出全部特征值：
* $\xi = \mathbf{0}$：$\lambda(\mathbf{0}) = q^2(q - 1)$；
* $\xi_4 = 0, \xi_3 \ne 0$：$\lambda(\xi) = 0$；
* $\xi_4 = \xi_3 = 0, (\xi_1, \xi_2, \xi_5) \ne \mathbf{0}$：设二次式 $\xi_1 + \xi_2 t + \xi_5 t^2 = 0$ 在 $K$ 中有 $r \in \{0, 1, 2\}$ 个根，则 $\lambda(\xi) = (r - 1) q^2 \in \{-q^2, 0, +q^2\}$；
* $\xi_4 \ne 0$：令 $t_* = -\xi_3 / \xi_4$，当 $\xi_1 + \xi_2 t_* + \xi_5 t_*^2 = 0$ 时 $\lambda(\xi) = q(q - 1)$，否则 $\lambda(\xi) = -q$。

**Heisenberg 柱面 $C_\Pi$（$\operatorname{char} K > 3$）：** 固定对偶抛物线 $\Pi : b = \alpha a^2 + \beta a + \gamma$（$\alpha \in K^\times$，共 $q^2(q - 1)$ 条），令 $C_\Pi := \{L(a, b, c, d, e) \in \mathcal{H}_{\mathrm{contact}} : b = \alpha a^2 + \beta a + \gamma\}$（含 $q^4$ 条线；每对 $a_1 \ne a_2$ 的相交线恰同属 $q - 1$ 个 $C_\Pi$）。在 $C_\Pi$ 上作双射坐标变换 $(a, c, d, e) \leftrightarrow (\tilde{a}, c, \tilde{d}, \tau) \in K^4$：
$$
\tilde{a} := a + \frac{\beta}{2\alpha}, \qquad \tilde{d} := \alpha^{-1} d - \tilde{a} c, \qquad \tau := \alpha^{-2}\big(e - (\alpha^2 a^3 + 2\alpha\beta a^2 + \beta^2 a)\big) - \frac{a^3}{3}.
$$
将 $b - b' = \alpha(\tilde{a} - \tilde{a}')(\tilde{a} + \tilde{a}')$ 代入相交方程 $d' - d = (c' - c)(b' - b)/(a' - a)$ 与 $e' - e = (b' - b)^2/(a' - a)$：
1. 第一式化为 $\alpha^{-1}(d' - d) = (c' - c)(\tilde{a}' + \tilde{a}) = (\tilde{a}' c' - \tilde{a} c) + (\tilde{a} c' - \tilde{a}' c)$，即 $\tilde{d}' - \tilde{d} = \tilde{a} c' - \tilde{a}' c$；
2. 第二式与第七轮引理 5.1(ii) 完全相同，化为 $\tau' - \tau = -(\tilde{a}' - \tilde{a})^3 / 3$。

定义四维幂零群 $G_4 = \mathbb{H}_3(K) \times K$ 上的群乘法
$$
(\tilde{a}, c, \tilde{d}, \tau) \star (u, v, w, z) \;:=\; \big(\tilde{a} + u,\;\; c + v,\;\; \tilde{d} + w + (\tilde{a} v - c u),\;\; \tau + z\big),
$$
则 $C_\Pi$ 的相交图精确同构于右乘 Cayley 图 $\mathrm{Cay}(G_4, \mathcal{S})$，其中对称生成集为 $\mathcal{S} = \{(u, v, 0, -u^3/3) : u \in K^\times, v \in K\}$（$|\mathcal{S}| = q(q - 1)$）。

* **四步闭合公式：** 设 $p_1 \xrightarrow{g_1} p_2 \xrightarrow{g_2} p_3$ 与 $p_1 \xrightarrow{g_4} p_4 \xrightarrow{g_3} p_3$（$g_i = (u_i, v_i, 0, -u_i^3/3) \in \mathcal{S}$）在 $G_4$ 中闭合（$g_1 \star g_2 = g_4 \star g_3$）。由第一与第四坐标，$u_1 + u_2 = u_3 + u_4 =: U$ 且 $u_1^3 + u_2^3 = u_3^3 + u_4^3 \iff 3 U(u_3 u_4 - u_1 u_2) = 0$。若 $U = 0$（即 $\tilde{a}_3 = \tilde{a}_1, \tilde{a}_4 = \tilde{a}_2$），四交点时刻 $x = -\alpha(\tilde{a}_i + \tilde{a}_{i+1})$ 全等于 $-\alpha(2\tilde{a}_1 + u_1)$，四线共交于一点（退化）；若 $U \ne 0$，则 $\{u_1, u_2\} = \{u_3, u_4\}$，其中 $u_4 = u_1$ 会使 $L_2, L_4$ 与 $L_1$ 交于同一时刻（退化），故非退化闭合必有 $u_4 = u_2, u_3 = u_1$（且 $u_2 \ne \pm u_1$）。此时第二、三坐标方程 $v_3 + v_4 = v_1 + v_2$ 与 $u_2 v_3 - u_1 v_4 = u_1 v_2 - u_2 v_1$ 有唯一解（行列式 $-(u_1 + u_2) \ne 0$）：
  $$
  v_3 = v_1 + \frac{2(u_1 v_2 - u_2 v_1)}{u_1 + u_2}, \qquad v_4 = v_2 - \frac{2(u_1 v_2 - u_2 v_1)}{u_1 + u_2},
  $$
  且四个斜率 $\tilde{a}_1, \tilde{a}_1 + u_1, \tilde{a}_1 + u_1 + u_2, \tilde{a}_1 + u_2$ 与四个交点时刻均两两互异，恒构成非退化几何四边形。
* **中心 Fourier 算子范数：** 对中心坐标 $(\tilde{d}, \tau) \in K^2$ 做二维加性 Fourier 变换，邻接算子分块对角化为 $q^2$ 个作用在 $(\tilde{a}, c) \in K^2$ 上的 $q^2 \times q^2$ 矩阵 $M_{\xi_d, \xi_\tau}$，其矩阵元（$u = \tilde{a}' - \tilde{a} \ne 0, v = c' - c$）为 $\psi\big(\xi_d(\tilde{a} v - c u) - \xi_\tau u^3 / 3\big)$：
  * 当 $\xi_d = 0, \xi_\tau = 0$ 时，$M_{0, 0} = (J_q - I_q) \otimes J_q$，主特征值 $q(q - 1)$，其余特征值属于 $\{-q, 0\}$；
  * 当 $\xi_d = 0, \xi_\tau \ne 0$ 时，$M_{0, \xi_\tau} = A_{\xi_\tau} \otimes J_q$，由三次多项式 Weil 界（$\operatorname{char} K > 3$）得 $\|M_{0, \xi_\tau}\|_{\mathrm{op}} \le q(2\sqrt{q} + 1)$【已证·引用】；
  * 当 $\xi_d \ne 0$ 时，直接计算 $(M_{\xi_d, \xi_\tau} M_{\xi_d, \xi_\tau}^*)_{(\tilde{a}_1, c_1), (\tilde{a}_2, c_2)}$：对中间指标 $(\tilde{a}', c')$（$\tilde{a}' \notin \{\tilde{a}_1, \tilde{a}_2\}$）求和时，$c'$ 的相位系数为 $\xi_d(\tilde{a}_1 - \tilde{a}_2) c'$。若 $\tilde{a}_1 \ne \tilde{a}_2$，对 $c' \in K$ 求和恒为 $0$；若 $\tilde{a}_1 = \tilde{a}_2 = a$，三次项对消，剩 $q \sum_{\tilde{a}' \ne a} \psi(\xi_d(c_2 - c_1)\tilde{a}')$，当 $c_1 = c_2$ 时为 $q(q - 1)$，当 $c_1 \ne c_2$ 时为 $-q\,\psi(\xi_d(c_2 - c_1)a)$。故每个 $a$-对角块恰为 $q^2 I_q - q u_a u_a^*$（其中 $(u_a)_c = \psi(-\xi_d a c)$，$\|u_a\|_2^2 = q$），特征值为 $q^2$（重数 $q - 1$）与 $0$（重数 $1$），从而 $\|M_{\xi_d, \xi_\tau}\|_{\mathrm{op}} = q$。$\square$

---

## 3. 定理 3 的证明：一般二阶幂零宿主 $\mathcal{W}_f$ 的星形等变归约

设 $f : K \to K$ 为任意函数（$K = \mathbb{F}_q$，$q$ 奇），$\mathcal{W}_f := \{L(a, b, f(a), d, e) : (a, b, d, e) \in K^4\} \subset \mathcal{H}_{\mathrm{contact}}$。

1. **传递自同构保持性（【已证】）：** [round6_v5_general_2plus2_power_saving.md](round6_v5_general_2plus2_power_saving.md) 引理 1.1 的仿射变换 $\Phi_{X_0}$ 作用于 $\mathcal{H}_{\mathrm{contact}}$ 时给出 $\Phi_{X_0}(L(a, b, c, d, e)) = L(a, b', c, d', e')$（其中 $d' = c x_0 + d - z_0$，$b', e'$ 同前），**同时保持 $a$ 与 $c$ 不变**。故对一切 $f : K \to K$，$\Phi_{X_0}(\mathcal{W}_f) = \mathcal{W}_f$。
2. **$(K^\times, \times)$-等变星形闭合图 $\mathcal{G}_f$（【已证】）：** 在原点 $O$ 处，过 $O$ 的宿主线为 $\ell_0(a) = L(a, 0, f(a), 0, 0)$（$a \in K$），在时刻 $x \in K^\times$ 遇 $\ell_0(a)$ 的其他宿主线为 $L_a(x, m) = L(m, (a-m)x, f(m), (f(a)-f(m))x, -(a-m)x^2)$（$m \ne a$）。对 $a_1 \ne a_2 \in K$，$L_{a_1}(x_4, m)$ 与 $L_{a_2}(x_2, m_3)$ 在时刻 $x_3 \notin \{0, x_2, x_4\}$ 相交形成非退化四边形，当且仅当无量纲比值 $t = x_3 / x_4 \in K \setminus \{0, 1\}$ 与 $r = x_2 / x_4 \in K \setminus \{0, t\}$ 满足（记 $k_1 = m - a_1 \ne 0$）：
   $$
   r(t) = \frac{-k_1(t - 1)}{(a_2 - m) t + k_1}, \qquad m_3(t) = \frac{m t - k_1 - a_2 r(t)}{t - r(t)},
   \tag{3.1}
   $$
   $$
   \big(f(m) - f(m_3(t))\big)\, t \;=\; \big(f(a_2) - f(m_3(t))\big)\, r(t) - \big(f(a_1) - f(m)\big).
   \tag{3.2}
   $$
   由于 $(3.1)$–$(3.2)$ 完全不含 $x_4$，闭合关系 $(a_1, m, x_4) \sim (a_2, m_3, r(t) x_4)$ 对任意 $f$ 均在乘性伸缩 $x \mapsto \lambda x$（$\lambda \in K^\times$）下不变！完全重复 [round6_v5_general_2plus2_power_saving.md](round6_v5_general_2plus2_power_saving.md) 引理 1.2 与引理 2.2(1)，对 $\mathcal{W}_f$ 的任意 `2+2` 无四边形染色 $(\mathcal{R}, \mathcal{B})$，每个基点处的异色邻线集是 $\mathcal{G}_f$ 的独立集，故 $I_{RB}(\mathcal{R}, \mathcal{B}) \le \frac{q^4}{2(q - 1)} \alpha(\mathcal{G}_f)$，且 $\mathcal{G}_f$ 的邻接矩阵按 $\chi \in \widehat{K^\times}$ 分块对角化为 $q - 1$ 个 $q(q-1) \times q(q-1)$ 厄米矩阵 $M_\chi^{(f)}$。$\square$

**数值谱表（【数值】，不作渐近依据）：** 对 $f(a) \in \{a^2, a^3, a^4\}$ 在 $p \in \{7, 11, 13, 17, 19\}$ 上精确计算 $\mathcal{G}_f$ 的平均度 $\bar{d}$、最小特征值 $\lambda_{\min}$ 与比值 $-\lambda_{\min}/(\bar{d} - \lambda_{\min})$：

| $p$ | $f=a^2$ (`v5`)：$\bar{d},\; \lambda_{\min},\; \text{比值}$ | $f=a^3$：$\bar{d},\; \lambda_{\min},\; \text{比值}$ | $f=a^4$：$\bar{d},\; \lambda_{\min},\; \text{比值}$ |
|---|---|---|---|
| 7 | `4.00`, `-3.444`, `0.463` | `2.29`, `-2.655`, `0.537` | `2.29`, `-3.303`, `0.591` |
| 11 | `8.00`, `-6.486`, `0.448` | `5.82`, `-5.004`, `0.462` | `4.36`, `-3.938`, `0.474` |
| 13 | `10.00`, `-7.119`, `0.416` | `7.69`, `-4.671`, `0.378` | `7.23`, `-5.600`, `0.437` |
| 17 | `14.00`, `-8.421`, `0.376` | `11.53`, `-6.498`, `0.361` | `9.76`, `-6.391`, `0.396` |
| 19 | `16.00`, `-9.134`, `0.363` | `13.47`, `-7.595`, `0.361` | `13.26`, `-7.452`, `0.360` |

---

## 4. 独立核验脚本

脚本 [verify_round7_route1_3d_and_contact.py](../experiments/verify_round7_route1_3d_and_contact.py) 仅使用 Python 标准库（兼容 Python 3.8+），通过 `--self-test` 执行四组确定性测试：

1. **Suite 1（二维平面双色三角形引理，覆盖奇偶特征 $q \in \{2, 3, 4, 5\}$，含 $\mathbb{F}_4 = \mathbb{F}_{2^2}$）：** 在 $\mathrm{AG}(2, q)$ 上全枚举四边形并生成含重度扇束（$d_R(P_0) \ge 5$）在内的多样 `2+2` 无四边形配置，逐一核对扇束排他性、$T_{RBB} \le 2b(b-1)+2rb$、$T_{RRB}+T_{RBB} \le 4(r^2+b^2)$ 与 $I_{RB} \le 16 q^2$。
2. **Suite 2（三维一般 `2+2` 定理、线面二阶矩、点线方差与三维辛宿主 $\mathcal{W}_3$，$q \in \{3, 4, 5\}$）：** 在 $\mathrm{PG}(3, 3)$ 与特征二射影空间 $\mathrm{PG}(3, 4)$ 上精确验证 $J^\top J = (q^2+q)I + \mathbf{1}\mathbf{1}^\top$ 与不等式 $(1.3)$，在 $\mathrm{AG}(3, 3)$ 与 $\mathrm{AG}(3, 4)$ 上精确验证方差恒等式 $(1.4)$、三维 Wenger 几何无三角形性质及上界 $\frac{q^3(q^2+1)}{2(q-1)}$，以及含三角形三维 `2+2` 无四边形线族的定理 1(b) 显式不等式。
3. **Suite 3（五维接触超平面 $\mathcal{H}_{\mathrm{contact}}$ 的零跨壁三角形、单半 $q^6 - q^5$ 反例、$(K^5, +)$ 谱与 Heisenberg 柱面 $C_\Pi$）：** 在 $q = 3, 5$ 上验证 $\mathcal{H}_{\mathrm{contact}}$ 无跨壁三角形、单半构造 `RRBB = 0` 且 $I_{RB} = q^6 - q^5$；在 $q \in \{3, 5, 7, 9\}$（含扩域 $\mathbb{F}_9$）上核对 $(2.1)$ 的闭式特征值；在 $q \in \{5, 7\}$ 上核对 $M_{\xi_d, \xi_\tau} M_{\xi_d, \xi_\tau}^*$ 的块对角公式及 $C_\Pi$ 非交换闭合公式在 $K^4$ 中生成真实非退化几何四边形。
4. **Suite 4（一般幂零宿主 $\mathcal{W}_{a^3}, \mathcal{W}_{a^4}$ 的传递规范与 $(K^\times, \times)$-等变闭合图 $\mathcal{G}_f$）：** 在 $q \in \{5, 7, 11\}$ 上验证 $\Phi_{X_0}$ 保持 $\mathcal{W}_f$，$(3.1)$–$(3.2)$ 的每条闭合边对应 $K^4$ 中真实非退化四边形、$f = a^3$ 打破 $a_1 + a_3 = a_2 + a_4$，以及特征标块 $M_\chi^{(f)}$ 的厄米对称性与度数范围。
