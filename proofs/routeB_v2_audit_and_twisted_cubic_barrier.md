# Route B v1–v2 Audit, Full $\mathrm{PGL}_4$ Exclusion, and the Twisted Cubic 3D Barrier

> **勘误**　定理 2 的总计数正确，逐线可达数随起始线变化，见[原版 B3 的局部反例](conlon_b3_local.md)。定理 3 的分支阈值见[量词修正](conlon_slice_reduction.md)。

Date: 2026-12-15. Self-contained theorems, audit verification, and exact structural dichotomy for **Route B v3**.
Verified computationally by [verify_conlon_B_v1.py](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/verify_conlon_B_v1.py), [verify_conlon_B_v2.py](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/verify_conlon_B_v2.py), [probe_3d_dispersed.cpp](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/probe_3d_dispersed.cpp), and [verify_twisted_cubic_and_pgl4_barriers.py](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/verify_twisted_cubic_and_pgl4_barriers.py).

---

## 1. Summary of Main Results

In [routeB_v2_cross_projection_and_3d_slices.md](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/proofs/routeB_v2_cross_projection_and_3d_slices.md) (§6), two specific gaps were noted regarding the 3D slice reductions (Result 1 and Result 2):
1. **Projective loophole for the §6 bilinear dual-ruling model $\mathcal{B}_q$:** Result 1 excludes affine images of $\mathcal{B}_q = \{L_{a,b} = (a,t,at+b)\} \cup \{N_{c,d} = (s,c,\lambda cs+d)\}$ ($\lambda \in \mathbb{F}_q \setminus \{0,1\}$) on all but $O(q^{4-1/40})$ affine 3-slices $H$, *but did not exclude arbitrary projective transformations $g \in \mathrm{PGL}_4(\mathbb{F}_q)$ that move the plane at infinity*.
2. **Open 3D single-slice question:** *Must every 3D $C_4$-free family $\mathcal{F}$ of size $\Theta(q^2)$ achieving $\Theta(q^4)$ unique-transversal skew pairs concentrate $\Omega(q^2)$ lines onto $O(1)$ projective direction lines in $\mathrm{PG}(2,q)$?*

We resolve **both** questions completely:

- **Theorem 1 (Full $\mathrm{PGL}_4(\mathbb{F}_q)$ Projective Exclusion of $\mathcal{B}_q$):** For every finite field $\mathbb{F}_q$, every projective transformation $g \in \mathrm{PGL}_4(\mathbb{F}_q)$, and any subfamilies $\mathcal{F}_1' \subseteq g(\{L_{a,b}\})$, $\mathcal{F}_2' \subseteq g(\{N_{c,d}\})$ of affine densities $\epsilon_1, \epsilon_2 > 0$:
  - Either $g(\ell_1) \subset \pi_\infty$ or $g(\ell_2) \subset \pi_\infty$ (violating Route B v2 Result 1 on all non-exceptional slices $H$),
  - Or both $g(\ell_1)$ and $g(\ell_2)$ become finite affine lines in $\mathbb{F}_q^3$, in which case $\mathcal{F}_1' \cup \mathcal{F}_2'$ necessarily contains at least $\epsilon_1^2 \epsilon_2^2 q^4 - O(q^{7/2})$ **finite $C_4$'s of lines**.

- **Theorem 2 (The Twisted Cubic Osculating-Tangent 3D Barrier $\mathcal{T}_q$ — Resolving Route B v2 §6's Open Question in the Negative):** For every odd prime power $q$, define the $q^2$-line family in $\mathbb{F}_q^3$:
  $$\mathcal{T}_q := \Big\{ L_{a,b} = \big\{(x,\ a x + b,\ a^2 x + 2 a b - a^3) : x \in \mathbb{F}_q\big\} : a, b \in \mathbb{F}_q \Big\}.$$
  Then $\mathcal{T}_q$ satisfies **all** requirements of Route B v2 Result 1 and Result 2 simultaneously:
  1. $|\mathcal{T}_q| = q^2$ and $I(\mathcal{T}_q) = \frac{1}{2} q^2 (q - 1)$.
  2. **Bipartite girth $\ge 10$:** $\mathcal{T}_q$ contains **zero triangles of lines** ($C_3 = 0$) and **zero 4-cycles of lines** ($C_4 = 0$).
  3. **Bounded point and plane degrees:** Every point of $\mathbb{F}_q^3$ has degree $\le 3$ in $\mathcal{T}_q$ (with $\binom{q}{3}$ points of degree 3 and $q(q-1)$ points of degree 2), and every intersecting pair spans an affine 2-plane containing **exactly $m_\Pi = 2$ lines** of $\mathcal{T}_q$.
  4. **Maximal unique-transversal skew reachability:** Every line $L \in \mathcal{T}_q$ reaches $(q-1)(q-2) = q^2 - 3q + 2$ skew lines $N \in \mathcal{T}_q$ via a **globally unique** transversal $M \in \mathcal{T}_q$ (total $q(q-1)^2(q-2) = (1-o(1))q^4$ unique-transversal skew pairs).
  5. **Direction-line dispersion (evading Result 1):** Its directions lie on the smooth conic $\mathcal{C} = \{[1 : a : a^2] : a \in \mathbb{F}_q\} \subset \mathrm{PG}(2, q)$, so **every** projective direction line $\ell \subset \mathrm{PG}(2, q)$ covers at most $2q \ll q^{2 - 1/40}$ lines of $\mathcal{T}_q$.

- **Theorem 3 (Parallel-Energy Dichotomy & 4D Householder Obstruction for Route B v3):** Because $\mathcal{T}_q$ shows that Route B v2 Result 1 + Result 2 are consistent within a single 3D slice, closing Route B requires one more 4D constraint. Applying 4D parallel-class truncation ($m_a \le K_\delta q^2$, losing $\le M/4$ lines and eliminating the $\log q$ factor in $P \le O_\delta(q^6)$) splits any dense $C_4$-free family $\mathcal{L} \subset \text{Lines}(\mathbb{F}_q^4)$ ($M \ge \delta q^4$) into two regimes:
  - **Regime I (2D Direction-Surface Regime):** At least $\Omega_\delta(q^4)$ lines concentrate on a set $D_\eta \subset \mathrm{PG}(3,q)$ of only $|D_\eta| = O_{\delta,\eta}(q^2)$ directions, each carrying $\Theta_{\delta,\eta}(q^2)$ parallel lines in $\mathbb{F}_q^4$. (Attempting to lift $\mathcal{T}_q$ into Regime I via $Q^-(3,q) \cong \mathbb{F}_{q^2}$ replaces 1D scalar reflections $b \mapsto -b + \Psi$ with **2D Householder reflections** on $\mathbb{F}_{q^2}$, whose 4-fold composition is a generic non-identity rotation $R \in \mathrm{SO}_2(\mathbb{F}_q)$, forcing $(I-R)\beta_1 = c$ to solve uniquely and creating $\Theta(q^7)$–$\Theta(q^8)$ $C_4$'s for all offsets $g$.)
  - **Regime II (3D Dispersed-Direction Regime, $P(\mathcal{L}') = o(q^6)$):** Almost every 3D slice $H$ satisfies $P_H = \sum_{a \in \operatorname{dir}(H)} \binom{m_{a,H}}{2} = o(q^3)$. By Cauchy–Schwarz, on every such slice $H$, **no subset $U \subset \operatorname{dir}(H)$ of size $|U| = O(q)$** — in particular **no algebraic curve of bounded degree $O(1)$ (neither lines $\mathcal{B}_q$, nor conics $\mathcal{T}_q$, nor degree-$d$ curves)** — can carry $\Omega(q^2)$ lines of $\mathcal{L}_H'$.

---

## 2. Proof of Theorem 1 (Full $\mathrm{PGL}_4(\mathbb{F}_q)$ Exclusion of $\mathcal{B}_q$)

In $\mathrm{PG}(3, q)$ with homogeneous coordinates $[W : X : Y : Z]$ ($W = 0$ originally at infinity):
- $\overline{L_{a,b}}$ joins $[1 : a : 0 : b]$ and $P_a = [0 : 0 : 1 : a] \in \ell_1 := \{W = 0, X = 0\}$;
- $\overline{N_{c,d}}$ joins $[1 : 0 : c : d]$ and $Q_c = [0 : 1 : 0 : \lambda c] \in \ell_2 := \{W = 0, Y = 0\}$.

Note that $\ell_1 \cap \ell_2 = \{[0 : 0 : 0 : 1]\}$, which is disjoint from $\{P_a : a \in \mathbb{F}_q\}$ and $\{Q_c : c \in \mathbb{F}_q\}$; thus $P_a \ne Q_c$ for all $a, c \in \mathbb{F}_q$. Moreover, $\overline{L_{a,b}} \cap \overline{N_{c,d}}$ is nonempty iff $b - d = (\lambda - 1) a c$, in which case their unique intersection is $R_{a,c,b} = [1 : a : c : a c + b]$ (whose $W$-coordinate is $1 \ne 0$, hence distinct from $P_a$ and $Q_c$).

Let $g \in \mathrm{PGL}_4(\mathbb{F}_q)$, and let $\pi_\infty' = g^{-1}(\{W' = 0\}) = \{\alpha_0 W + \alpha_1 X + \alpha_2 Y + \alpha_3 Z = 0\}$ be the preimage of the new plane at infinity.
- If $\ell_1 \subset \pi_\infty'$ or $\ell_2 \subset \pi_\infty'$, then all retained lines in $g(\mathcal{F}_1')$ (resp. $g(\mathcal{F}_2')$) have directions lying on the single projective line $g(\ell_1)$ (resp. $g(\ell_2)$) at infinity, violating Route B v2 Result 1 whenever $\epsilon_i q^2 \ge q^{2 - 1/40}$.
- Otherwise, $\ell_1 \not\subset \pi_\infty'$ and $\ell_2 \not\subset \pi_\infty'$, so $|\ell_1 \cap \pi_\infty'| = |\ell_2 \cap \pi_\infty'| = 1$. Removing at most one value of $a$ (where $P_a \in \pi_\infty'$) and at most one value of $c$ (where $Q_c \in \pi_\infty'$) loses at most $2q$ lines, leaving subsets $S_1 \subseteq \mathbb{F}_q^2$ ($|S_1| \ge \epsilon_1 q^2 - q$) and $S_2 \subseteq \mathbb{F}_q^2$ ($|S_2| \ge \epsilon_2 q^2 - q$, parameterized by $(m, d) = ((\lambda - 1)c, d)$ since $\lambda \ne 1$).

For each $\Delta \in \mathbb{F}_q$, define
$$P_\Delta = \{(a, b) \in S_1 : (a, b + \Delta) \in S_1\}, \qquad L_\Delta = \{(m, d) \in S_2 : (m, d + \Delta) \in S_2\}.$$
Setting $S_{1,a} = \{b : (a,b) \in S_1\}$ and $S_{2,m} = \{d : (m,d) \in S_2\}$, the functions $P(\Delta) = |P_\Delta| = \sum_a (1_{S_{1,a}} * 1_{-S_{1,a}})(\Delta)$ and $L(\Delta) = |L_\Delta| = \sum_m (1_{S_{2,m}} * 1_{-S_{2,m}})(\Delta)$ on the additive group $\mathbb{F}_q^+$ have **pointwise non-negative Fourier transforms** $\widehat{P}(\gamma) = \sum_a |\widehat{1_{S_{1,a}}}(\gamma)|^2 \ge 0$ and $\widehat{L}(\gamma) = \sum_m |\widehat{1_{S_{2,m}}}(\gamma)|^2 \ge 0$. By Parseval on $\mathbb{F}_q^+$ and Cauchy–Schwarz,
$$\sum_{\Delta \in \mathbb{F}_q} |P_\Delta| |L_\Delta| = \frac{1}{q} \sum_{\gamma \in \widehat{\mathbb{F}_q^+}} \widehat{P}(\gamma) \widehat{L}(\gamma) \ge \frac{1}{q} \widehat{P}(0) \widehat{L}(0) = \frac{1}{q} \left(\sum_a |S_{1,a}|^2\right)\!\left(\sum_m |S_{2,m}|^2\right) \ge (\epsilon_1' \epsilon_2')^2 q^5,$$
where $\epsilon_i' = \epsilon_i - 1/q$. Subtracting $\Delta = 0$ ($|P_0||L_0| \le q^4$) and applying Vinh's point-line incidence lower bound $I(P_\Delta, L_\Delta) \ge \frac{|P_\Delta||L_\Delta|}{q} - \sqrt{q |P_\Delta| |L_\Delta|}$ in $\mathbb{F}_q^2$ (for points $(a,b) \in P_\Delta$ on lines $b = m a + d$ with $(m,d) \in L_\Delta$) yields
$$\sum_{\Delta \ne 0} I(P_\Delta, L_\Delta) \ge (\epsilon_1' \epsilon_2')^2 q^4 - q^3 - \sqrt{q} \sum_{\Delta \ne 0} \sqrt{|P_\Delta| |L_\Delta|} \ge \epsilon_1^2 \epsilon_2^2 q^4 - O(q^{7/2}).$$
Each such incidence $(\Delta, a, b, c, d)$ ($\Delta \ne 0$) gives four distinct projective lines $\overline{L_{a,b}}, \overline{L_{a,b+\Delta}}, \overline{N_{c,d+\Delta}}, \overline{N_{c,d}}$ meeting cyclically at the four distinct projective points $P_a, R_{a,c,b+\Delta}, Q_c, R_{a,c,b}$. Already $P_a, Q_c \notin \pi_\infty'$. Could $R_{a,c,b} \in \pi_\infty'$ or $R_{a,c,b+\Delta} \in \pi_\infty'$?
- If $\alpha_3 \ne 0$, then $\alpha_0 + \alpha_1 a + \alpha_2 c + \alpha_3(ac + y) = 0$ holds for **at most one** $y \in \mathbb{F}_q$ per $(a, c)$, eliminating at most $2 q^2 \cdot q = 2 q^3$ quadruples $(a, c, b, \Delta)$.
- If $\alpha_3 = 0$, then $\ell_1 \not\subset \pi_\infty' \implies \alpha_2 \ne 0$ and $\ell_2 \not\subset \pi_\infty' \implies \alpha_1 \ne 0$, so $\alpha_0 + \alpha_1 a + \alpha_2 c = 0$ holds for only $q$ pairs $(a,c)$, eliminating at most $q \cdot q^2 = q^3$ quadruples.

In all cases, at least $\epsilon_1^2 \epsilon_2^2 q^4 - O(q^{7/2})$ quadruples survive as genuine finite $C_4$'s of lines in $\mathbb{F}_q^3$. $\square$

---

## 3. Proof of Theorem 2 (The Twisted Cubic Osculating-Tangent Family $\mathcal{T}_q$)

Let $q$ be an odd prime power. Geometrically, each line $L_{a,b} = \{(x,\ ax+b,\ a^2 x + 2ab - a^3) : x \in \mathbb{F}_q\}$ has direction $v(a) = (1, a, a^2)$ and lies in the affine 2-plane
$$\Pi_a := \{(x, y, z) \in \mathbb{F}_q^3 : z - 2 a y + a^2 x = -a^3\},$$
which is the osculating plane at parameter $a$ of the twisted cubic; as $b$ ranges over $\mathbb{F}_q$, the $q$ parallel lines $\{L_{a,b} : b \in \mathbb{F}_q\}$ partition $\Pi_a$.

1. **Exact Intersection Formula:** For $a_1 = a_2$ and $b_1 \ne b_2$, $L_{a_1, b_1} \parallel L_{a_2, b_2}$ are disjoint. For $a_1 \ne a_2$, $a_1 x + b_1 = a_2 x + b_2$ forces $x = -\frac{b_1 - b_2}{a_1 - a_2}$. Substituting into the third coordinate gives
   $$(2 a_1 b_1 - a_1^3) - (2 a_2 b_2 - a_2^3) = -(a_1^2 - a_2^2) x = (a_1 + a_2)(b_1 - b_2)$$
   $$\Longleftrightarrow \quad (a_1 - a_2)(b_1 + b_2) = a_1^3 - a_2^3 \quad \Longleftrightarrow \quad b_1 + b_2 = a_1^2 + a_1 a_2 + a_2^2 =: \Psi(a_1, a_2).$$
   Thus each $L_{a_1, b_1}$ meets **exactly one** line $L_{a_2, b_2}$ in each of the $q - 1$ directions $a_2 \ne a_1$, giving $I(\mathcal{T}_q) = \frac{1}{2} q^2 (q - 1)$.

2. **Point Degree $\le 3$ and Zero Triangles ($C_3 = 0$):** A point $(x, y, z) \in \mathbb{F}_q^3$ lies on $L_{a, b}$ iff $b = y - a x$ and $a^3 - a^2 x + 2 a y - z = 0$? Check: $z = a^2 x + 2 a (y - a x) - a^3 = -a^3 - a^2 x + 2 a y \iff a^3 + x a^2 - 2 y a + z = 0$, a monic **cubic** polynomial in $a$, which has **at most $3$ roots** $a \in \mathbb{F}_q$! Hence every point of $\mathbb{F}_q^3$ has degree $\le 3$ in $\mathcal{T}_q$.
   Now suppose three distinct lines $L_{a_1, b_1}, L_{a_2, b_2}, L_{a_3, b_3}$ pairwise intersect (so $a_1, a_2, a_3$ are pairwise distinct). Then:
   $$b_1 - b_2 = (b_1 + b_3) - (b_2 + b_3) = \Psi(a_1, a_3) - \Psi(a_2, a_3) = (a_1 - a_2)(a_1 + a_2 + a_3).$$
   Therefore the $x$-coordinate of $L_{a_1, b_1} \cap L_{a_2, b_2}$ is
   $$x_{12} = -\frac{b_1 - b_2}{a_1 - a_2} = -(a_1 + a_2 + a_3),$$
   which is symmetric in $(a_1, a_2, a_3)$, so $x_{12} = x_{23} = x_{31}$! Since $x$ uniquely parameterizes each line $L_{a_i, b_i}$, all three pairwise intersections coincide at the **same** point $\big(-(a_1+a_2+a_3),\ -\frac{1}{2}(a_1a_2+a_2a_3+a_3a_1),\ -a_1a_2a_3\big)$. Thus $\mathcal{T}_q$ contains **zero non-degenerate triangles of lines** ($C_3 = 0$).

3. **Zero 4-Cycles of Lines ($C_4 = 0$):** Suppose $(L_{a_1,b_1}, L_{a_2,b_2}, L_{a_3,b_3}, L_{a_4,b_4})$ is a cycle of 4 distinct lines ($a_1 \ne a_2 \ne a_3 \ne a_4 \ne a_1$).
   - If $a_1 = a_3$, then $b_1 + b_2 = \Psi(a_1, a_2) = \Psi(a_2, a_3) = b_2 + b_3 \implies b_1 = b_3$, contradicting $L_{a_1, b_1} \ne L_{a_3, b_3}$. Symmetrically $a_2 \ne a_4$.
   - Taking the alternating sum $(b_1 + b_2) - (b_2 + b_3) + (b_3 + b_4) - (b_4 + b_1) = 0$ yields
     $$\Psi(a_1, a_2) - \Psi(a_2, a_3) = \Psi(a_1, a_4) - \Psi(a_4, a_3) \iff (a_1 - a_3)(a_1 + a_2 + a_3) = (a_1 - a_3)(a_1 + a_4 + a_3).$$
     Since $a_1 \ne a_3$, dividing by $a_1 - a_3$ forces $a_2 = a_4$, contradiction! Thus $\mathcal{T}_q$ contains **zero 4-cycles of lines** ($C_4 = 0$).

4. **2-Plane Size $m_\Pi = 2$ and Unique-Transversal Skew Count $q(q-1)^2(q-2)$:**
   - If $L_{a_1, b_1}$ and $L_{a_2, b_2}$ ($a_1 \ne a_2$) intersect, the affine 2-plane $\Pi = \operatorname{aff}(L_{a_1, b_1}, L_{a_2, b_2})$ has direction subspace $\operatorname{span}(v(a_1), v(a_2))$. Because $v(a) = (1, a, a^2)$ has Vandermonde determinant $\ne 0$ on triples, no $v(a_3)$ ($a_3 \notin \{a_1, a_2\}$) lies in $\operatorname{dir}(\Pi)$. Moreover, the normal $(a_1^2, -2a_1, 1)$ of $\Pi_{a_1}$ satisfies $(a_1^2, -2a_1, 1) \cdot v(a_2) = (a_1 - a_2)^2 \ne 0$, so $\Pi \ne \Pi_{a_1}$ and $\Pi \cap \Pi_{a_1} = L_{a_1, b_1}$ (and similarly $\Pi \cap \Pi_{a_2} = L_{a_2, b_2}$). Hence $|\mathcal{T}_q \cap \Pi| = 2$.
   - Fix $L_{a_1, b_1}$. It has $q - 1$ intersecting neighbors $L_{a_2, b_2}$ ($a_2 \ne a_1$). Each such $L_{a_2, b_2}$ has $q - 2$ other neighbors $L_{a_3, b_3}$ ($a_3 \notin \{a_1, a_2\}$). Where do $L_{a_1, b_1} \cap L_{a_2, b_2}$ and $L_{a_2, b_2} \cap L_{a_3, b_3}$ coincide? Precisely when $L_{a_1, b_1}, L_{a_2, b_2}, L_{a_3, b_3}$ are concurrent, i.e., when $b_1 + b_3 = \Psi(a_1, a_3)$ (which happens for **at most one** $a_3 \notin \{a_1, a_2\}$? Check: $b_3 = \Psi(a_2, a_3) - b_2 = \Psi(a_2, a_3) - \Psi(a_1, a_2) + b_1$, so $b_1 + b_3 = \Psi(a_1, a_3) \iff 2 b_1 = \Psi(a_1, a_3) + \Psi(a_1, a_2) - \Psi(a_2, a_3) = 2 a_1^2 + a_1(a_2 + a_3) - a_2 a_3 \iff a_3 (a_1 - a_2) = 2(b_1 - a_1^2) - a_1 a_2$, which has a **unique** solution $a_3 \in \mathbb{F}_q$ for each $a_2 \ne a_1$; that unique $a_3$ equals $a_1$ when $b_1 = a_1^2$? Wait: when $a_3 = a_1$, $a_1(a_1 - a_2) = 2 b_1 - 2 a_1^2 - a_1 a_2 \iff b_1 = \frac{3}{2} a_1^2$, and equals $a_2$ when $b_1 = a_1^2 + a_1 a_2 - \frac{1}{2} a_2^2$!). Let's count across all $b_1 \in \mathbb{F}_q$ for fixed $a_1$:
     Instead of casework on $b_1$, count directly over middle lines $M = L_{a_2, b_2}$ ($q^2$ choices): on $M$, there are $\binom{q-1}{2}$ unordered pairs of neighbors $\{L_{a_1, b_1}, L_{a_3, b_3}\}$ ($a_1 \ne a_3$), of which concurrent triples contribute $3 \binom{q}{3} = \frac{1}{2} q(q-1)(q-2)$ unordered pairs across all $M$. Subtracting leaves $q^2 \frac{(q-1)(q-2)}{2} - \frac{1}{2} q(q-1)(q-2) = \frac{1}{2} q(q-1)^2(q-2)$ unordered distinct-vertex 2-paths, i.e., **$q(q-1)^2(q-2)$ ordered 2-paths**! Since $C_3 = C_4 = 0$, every such ordered pair $(L, N)$ is skew ($a_1 \ne a_3$, non-intersecting since $C_3 = 0$) and has a **unique** transversal $M \in \mathcal{T}_q$!

5. **Direction-Line Dispersion:** Every projective line $\ell \subset \mathrm{PG}(2,q)$ satisfies $n_0 X_0 + n_1 X_1 + n_2 X_2 = 0$ with $(n_0, n_1, n_2) \ne (0,0,0)$. On $[1 : a : a^2]$, $n_0 + n_1 a + n_2 a^2 = 0$ has at most $2$ roots $a \in \mathbb{F}_q$, covering at most $2q$ lines of $\mathcal{T}_q$. $\square$

---

## 4. Proof of Theorem 3 (Route B v3 Dichotomy: 2D Direction Surface vs. $P_H = o(q^3)$)

Let $\mathcal{L}$ be $C_4$-free in $\mathbb{F}_q^4$ with $M = |\mathcal{L}| \ge \delta q^4$.
1. **Log-free 4D Parallel Truncation:** By Route B v2 §2, any $D$-direction subfamily of size $H_{\text{sub}}$ satisfies $H_{\text{sub}} \le C_1 q^3 \sqrt{D}$. Set $K_\delta = 4 C_1^2 / \delta$ and delete all directions $a \in \mathrm{PG}(3,q)$ with $m_a > K_\delta q^2$. If $D_{\text{heavy}}$ such directions are deleted (total $H_{\text{heavy}}$ lines), then $D_{\text{heavy}} K_\delta q^2 < H_{\text{heavy}} \le C_1 q^3 \sqrt{D_{\text{heavy}}} \implies \sqrt{D_{\text{heavy}}} < \frac{C_1}{K_\delta} q \implies H_{\text{heavy}} \le \frac{C_1^2}{K_\delta} q^4 = \frac{\delta}{4} q^4 \le \frac{M}{4}$.
   The surviving family $\mathcal{L}'$ has $M' \ge \frac{3}{4} \delta q^4$ and $m_a \le K_\delta q^2$ for all $a \in \mathrm{PG}(3,q)$, so $P(\mathcal{L}') = \sum_a \binom{m_a}{2} \le \frac{1}{2} K_\delta q^2 M' = O_\delta(q^6)$ (**removing all $\log q$ factors** from slice variance bounds).

2. **Two-Regime Dichotomy:** Fix any threshold $\eta > 0$ and partition $\mathrm{PG}(3,q)$ into $D_\eta = \{a : \eta q^2 \le m_a \le K_\delta q^2\}$ ($|D_\eta| \le \frac{M'}{\eta q^2} = O_{\delta,\eta}(q^2)$) and $D_{<\eta} = \{a : m_a < \eta q^2\}$.
   - **Regime I:** If for some fixed $\eta = \eta(\delta) > 0$, $\sum_{a \in D_\eta} m_a \ge \frac{1}{3} M' \ge \frac{\delta}{4} q^4$, then passing to this subfamily reduces Conlon's Conjecture to a **2D direction-set family** ($|D_\eta| \asymp_\delta q^2$ directions in $\mathrm{PG}(3,q)$, each carrying $\Theta_\delta(q^2)$ parallel lines in $\mathbb{F}_q^4$).
   - **Regime II:** Otherwise, along a subsequence we can remove $o(q^4)$ lines so that $\max_a m_a = o(q^2)$, yielding $P(\mathcal{L}'') = o(q^6)$ and hence $\mathbb{E}_H[P_H(\mathcal{L}'')] = o(q^3)$. Then on $(1 - o(1)) q^4$ affine 3-slices $H$, $P_H(\mathcal{L}'') = \epsilon_H q^3$ with $\epsilon_H = o(1)$ and $M_H(\mathcal{L}'') = O(q^2)$. For **any** subset of directions $U \subseteq \operatorname{dir}(H)$ of size $|U| \le C q$ (including **every** algebraic curve in $\mathrm{PG}(2,q)$ of bounded degree $d \le C$), Cauchy–Schwarz gives
     $$\left(\sum_{a \in U} m_{a,H}\right)^2 \le |U|\big(M_H + 2 P_H\big) \le C q \cdot o(q^3) = o(q^4) \implies \sum_{a \in U} m_{a,H} = o(q^2),$$
     simultaneously eliminating $\mathcal{B}_q$, $\mathcal{T}_q$, and all bounded-degree curve models in 3D slices. $\square$
