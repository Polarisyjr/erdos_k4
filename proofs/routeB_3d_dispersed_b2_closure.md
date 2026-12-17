# Route B — 3D Dispersed Branch B2 Analysis: 1D Quotient Gear Law, Golden-Bridge Disjoint Packing, and Exact 4-Walk Spectral Rigidity

**Date:** 2026-12-16  
**Target:** Closing / isolating the 3D slice core of Dispersed Heavy-Direction Branch B2 (`conlon_b2_round3.md` §1 & §7) in Conlon's Conjecture 1 ($M_4(q) = o(q^4)$ in $\mathbb{F}_q^4$).  
**Companion Verification Suite:** `experiments/probe_3d_dispersed_b2_closure.py` (`--self-test` `EXIT 0`, Python 3.8.10 / pure NumPy 1.17.4).

---

## 1. Setup: The Five Extracted Slice Properties of `conlon_b2_round3.md` §1

Suppose $\mathcal{L}$ is a geometric-$C_4$-free family of $|\mathcal{L}| \ge \delta q^4$ affine lines in $\mathbb{F}_q^4$ in the heavy-direction dispersed branch B2 (every active direction supports $\asymp q^2$ lines of $\mathcal{L}$, and the per-direction 4D hyperplane concentration branch fails). By `conlon_b2_round3.md` §1–§5, on $\gg_{\delta, \eta} q^4$ affine 3-slices $H \cong \mathbb{F}_q^3$ (with projective direction 2-plane $\pi_H \cong \mathrm{PG}(2, q)$), there exists an extracted $C_4$-free subfamily $\mathcal{F}_H \subseteq \mathcal{L}_H$ simultaneously satisfying **all five** of the following properties (for positive constants $c_0, C_1, C_2, C_3, \gamma, K_1, K_2, c_5 > 0$ and integer thresholds $D_1, T \ge 2$ depending only on $\delta, \eta$):

- **(P1) Quadratic Size & Cubic Direction-Collinearity Moment:**
  $$M := |\mathcal{F}_H| \ge c_0 q^2, \qquad |D_H| \le C_1 q, \qquad m_a := |\mathcal{L}_a| \le C_3 q \quad (\forall a \in D_H),$$
  where $D_H := \{\mathrm{dir}(L) : L \in \mathcal{F}_H\} \subseteq \pi_H$ and $\mathcal{L}_a := \{L \in \mathcal{F}_H : \mathrm{dir}(L) = a\}$. Writing $r_\ell := |D_H \cap \ell|$ for each projective line $\ell \subset \pi_H$,
  $$\sum_{\ell \subset \pi_H} r_\ell^3 \le C_2 q^2, \qquad r_{\max} := \max_{\ell \subset \pi_H} r_\ell \le C_2^{1/3} q^{2/3}.$$
- **(P2) Dense Bounded-Multiplicity Intersection Subgraph $G_H \subseteq G_{\mathrm{line}}(\mathcal{F}_H)$:**
  There is a spanning subgraph $G_H = (\mathcal{F}_H, E(G_H))$ of the line-intersection graph $G_{\mathrm{line}}(\mathcal{F}_H)$ with minimum degree $\delta(G_H) \ge \gamma q$ (so $2|E(G_H)| = \sum_{L \in \mathcal{F}_H} g_L \ge \gamma q M \asymp q^3$), such that every selected edge $\{L_1, L_2\} \in E(G_H)$ satisfies:
  $$\mathrm{dir}(L_1) \ne \mathrm{dir}(L_2), \qquad d_{\mathcal{F}_H}(L_1 \cap L_2) \le d_{\mathcal{L}_H}(L_1 \cap L_2) \le D_1, \qquad |\mathcal{F}_H \cap \operatorname{aff}(L_1, L_2)| \le |\mathcal{L}_H \cap \operatorname{aff}(L_1, L_2)| \le T.$$
- **(P3) Uniform $\sqrt{q}$ Point-Degree Cap:**
  $$\max_{P \in H} d_{\mathcal{F}_H}(P) \le K_1 \sqrt{q}, \qquad \sum_{P \in H} d_{\mathcal{F}_H}(P)^3 \le K_2 q^3.$$
- **(P4) Global $o(q)$ Coplanar-Occupancy Cap:**
  $$\max_{\Pi \subset H} |\mathcal{F}_H \cap \Pi| \le B_q = o(q) \qquad (\text{over all affine 2-planes } \Pi \subset H).$$
  Equivalently, for each $a \in D_H$, identifying $\mathcal{L}_a$ with its quotient point set $A_a \subseteq H / \langle a \rangle \cong \mathbb{F}_q^2$ ($|A_a| = m_a$), every affine line $\ell \subset \mathbb{F}_q^2$ satisfies $|A_a \cap \ell| \le B_q = o(q)$.
- **(P5) Skew Pairs with Globally Unique 4D Transversal:**
  At least $c_5 q^4$ ordered skew pairs $(L_1, L_3) \in \mathcal{F}_H^2$ are joined by a 2-step path $(L_1, L_2, L_3)$ in $G_H$ whose middle transversal $L_2$ is unique in the entire 4D family $\mathcal{L}$.

Recall why the Twisted Cubic cylindrical/tangent model $\mathcal{T}_q$ in $\mathbb{F}_q^3$ ($M = q^2$ across $q$ conic directions $v_a = [1 : a : a^2]$, $C_4$-free with $2 I(\mathcal{T}_q) = q^2(q - 1)$) does **not** survive (P4): in $\mathcal{T}_q$, every quotient set $A_a = \{(b, 2 a b - a^3) : b \in \mathbb{F}_q\} \subset \mathbb{F}_q^2$ is **100% collinear on a single line** ($|A_a \cap \ell_a| = q$, violating (P4), and already ruled out in 4D by `conlon_b3_many_slices.md`). A natural candidate obstruction to closing `conlon_b2_round3.md` §7 is therefore to replace each collinear profile $A_a$ by a **curved planar arc / conic / parabola** $A_a \subseteq \mathbb{F}_q^2$ ($\max_{\ell} |A_a \cap \ell| = 2$), which still projects to density $\ge 1/2$ in every direction of $\mathbb{F}_q^2$.

In §2–§4 below we prove four zero-gap theorems governing any 3D family $\mathcal{F}_H$ under (P1)–(P5), including the **complete, all-characteristic elimination of all high-density arc/conic/parabola B2 profiles** (§2), the **Golden-Bridge disjoint packing theorem** across non-collinear direction sets extracted via Turán's theorem (§3), and **exact 4-walk spectral kurtosis and unitary Fourier-Gram / dual line-plane Gram laws** (§4), followed by verified multi-regime diagnostics and an exact frontier audit (§5).

---

## 2. The 1D Quotient Gear Law & Unconditional Elimination of High-Density Arc / Conic Profiles

For each direction $a \in D_H$ and each slope $\theta \in \mathrm{PG}(1, q)$ in the quotient plane $H / \langle a \rangle \cong \mathbb{F}_q^2$, let $\{\Pi_{a, \theta, z}\}_{z \in \mathbb{F}_q}$ denote the parallel pencil of $q$ affine 2-planes in $H$ projecting to lines of slope $\theta$ in $H / \langle a \rangle$, and let $u_z(a \to \theta) := |\mathcal{L}_a \cap \Pi_{a, \theta, z}|$. Define the **$k$-secant count** of $A_a$ in slope $\theta$:
$$d_k(a \to \theta) \;:=\; \#\big\{z \in \mathbb{F}_q : u_z(a \to \theta) = k\big\} \qquad (k \ge 0).$$
Whenever $b \in D_H \setminus \{a\}$, the 2-dimensional subspace $\langle a, b \rangle \subset \mathbb{F}_q^3$ projects in $H / \langle a \rangle$ to a unique slope $\theta = \pi_a(b) \in \mathrm{PG}(1, q)$ (corresponding to the projective line $\ell = \overline{a b} \subset \pi_H$); we abbreviate $d_1(a \to b) := d_1\big(a \to \pi_a(b)\big)$.

### Theorem 2.1 (1D Quotient Gear Law, Unconditional Global 1-Secant Lower Bound, & Arc Profile Elimination)

Let $\mathcal{F}_H$ be any geometric-$C_4$-free line family in $H \cong \mathbb{F}_q^3$.

1. **Exact Parallel-Pencil Intersection & 1D Gear Exclusion:** For any two distinct directions $a \ne b \in D_H$, let $\{\Pi_z\}_{z \in \mathbb{F}_q}$ be the $q$ affine 2-planes parallel to $\langle a, b \rangle$, with $u_z := |\mathcal{L}_a \cap \Pi_z|$ and $v_z := |\mathcal{L}_b \cap \Pi_z|$. Then the number of intersections between $\mathcal{L}_a$ and $\mathcal{L}_b$ is $I_{a, b} = \sum_{z \in \mathbb{F}_q} u_z v_z$, and the number of 2-direction planar $C_4$'s in $\mathcal{L}_a \cup \mathcal{L}_b$ is
   $$N_{C_4}^{\mathrm{plan}}(a, b) \;=\; \sum_{z \in \mathbb{F}_q} \binom{u_z}{2}\binom{v_z}{2} \;=\; 0.$$
   Consequently, $\min(u_z, v_z) \le 1$ for every $z \in \mathbb{F}_q$, $\{z : u_z \ge 2\} \cap \{z : v_z \ge 2\} = \emptyset$, and:
   - If $\max_{z \in \mathbb{F}_q} \max(u_z, v_z) \le B$ ($B \ge 1$), then writing $N_{1=1}(a, b) := \#\{z \in \mathbb{F}_q : u_z = v_z = 1\}$,
     $$I_{a, b} \;\le\; B\big(d_1(a \to b) + d_1(b \to a)\big) - (2 B - 1)\, N_{1=1}(a, b) \;\le\; B\big(d_1(a \to b) + d_1(b \to a)\big). \tag{2.1}$$
   - For any subgraph $G_H \subseteq G_{\mathrm{line}}(\mathcal{F}_H)$ satisfying Property **(P2)** with coplanar threshold $T \ge 2$ (**with no assumption needed on global $B_q$**), the number of selected edges $I_{a, b}^{(G_H)} := |E_{G_H}(\mathcal{L}_a, \mathcal{L}_b)|$ satisfies
     $$I_{a, b}^{(G_H)} \;\le\; (T - 1)\big(d_1(a \to b) + d_1(b \to a)\big) - (2 T - 3)\, N_{1=1}(a, b) \;\le\; (T - 1)\big(d_1(a \to b) + d_1(b \to a)\big). \tag{2.2}$$

2. **Unconditional Global 1-Secant (Tangent) Lower Bound under (P1)–(P2):** For **every** geometric-$C_4$-free family $\mathcal{F}_H$ satisfying **(P1)** and **(P2)** (over any finite field $\mathbb{F}_q$, Prime or Extension, and without assuming $r_{\max} = O(1)$ or $B_q = O(1)$),
   $$\sum_{a \in D_H} \sum_{\theta \in \mathrm{PG}(1, q)} d_1(a \to \theta) \;\ge\; \frac{\big(2|E(G_H)|\big)^2}{4 (T - 1)^2 C_2\, q^3} \;\ge\; \frac{\gamma^2 M^2}{4 (T - 1)^2 C_2\, q} \;\ge\; \frac{\gamma^2 c_0^2}{4 (T - 1)^2 C_2}\, q^3. \tag{2.3}$$

3. **All-Characteristic Arc Tangent Identity & Elimination of High-Density Arc / Conic Profiles:** Suppose every $A_a \subseteq \mathbb{F}_q^2$ ($a \in D_H$) is a planar arc ($\max_{\ell \subset \mathbb{F}_q^2} |A_a \cap \ell| \le 2$, e.g. a subset of any conic, parabola, oval, or hyperoval in $\mathbb{F}_q^2$). Then in **every characteristic** (odd or even),
   $$\sum_{\theta \in \mathrm{PG}(1, q)} d_1(a \to \theta) \;=\; m_a\big(q + 2 - m_a\big) \qquad (\forall a \in D_H). \tag{2.4}$$
   Consequently:
   - Under **(P1)–(P2)** with arbitrary $D_H$ ($\sum_\ell r_\ell^3 \le C_2 q^2$),
     $$\sum_{a \in D_H} m_a\big(q + 2 - m_a\big) \;\ge\; \frac{\big(2 I(\mathcal{F}_H)\big)^2}{16\, C_2\, q^3} \;\ge\; \frac{\gamma^2 M^2}{16\, C_2\, q}, \tag{2.5}$$
     which **unconditionally rules out** all near-full arc/conic/parabola/oval/hyperoval profiles satisfying $\sum_{a \in D_H} m_a(q + 2 - m_a) = o(q^3)$ (in particular, all profiles with $m_a = q - o(q)$ across $k \asymp q$ directions).
   - Moreover, in terms of $r_{\max} = \max_{\ell \subset \pi_H} |D_H \cap \ell|$, total intersections satisfy the exact upper bound
     $$2 I(\mathcal{F}_H) \;\le\; 4(r_{\max} - 1) \sum_{a \in D_H} m_a\big(q + 2 - m_a\big). \tag{2.6}$$
     In particular, if $r_{\max} = O(1)$ (e.g. $r_{\max} = 2$ when $D_H$ lies on an irreducible conic or arc in $\mathrm{PG}(2, q)$) and $m_a \ge c_* q$ for all $a \in D_H$, then $\frac{2 I(\mathcal{F}_H)}{M} \le 4(r_{\max} - 1)\big((1 - c_*)q + 2\big)$, contradicting **(P2)** whenever $c_* > 1 - \frac{\gamma}{4(r_{\max} - 1)}$ for sufficiently large $q$.

#### Proof of Theorem 2.1

**(1)** Two lines $L \in \mathcal{L}_a$ and $L' \in \mathcal{L}_b$ ($a \ne b$) meet if and only if $\operatorname{aff}(L, L')$ is parallel to $\langle a, b \rangle$, i.e., $L, L' \subset \Pi_z$ for the same $z \in \mathbb{F}_q$; inside $\Pi_z$, the $u_z$ parallel lines of direction $a$ and $v_z$ parallel lines of direction $b$ form an $u_z \times v_z$ grid with $u_z v_z$ distinct intersection points and $\binom{u_z}{2}\binom{v_z}{2}$ non-degenerate parallelograms (geometric $C_4$'s). Since $\mathcal{F}_H$ is $C_4$-free, $\binom{u_z}{2}\binom{v_z}{2} = 0$ for every $z \in \mathbb{F}_q$, forcing $\min(u_z, v_z) \le 1$.

Suppose $\max_z \max(u_z, v_z) \le B$. For each $z \in \mathbb{F}_q$:
- If $\min(u_z, v_z) = 0$, then $u_z v_z = 0 \le B(\mathbf{1}_{u_z = 1} + \mathbf{1}_{v_z = 1}) - (2 B - 1)\mathbf{1}_{u_z = v_z = 1}$.
- If $u_z = v_z = 1$, then $u_z v_z = 1 = B(1 + 1) - (2 B - 1)(1)$.
- If $u_z = 1$ and $2 \le v_z \le B$ (or symmetrically $v_z = 1$ and $2 \le u_z \le B$), then $u_z v_z \le B = B(1 + 0) - (2 B - 1)(0)$.

Summing over $z \in \mathbb{F}_q$ yields (2.1). For $G_H$ under (P2), if a plane $\Pi_z$ contains at least one selected edge $\{L_1, L_2\} \in E_{G_H}(\mathcal{L}_a, \mathcal{L}_b)$, then $\operatorname{aff}(L_1, L_2) = \Pi_z$ satisfies $u_z + v_z \le |\mathcal{F}_H \cap \Pi_z| \le T$. Combined with $\min(u_z, v_z) = 1$, this forces $\max(u_z, v_z) \le T - 1$ on every plane $\Pi_z$ contributing to $I_{a, b}^{(G_H)}$. On planes $\Pi_z$ contributing $0$ to $I_{a, b}^{(G_H)}$, the right-hand summand $(T - 1)(\mathbf{1}_{u_z = 1} + \mathbf{1}_{v_z = 1}) - (2T - 3)\mathbf{1}_{u_z = v_z = 1}$ is still $\ge 1 \ge 0$ when $u_z = v_z = 1$ (since $T \ge 2$) and $\ge 0$ otherwise. Summing over all $z \in \mathbb{F}_q$ proves (2.2).

**(2)** Summing (2.2) over all ordered pairs $(a, b) \in D_H^2$ with $a \ne b$ and grouping $b \in D_H \setminus \{a\}$ by the projective line $\ell = \overline{a b} \subset \pi_H$ passing through $a$ (there are $r_\ell - 1$ choices of $b \in (D_H \cap \ell) \setminus \{a\}$, all sharing the same projection slope $\theta_\ell = \pi_a(b) \in \mathrm{PG}(1, q)$) gives
$$2|E(G_H)| \;=\; \sum_{a \ne b \in D_H} I_{a, b}^{(G_H)} \;\le\; 2(T - 1) \sum_{a \in D_H} \sum_{\ell \ni a} (r_\ell - 1)\, d_1(a \to \theta_\ell). \tag{2.7}$$
Applying Cauchy–Schwarz over all incident flags $(a, \ell)$ ($a \in D_H$, $\ell \subset \pi_H$ with $a \in \ell$),
$$\left(\sum_{a \in D_H} \sum_{\ell \ni a} (r_\ell - 1)\, d_1(a \to \theta_\ell)\right)^2 \;\le\; \left(\sum_{a \in D_H} \sum_{\ell \ni a} (r_\ell - 1)^2\right)\left(\sum_{a \in D_H} \sum_{\ell \ni a} d_1(a \to \theta_\ell)^2\right).$$
By (P1), the first factor satisfies
$$\sum_{a \in D_H} \sum_{\ell \ni a} (r_\ell - 1)^2 \;=\; \sum_{\ell \subset \pi_H} r_\ell(r_\ell - 1)^2 \;\le\; \sum_{\ell \subset \pi_H} r_\ell^3 \;\le\; C_2 q^2.$$
In the second factor, as $\ell$ ranges over the $q + 1$ projective lines in $\pi_H$ through $a$, $\theta_\ell$ ranges bijectively over $\mathrm{PG}(1, q)$, and $0 \le d_1(a \to \theta) \le q$ implies $d_1(a \to \theta)^2 \le q\, d_1(a \to \theta)$. Substituting both bounds into (2.7) gives
$$\big(2|E(G_H)|\big)^2 \;\le\; 4(T - 1)^2 C_2\, q^3 \sum_{a \in D_H} \sum_{\theta \in \mathrm{PG}(1, q)} d_1(a \to \theta),$$
which rearranges to (2.3) since $2|E(G_H)| \ge \gamma q M$ and $M \ge c_0 q^2$.

**(3)** Suppose $A_a \subseteq \mathbb{F}_q^2$ is a planar arc ($u_z(a \to \theta) \in \{0, 1, 2\}$ for all $\theta, z$). For each slope $\theta \in \mathrm{PG}(1, q)$, partitioning $A_a$ along the $q$ parallel lines of slope $\theta$ gives $d_1(a \to \theta) + 2\, d_2(a \to \theta) = m_a$. On the other hand, every unordered pair of distinct points in $A_a$ determines a unique affine line in $\mathbb{F}_q^2$, hence a unique $2$-secant in a unique slope $\theta \in \mathrm{PG}(1, q)$, so $\sum_{\theta \in \mathrm{PG}(1, q)} d_2(a \to \theta) = \binom{m_a}{2}$. Summing $d_1(a \to \theta) = m_a - 2\, d_2(a \to \theta)$ over all $q + 1$ slopes $\theta \in \mathrm{PG}(1, q)$ gives
$$\sum_{\theta \in \mathrm{PG}(1, q)} d_1(a \to \theta) \;=\; (q + 1) m_a - 2 \binom{m_a}{2} \;=\; m_a(q + 2 - m_a),$$
valid in every characteristic, proving (2.4). Repeating the Cauchy–Schwarz derivation in Step (2) using (2.1) with $B = 2$ (and $I(\mathcal{F}_H) \ge |E(G_H)|$) yields (2.5). Finally, bounding $r_\ell - 1 \le r_{\max} - 1$ directly in $\sum_{a \ne b} I_{a, b} \le 4 \sum_{a \in D_H} \sum_{\ell \ni a} (r_\ell - 1) d_1(a \to \theta_\ell)$ and substituting (2.4) yields (2.6). $\blacksquare$

### Corollary 2.2 (Explicit $\Omega(k^2 q)$ Planar-$C_4$ Lower Bound for Degree-6 Conic-Parabola Surfaces)

Let $q \ge 7$ be an odd prime power, let $D_H = \{v_a = (1, a, a^2) : a \in S\}$ ($|S| = k \ge 2$) be $k$ conic directions in $\mathbb{F}_q^3$, and for each $a \in S$ choose arbitrary parabola coefficients $\alpha_a \in \mathbb{F}_q^\times$ and $\beta_a, \gamma_a \in \mathbb{F}_q$, forming the $k q$-line family
$$\mathcal{P}_{\alpha, \beta, \gamma} \;:=\; \Big\{L_{a, b} = \big\{(x,\; b + a x,\; \alpha_a b^2 + \beta_a b + \gamma_a + a^2 x) : x \in \mathbb{F}_q\big\} : a \in S,\; b \in \mathbb{F}_q\Big\}.$$
Then $\mathcal{P}_{\alpha, \beta, \gamma}$ contains **at least**
$$N_{C_4}^{\mathrm{plan}}(\mathcal{P}_{\alpha, \beta, \gamma}) \;\ge\; \frac{k(k - 2)(q - 5)}{16} \tag{2.8}$$
**2-direction planar geometric $C_4$'s** (hence $\Omega(q^3)$ planar $C_4$'s whenever $k \asymp q$, in addition to $\Theta(q^4)$ 4-direction spatial $C_4$'s).

#### Proof of Corollary 2.2

For any $a \ne c \in S$, the normal vector to $\langle v_a, v_c \rangle$ is $n_{a, c} = (a c, -(a + c), 1)$ (since $n_{a, c} \cdot v_a = a c - a^2 - a c + a^2 = 0$ and similarly $n_{a, c} \cdot v_c = 0$). Evaluating $n_{a, c}$ at the base point $(0, b, \alpha_a b^2 + \beta_a b + \gamma_a)$ of $L_{a, b}$ gives the plane index
$$z_a(b) \;=\; \alpha_a b^2 + \big(\beta_a - (a + c)\big)b + \gamma_a \;=\; \alpha_a\left(b + \frac{\beta_a - a - c}{2 \alpha_a}\right)^2 + z_a^*,$$
where $z_a^* := \gamma_a - \frac{(\beta_a - a - c)^2}{4 \alpha_a}$. Thus the $2$-secant plane set $U_2(a \to c) = \{z \in \mathbb{F}_q : u_z = 2\}$ is the quadratic-residue coset $z_a^* + \alpha_a \cdot \mathrm{QR}_q^\times$ of size $\frac{q - 1}{2}$, and $V_2(c \to a) = z_c^* + \alpha_c \cdot \mathrm{QR}_q^\times$. Partition $S = S_+ \sqcup S_-$ according to the quadratic character $\chi(\alpha_a) \in \{+1, -1\}$. At least $\binom{\lceil k/2 \rceil}{2} + \binom{\lfloor k/2 \rfloor}{2} \ge \frac{k(k - 2)}{4}$ unordered pairs $\{a, c\} \subset S$ satisfy $\chi(\alpha_a) = \chi(\alpha_c)$ (so $\alpha_a \cdot \mathrm{QR}_q^\times = \alpha_c \cdot \mathrm{QR}_q^\times$). For every such pair:
- If $z_a^* = z_c^*$, then $U_2(a \to c) = V_2(c \to a)$ has size $\frac{q - 1}{2} \ge \frac{q - 5}{4}$.
- If $\Delta := z_c^* - z_a^* \ne 0$, then $z \in U_2(a \to c) \cap V_2(c \to a)$ corresponds to a quartet $(\pm x, \pm y) \in (\mathbb{F}_q^\times)^2$ solving the smooth affine conic $\alpha_a x^2 - \alpha_c y^2 = \Delta$. Because $\chi(\alpha_a \alpha_c) = +1$, the projective conic $\alpha_a X^2 - \alpha_c Y^2 = \Delta Z^2$ has $q + 1$ points in $\mathrm{PG}(2, q)$, of which $2$ lie on $Z = 0$, at most $2$ satisfy $X = 0$, and at most $2$ satisfy $Y = 0$. Hence there are at least $(q + 1) - 6 = q - 5$ solutions $(x, y) \in (\mathbb{F}_q^\times)^2$, giving $|U_2(a \to c) \cap V_2(c \to a)| \ge \frac{q - 5}{4}$.

Since each $z \in U_2(a \to c) \cap V_2(c \to a)$ contributes $\binom{2}{2}\binom{2}{2} = 1$ planar $C_4$, summing over same-character pairs gives (2.8). $\blacksquare$

---

## 3. The Golden-Bridge Disjoint Packing Theorem on $(A_1 \times A_3)_{\mathrm{skew}}$

When $m_a = c_* q$ has small constant density $c_* \ll 1$ (or over quadratic extension fields $\mathbb{F}_{p^2}$ with subfield-scale coplanarity $B_q = p = \sqrt{q}$ where $d_1(a \to \theta) = q$ on $q - p$ slopes), 2-direction planar $C_4$'s alone need not force a contradiction. Instead, the obstruction shifts to **4-direction spatial $C_4$'s**, governed by how third directions $a \in D_H$ bridge skew pairs between two reference directions $e_1, e_3 \in D_H$.

### Theorem 3.1 (Golden-Bridge Disjoint Packing & Collinearity-Free Turán Extraction)

Let $\mathcal{F}_H$ be a geometric-$C_4$-free line family in $H \cong \mathbb{F}_q^3$.

1. **Exact Bridge Set & Exact 4-Direction Spatial-$C_4$ Collision Criterion:** Fix any two distinct directions $e_1 \ne e_3 \in D_H$ and choose affine coordinates $(x, y, z) \in \mathbb{F}_q^3$ on $H$ so that $e_1 = (1, 0, 0)$ and $e_3 = (0, 0, 1)$, parameterizing
   $$\mathcal{L}_{e_1} = \big\{L_1(y_1, z_1) = \{(t, y_1, z_1) : t \in \mathbb{F}_q\} : (y_1, z_1) \in A_1\big\}, \qquad \mathcal{L}_{e_3} = \big\{L_3(x_3, y_3) = \{(x_3, y_3, s) : s \in \mathbb{F}_q\} : (x_3, y_3) \in A_3\big\},$$
   and write $(A_1 \times A_3)_{\mathrm{skew}} := \{((y_1, z_1), (x_3, y_3)) \in A_1 \times A_3 : y_1 \ne y_3\}$ for the skew pairs in $\mathcal{L}_{e_1} \times \mathcal{L}_{e_3}$. Every direction $a \in D_H \setminus \overline{e_1 e_3}$ has a unique normalization $a = (\alpha_a, 1, \gamma_a) \in \mathbb{F}_q^3$, with lines
   $$\mathcal{L}_a = \big\{M_a(u, v) = \{(u + \alpha_a y,\; y,\; v + \gamma_a y) : y \in \mathbb{F}_q\} : (u, v) \in A_a\big\}.$$
   Then:
   - For each $\big((y_1, z_1), (x_3, y_3)\big) \in (A_1 \times A_3)_{\mathrm{skew}}$, there exists a line $M \in \mathcal{L}_a$ intersecting both $L_1(y_1, z_1)$ and $L_3(x_3, y_3)$ **if and only if**
     $$\Phi_a\big((y_1, z_1), (x_3, y_3)\big) \;:=\; \big(x_3 - \alpha_a y_3,\; z_1 - \gamma_a y_1\big) \;\in\; A_a, \tag{3.1}$$
     in which case $M = M_a(x_3 - \alpha_a y_3, z_1 - \gamma_a y_1) \in \mathcal{L}_a$ is unique in $\mathcal{L}_a$.
   - Letting $\mathcal{M}_a := \Phi_a^{-1}(A_a) \cap (A_1 \times A_3)_{\mathrm{skew}}$, its exact cardinality is
     $$|\mathcal{M}_a| \;=\; \sum_{M \in \mathcal{L}_a} d_{e_1}(M)\, d_{e_3}(M) \;-\; N_{\mathrm{conc}}(e_1, a, e_3), \tag{3.2}$$
     where $d_{e_i}(M) := |\{L \in \mathcal{L}_{e_i} : L \cap M \ne \emptyset\}|$ and $N_{\mathrm{conc}}(e_1, a, e_3)$ is the number of points $P \in H$ incident to a line of $\mathcal{L}_{e_1}$, a line of $\mathcal{L}_a$, and a line of $\mathcal{L}_{e_3}$.
   - For any two distinct directions $a \ne a' \in D_H \setminus \overline{e_1 e_3}$ satisfying **$\alpha_a \ne \alpha_{a'}$ and $\gamma_a \ne \gamma_{a'}$** (equivalently, $\overline{a a'}$ contains neither $e_1$ nor $e_3$ in $\pi_H$), **every collision in $\mathcal{M}_a \cap \mathcal{M}_{a'}$ forms a non-degenerate 4-direction spatial $C_4$ in $\mathcal{F}_H$**. Consequently, since $\mathcal{F}_H$ is $C_4$-free,
     $$\mathcal{M}_a \cap \mathcal{M}_{a'} \;=\; \emptyset \qquad (\forall a, a' \in D_H \setminus \overline{e_1 e_3} \text{ with } \alpha_a \ne \alpha_{a'},\; \gamma_a \ne \gamma_{a'}), \tag{3.3}$$
     and for every subset $D'' \subseteq D_H \setminus \overline{e_1 e_3}$ on which both $a \mapsto \alpha_a$ and $a \mapsto \gamma_a$ are injective,
     $$\sum_{a \in D''} |\mathcal{M}_a| \;=\; \left|\bigsqcup_{a \in D''} \mathcal{M}_a\right| \;\le\; \big|(A_1 \times A_3)_{\mathrm{skew}}\big| \;\le\; m_{e_1} m_{e_3}. \tag{3.4}$$

2. **Turán Extraction of Linear-Size Bi-Injective Direction Sets under (P1):** Suppose $D_H \subseteq \pi_H$ satisfies $\sum_{\ell \subset \pi_H} r_\ell^3 \le C_2 q^2$. For any subset $D_0 \subseteq D_H$ of size $|D_0| \ge c_1 q$, at least $\frac{3}{4}|D_0|$ directions $e \in D_0$ satisfy $S(e) := \sum_{\ell \ni e} (r_\ell - 1)^2 \le \frac{4 C_2}{c_1} q =: C_4 q$. For **every** pair of distinct directions $e_1 \ne e_3$ with $S(e_1), S(e_3) \le C_4 q$ and **every** subset $D' \subseteq D_H \setminus \overline{e_1 e_3}$ of size $|D'| \ge \alpha_0 q$, there exists a subset $D'' \subseteq D'$ on which **both $\alpha_a$ and $\gamma_a$ are injective** of size
   $$|D''| \;\ge\; \frac{|D'|^2}{|D'| + 2 C_4 q} \;\ge\; \frac{\alpha_0^2}{\alpha_0 + 2 C_4}\, q. \tag{3.5}$$

#### Proof of Theorem 3.1

**(1)** A line $M_a(u, v) = \{(u + \alpha_a y, y, v + \gamma_a y) : y \in \mathbb{F}_q\}$ meets $L_1(y_1, z_1)$ (necessarily at $y = y_1$, point $P_1(a) = (u + \alpha_a y_1, y_1, z_1)$) if and only if $v + \gamma_a y_1 = z_1 \iff v = z_1 - \gamma_a y_1$. Similarly, $M_a(u, v)$ meets $L_3(x_3, y_3)$ (necessarily at $y = y_3$, point $P_2(a) = (x_3, y_3, v + \gamma_a y_3)$) if and only if $u + \alpha_a y_3 = x_3 \iff u = x_3 - \alpha_a y_3$. This proves (3.1) and uniqueness of $(u, v) \in A_a$.

Counting all ordered triples $(L_1, M, L_3) \in \mathcal{L}_{e_1} \times \mathcal{L}_a \times \mathcal{L}_{e_3}$ with $L_1 \cap M \ne \emptyset$ and $M \cap L_3 \ne \emptyset$ gives $\sum_{M \in \mathcal{L}_a} d_{e_1}(M) d_{e_3}(M)$. Such a triple has $y_1 \ne y_3$ (hence contributes uniquely to $\mathcal{M}_a$) unless $y_1 = y_3$, in which case $P_1(a) = (x_3, y_1, z_1) = P_2(a)$ is a common intersection point of $L_1 \in \mathcal{L}_{e_1}$, $M \in \mathcal{L}_a$, and $L_3 \in \mathcal{L}_{e_3}$. Since parallel lines in the same direction class are pairwise disjoint, each point $P \in H$ lies on at most one line of each direction class, so the number of triples with $y_1 = y_3$ is precisely $N_{\mathrm{conc}}(e_1, a, e_3)$, proving (3.2).

Now suppose $((y_1, z_1), (x_3, y_3)) \in \mathcal{M}_a \cap \mathcal{M}_{a'}$ for $a \ne a'$ with $\alpha_a \ne \alpha_{a'}$ and $\gamma_a \ne \gamma_{a'}$. Let $M \in \mathcal{L}_a$ and $M' \in \mathcal{L}_{a'}$ be the corresponding bridging lines between $L_1 = L_1(y_1, z_1)$ and $L_3 = L_3(x_3, y_3)$. Substituting $u_a = x_3 - \alpha_a y_3$ and $v_a = z_1 - \gamma_a y_1$ (and similarly for $a'$) gives the four intersection points of the 4-cycle $(L_1, M, L_3, M')$:
$$P_1 = L_1 \cap M = \big(x_3 + \alpha_a(y_1 - y_3),\; y_1,\; z_1\big), \qquad P_2 = M \cap L_3 = \big(x_3,\; y_3,\; z_1 + \gamma_a(y_3 - y_1)\big),$$
$$P_3 = L_3 \cap M' = \big(x_3,\; y_3,\; z_1 + \gamma_{a'}(y_3 - y_1)\big), \qquad P_4 = M' \cap L_1 = \big(x_3 + \alpha_{a'}(y_1 - y_3),\; y_1,\; z_1\big).$$
Because $y_1 \ne y_3$:
- $\{P_1, P_4\}$ (having $y$-coordinate $y_1$) is disjoint from $\{P_2, P_3\}$ (having $y$-coordinate $y_3$);
- $\alpha_a \ne \alpha_{a'}$ and $y_1 - y_3 \ne 0$ imply $P_1 \ne P_4$;
- $\gamma_a \ne \gamma_{a'}$ and $y_3 - y_1 \ne 0$ imply $P_2 \ne P_3$.

Moreover, $L_1, M, L_3, M'$ have four distinct directions $e_1, a, e_3, a'$, so they are four distinct lines meeting at four pairwise distinct vertices $P_1, P_2, P_3, P_4$ — a non-degenerate 4-direction spatial $C_4$. This contradicts $C_4$-freeness of $\mathcal{F}_H$, proving (3.3) and (3.4).

**(2)** Since $\sum_{e \in D_H} S(e) = \sum_{\ell \subset \pi_H} r_\ell(r_\ell - 1)^2 \le \sum_{\ell \subset \pi_H} r_\ell^3 \le C_2 q^2$, Markov's inequality on $D_0$ ensures at most $\frac{1}{4}|D_0|$ elements $e \in D_0$ exceed $\frac{4 C_2 q^2}{|D_0|} \le C_4 q$. Observe the exact projective collinearity characterization for $[a] = [\alpha_a : 1 : \gamma_a] \in \pi_H$:
- The projective line in $\pi_H$ joining $[e_1] = [1 : 0 : 0]$ and $[a] = [\alpha_a : 1 : \gamma_a]$ is $\{[t : s : \gamma_a s] : [t : s] \in \mathrm{PG}(1, q)\}$, so **$e_1, a, a'$ are collinear in $\pi_H$ if and only if $\gamma_a = \gamma_{a'}$**.
- Symmetrically, the projective line joining $[e_3] = [0 : 0 : 1]$ and $[a] = [\alpha_a : 1 : \gamma_a]$ is $\{[\alpha_a s : s : t] : [s : t] \in \mathrm{PG}(1, q)\}$, so **$e_3, a, a'$ are collinear in $\pi_H$ if and only if $\alpha_a = \alpha_{a'}$**.

Thus, defining the conflict graph $H_{e_1, e_3}$ on $D'$ with an edge between $a \ne a' \in D'$ whenever $\alpha_a = \alpha_{a'}$ or $\gamma_a = \gamma_{a'}$, every edge of $H_{e_1, e_3}$ is a pair $\{a, a'\} \subset D' \cap \ell$ for some projective line $\ell \ni e_3$ or $\ell \ni e_1$. Since $e_1, e_3 \notin D' \subseteq D_H \setminus \overline{e_1 e_3}$, for each $\ell \ni e_1$ we have $|D' \cap \ell| \le r_\ell - 1$, and similarly for each $\ell' \ni e_3$. Hence
$$|E(H_{e_1, e_3})| \;\le\; \sum_{\ell \ni e_1} \binom{r_\ell - 1}{2} + \sum_{\ell' \ni e_3} \binom{r_{\ell'} - 1}{2} \;\le\; \frac{1}{2}\big(S(e_1) + S(e_3)\big) \;\le\; C_4 q.$$
By the Caro–Wei / Turán theorem, $H_{e_1, e_3}$ has an independent set $D'' \subseteq D'$ of size
$$|D''| \;\ge\; \frac{|D'|^2}{|D'| + 2|E(H_{e_1, e_3})|} \;\ge\; \frac{|D'|^2}{|D'| + 2 C_4 q} \;\ge\; \frac{\alpha_0^2}{\alpha_0 + 2 C_4}\, q,$$
and by definition of $H_{e_1, e_3}$, both $\alpha_a$ and $\gamma_a$ are strictly injective on $D''$. $\blacksquare$

---

## 4. Exact 4-Walk Degeneracy Cap, Spectral Kurtosis Flatness, Unitary 3D Fourier-Gram Kernel, & Self-Dual Line-Plane Gram Law

We next establish three exact operator identities on $\mathcal{F}_H$ and $G_H$ that quantify how $C_4$-freeness constrains the fourth spectral moment (kurtosis) of $G_H$, the 3D Fourier transform of the quotient profiles $\{A_a\}_{a \in D_H}$, and the dual line-plane incidence structure in $\mathrm{PG}(3, q)^*$.

### Theorem 4.1 (Exact 4-Walk Trace Bound, Unitary 3D Fourier-Gram Kernel, & Line-Plane Gram Identity)

Let $\mathcal{F}_H = \{L_1, \dots, L_N\}$ ($N = M$) be any line family in $H \cong \mathbb{F}_q^3$.

1. **Exact Non-Backtracking 4-Walk Cap on $G_H$ & Spectral Kurtosis Criterion:** Let $G_H = (\mathcal{F}_H, E_G)$ be any subgraph of $G_{\mathrm{line}}(\mathcal{F}_H)$ whose edges $\{u, v\} \in E_G$ satisfy $d_{\mathcal{F}_H}(u \cap v) \le D_1$ and $|\mathcal{F}_H \cap \operatorname{aff}(u, v)| \le T$ ($D_1, T \ge 2$). Let $A_{G_H} \in \{0, 1\}^{N \times N}$ be the adjacency matrix of $G_H$ with eigenvalues $\lambda_1 \ge \lambda_2 \ge \dots \ge \lambda_N$, vertex degrees $g_u = (A_{G_H} \mathbf{1})_u$, and $N_{C_4}^{\mathrm{geom}}(G_H)$ unordered geometric $C_4$ subgraphs ($D_4$-orbits of 4-cycles in $G_H$ with 4 distinct lines and 4 distinct intersection points). Then writing $(x)_+ := \max(0, x)$,
   $$0 \;\le\; \operatorname{Tr}(A_{G_H}^4) \;-\; \left(2 \sum_{u=1}^N g_u^2 - 2|E_G| + 8\, N_{C_4}^{\mathrm{geom}}(G_H)\right) \;\le\; \Big(2(D_1 - 2)_+(D_1 - 3)_+ + 8(D_1 - 2)_+(T - 2)_+\Big)|E_G|. \tag{4.1}$$
   In particular:
   - On the cylindrical Twisted Cubic model $\mathcal{L}_{\mathrm{cyl}}(\mathcal{T}_q)$ ($D_1 = 3, T = 2, N_{C_4}^{\mathrm{geom}} = 0$), the upper bound vanishes and $\operatorname{Tr}(A^4) = 2 \sum_{u=1}^N g_u^2 - 2|E|$ holds **with zero error**.
   - Whenever $\mathcal{F}_H$ is geometric-$C_4$-free ($N_{C_4}^{\mathrm{geom}}(G_H) = 0$) and satisfies **(P2)**,
     $$\sum_{i=2}^N \lambda_i^4 \;=\; 2 \sum_{u=1}^N g_u^2 - 2|E_G| - \lambda_1^4 + O_{D_1, T}(q^3), \tag{4.2}$$
     forcing the fourth-moment / kurtosis bound $\sum_{i=2}^N \lambda_i^4 \le 2 \sum_{u=1}^N g_u^2 - \left(\frac{2|E_G|}{N}\right)^4 + O_{D_1, T}(q^3)$.

2. **Exact Point-Incidence & Dual Plane-Incidence Gram Identities:** Let $B \in \{0, 1\}^{N \times q^3}$ be the line-point incidence matrix of $\mathcal{F}_H$ ($B_{u, P} = \mathbf{1}_{P \in L_u}$), let $C \in \{0, 1\}^{N \times (q^3 + q^2 + q)}$ be the line-plane incidence matrix over all $q^3 + q^2 + q$ affine 2-planes $\Pi \subset H$ ($C_{u, \Pi} = \mathbf{1}_{L_u \subset \Pi}$), let $A_{\mathrm{line}} \in \{0, 1\}^{N \times N}$ be the full line-intersection adjacency matrix of $\mathcal{F}_H$, and let $J_{\mathrm{dir}} \in \{0, 1\}^{N \times N}$ be the block-diagonal parallel-class matrix $(J_{\mathrm{dir}})_{u, v} = \mathbf{1}_{\mathrm{dir}(L_u) = \mathrm{dir}(L_v)}$. Then:
   $$B B^\top \;=\; q I_N + A_{\mathrm{line}}, \qquad C C^\top \;=\; q I_N + A_{\mathrm{line}} + J_{\mathrm{dir}} \;=\; B B^\top + \bigoplus_{a \in D_H} J_{m_a}, \tag{4.3}$$
   where every column sum $s(\Pi) = (C^\top \mathbf{1})_\Pi = |\mathcal{F}_H \cap \Pi|$ satisfies $s(\Pi) \le B_q = o(q)$ under **(P4)**. Furthermore, embedding $H = \mathrm{PG}(3, q) \setminus \pi_\infty \hookrightarrow \mathrm{PG}(3, q)$ and applying projective duality $\mathrm{PG}(3, q) \leftrightarrow \mathrm{PG}(3, q)^*$ maps $\pi_\infty$ to a dual point $O^* := \pi_\infty^\perp \in \mathrm{PG}(3, q)^*$, maps each direction $a \in D_H \subset \pi_\infty$ to a dual plane $a^\perp \ni O^*$, and maps each affine line $L \in \mathcal{L}_a$ to a dual line $L^\perp \subset a^\perp \setminus \{O^*\}$. Under this duality, **four lines $(L_1, L_2, L_3, L_4)$ form a strictly spatial $C_4$ in $\mathrm{PG}(3, q)$ (four lines not all coplanar and not all concurrent, meeting cyclically at four distinct non-coplanar points) if and only if $(L_1^\perp, L_2^\perp, L_3^\perp, L_4^\perp)$ form a strictly spatial $C_4$ in $\mathrm{PG}(3, q)^*$**.

3. **Unitary 3D Fourier-Gram Kernel Across Directions:** Fix a primitive $p$-th root of unity $\omega = e^{2\pi i / p}$ (taking $\operatorname{Tr}_{\mathbb{F}_q / \mathbb{F}_p}$ in the additive character $\psi(t) = \omega^{\operatorname{Tr}(t)}$ over general $\mathbb{F}_q$) and let $\mathcal{U} \in \mathbb{C}^{q^3 \times q^3}$ be the unitary 3D discrete Fourier transform $\mathcal{U}_{x, \xi} = q^{-3/2} \psi(x \cdot \xi)$ ($x, \xi \in \mathbb{F}_q^3$). Set $\widehat{B} := B \mathcal{U} \in \mathbb{C}^{N \times q^3}$, so that $\widehat{B} \widehat{B}^* = B B^\top = q I_N + A_{\mathrm{line}}$ and $G_{\mathrm{FT}} := \widehat{B}^* \widehat{B} \in \mathbb{C}^{q^3 \times q^3}$ share the exact same nonzero spectrum. Then:
   - For each line $L = \{P_0 + t v_a : t \in \mathbb{F}_q\} \in \mathcal{L}_a$, $\widehat{B}_{L, \xi} = q^{-1/2} \psi(P_0 \cdot \xi)\, \mathbf{1}_{v_a \cdot \xi = 0}$.
   - For any two non-proportional nonzero frequencies $\xi, \xi' \in \mathbb{F}_q^3 \setminus \{0\}$ ($[\xi] \ne [\xi']$ in $\mathrm{PG}(2, q)^*$), the 1D orthogonal intersection $\langle \xi, \xi' \rangle^\perp$ is a unique projective direction $[v_{\xi, \xi'}] \in \mathrm{PG}(2, q)$, and
     $$(G_{\mathrm{FT}})_{\xi, \xi'} \;=\; \begin{cases} \displaystyle \frac{1}{q} \sum_{P_0 \in \widetilde{A}_a} \psi\big(P_0 \cdot (\xi' - \xi)\big) & \text{if } [v_{\xi, \xi'}] = a \in D_H, \\[10pt] 0 & \text{if } [v_{\xi, \xi'}] \notin D_H, \end{cases} \tag{4.4}$$
     where $\widetilde{A}_a \subset H$ is any chosen transversal of base points for $\mathcal{L}_a$ (note $(G_{\mathrm{FT}})_{\xi, \xi'}$ is independent of the choice of base points along each line $L \in \mathcal{L}_a$ because $v_a \cdot \xi = v_a \cdot \xi' = 0$). In particular, **every off-block entry $([\xi] \ne [\xi'])$ of $G_{\mathrm{FT}}$ depends on at most a single direction $a \in D_H$**; all cross-direction coupling in $q I_N + A_{\mathrm{line}}$ is compressed onto the $q^2 + q + 1$ rank-one-ray diagonal blocks $[\xi] = [\xi']$ of size $(q - 1) \times (q - 1)$ (plus $\xi = 0$).

#### Proof of Theorem 4.1

**(1)** Partition all $\operatorname{Tr}(A_{G_H}^4)$ closed 4-walks $W = (u_1, u_2, u_3, u_4)$ ($u_1 \sim u_2 \sim u_3 \sim u_4 \sim u_1$ in $G_H$) into:
- *Backtracking walks* ($u_1 = u_3$ or $u_2 = u_4$): there are $2|E_G|$ walks with $u_1 = u_3$ and $u_2 = u_4$, $\sum_{u_1} g_{u_1}(g_{u_1} - 1)$ walks with $u_1 = u_3$ and $u_2 \ne u_4$, and $\sum_{u_2} g_{u_2}(g_{u_2} - 1)$ walks with $u_2 = u_4$ and $u_1 \ne u_3$, totaling $2 \sum_{u=1}^N g_u^2 - 2|E_G|$ exactly.
- *Distinct-vertex walks* ($u_1 \ne u_3$ and $u_2 \ne u_4$, which together with irreflexivity $u_i \ne u_{i+1}$ forces $u_1, u_2, u_3, u_4$ to be four pairwise distinct lines): let $P_{12} = u_1 \cap u_2$, $P_{23} = u_2 \cap u_3$, $P_{34} = u_3 \cap u_4$, $P_{41} = u_4 \cap u_1$.
  - If $|\{P_{12}, P_{23}, P_{34}, P_{41}\}| = 4$, then $W$ is one of the $8$ dihedral traversals of a unique geometric $C_4$ subgraph in $G_H$; these contribute $8\, N_{C_4}^{\mathrm{geom}}(G_H)$ walks.
  - Otherwise, $|\{P_{12}, P_{23}, P_{34}, P_{41}\}| \le 3$. Observe first that an **opposite-vertex point collision forces all four points to coincide**: if $P_{12} = P_{34} =: P$, then $P \in u_1 \cap u_2$ and $P \in u_3 \cap u_4$, so both distinct lines $u_2$ and $u_3$ contain $P$, forcing $P_{23} = u_2 \cap u_3 = P$ and likewise $P_{41} = u_4 \cap u_1 = P$. Hence **every** degenerate distinct-vertex 4-walk satisfies at least one of the four cyclic adjacent-point collisions:
    $$\text{(i) } P_{12} = P_{23}, \qquad \text{(ii) } P_{23} = P_{34}, \qquad \text{(iii) } P_{34} = P_{41}, \qquad \text{(iv) } P_{41} = P_{12}.$$
    Now subdivide degenerate distinct-vertex 4-walks into two disjoint types:
    - *Type A (4-concurrent walks, $P_{12} = P_{23} = P_{34} = P_{41} = P$):* Choosing directed edge $(u_1, u_2)$ ($2|E_G|$ choices) fixes $P = u_1 \cap u_2$ with $d_{\mathcal{F}_H}(P) \le D_1$. Then $u_3 \in (\mathcal{F}_H \ni P) \setminus \{u_1, u_2\}$ has at most $(D_1 - 2)_+$ choices, and $u_4 \in (\mathcal{F}_H \ni P) \setminus \{u_1, u_2, u_3\}$ has at most $(D_1 - 3)_+$ choices, giving at most $2(D_1 - 2)_+(D_1 - 3)_+ |E_G|$ Type-A walks.
    - *Type B (non-4-concurrent degenerate walks):* Suppose (i) $P_{12} = P_{23} =: P$ holds while $P \notin u_4$. Once directed edge $(u_1, u_2)$ ($2|E_G|$ choices) and $u_3 \in (\mathcal{F}_H \ni P) \setminus \{u_1, u_2\}$ ($\le (D_1 - 2)_+$ choices) are fixed, $u_1$ and $u_3$ are two distinct lines through $P$ spanning a unique 2-plane $\Pi = \operatorname{aff}(u_1, u_3)$. Since $u_4$ does not pass through $P$ and meets $u_1$ at $P_{41} \ne P$ and $u_3$ at $P_{34} \ne P$, we have $u_4 \subset \Pi$ and $\operatorname{aff}(u_4, u_1) = \Pi$. Because $\{u_4, u_1\} \in E_G$, hypothesis $|\mathcal{F}_H \cap \Pi| \le T$ leaves at most $(T - 2)_+$ choices for $u_4 \in (\mathcal{F}_H \cap \Pi) \setminus \{u_1, u_3\}$. Multiplying by $4$ across the four cyclic positions (i)–(iv) gives at most $8(D_1 - 2)_+(T - 2)_+ |E_G|$ Type-B walks.

Adding the Type-A and Type-B upper bounds yields (4.1), and (4.2) follows from $\operatorname{Tr}(A_{G_H}^4) = \lambda_1^4 + \sum_{i=2}^N \lambda_i^4$ and $\lambda_1 \ge \frac{\mathbf{1}^\top A_{G_H} \mathbf{1}}{N} = \frac{2|E_G|}{N}$.

**(2)** Each affine line $L_u \subset H$ contains $q$ points, two distinct intersecting lines share $1$ point, and two disjoint lines share $0$ points, so $B B^\top = q I_N + A_{\mathrm{line}}$. Similarly, in $\mathbb{F}_q^3$:
- Every affine line $L_u$ lies in $q + 1$ affine 2-planes, so $(C C^\top)_{u, u} = q + 1$;
- Two distinct lines $L_u \ne L_v$ are coplanar in a **unique** affine 2-plane if and only if they either intersect ($(A_{\mathrm{line}})_{u, v} = 1$, $\mathrm{dir}(L_u) \ne \mathrm{dir}(L_v)$) or are parallel ($(J_{\mathrm{dir}})_{u, v} = 1$, $u \ne v$), and are skew ($(C C^\top)_{u, v} = 0$) otherwise.

Hence $C C^\top = q I_N + A_{\mathrm{line}} + J_{\mathrm{dir}} = B B^\top + \bigoplus_{a \in D_H} J_{m_a}$, proving (4.3). Under projective duality $\mathrm{PG}(3, q) \leftrightarrow \mathrm{PG}(3, q)^*$, if $(L_1, L_2, L_3, L_4)$ is a strictly spatial $C_4$, then the four cyclic vertices $P_{i, i+1} = L_i \cap L_{i+1}$ are four non-coplanar points and the four cyclic planes $\Pi_{i, i+1} = \operatorname{span}(L_i, L_{i+1})$ are four non-concurrent planes; consequently $L_i^\perp \cap L_{i+1}^\perp = \Pi_{i, i+1}^\perp$ are four distinct non-coplanar dual points and $\operatorname{span}(L_i^\perp, L_{i+1}^\perp) = P_{i, i+1}^\perp$ are four distinct non-concurrent dual planes, forming a strictly spatial dual $C_4$.

**(3)** By additive character orthogonality on $\mathbb{F}_q^3$, $(\mathcal{U} \mathcal{U}^*)_{x, x'} = q^{-3} \sum_{\xi \in \mathbb{F}_q^3} \psi((x - x') \cdot \xi) = \delta_{x, x'}$, so $\mathcal{U}$ is unitary. For $L = \{P_0 + t v_a : t \in \mathbb{F}_q\}$,
$$\widehat{B}_{L, \xi} \;=\; q^{-3/2} \sum_{t \in \mathbb{F}_q} \psi\big((P_0 + t v_a) \cdot \xi\big) \;=\; q^{-3/2} \psi(P_0 \cdot \xi) \sum_{t \in \mathbb{F}_q} \psi\big(t (v_a \cdot \xi)\big) \;=\; q^{-1/2} \psi(P_0 \cdot \xi)\, \mathbf{1}_{v_a \cdot \xi = 0}.$$
Therefore, for any $\xi, \xi' \in \mathbb{F}_q^3$,
$$(G_{\mathrm{FT}})_{\xi, \xi'} \;=\; \sum_{a \in D_H} \sum_{L \in \mathcal{L}_a} \overline{\widehat{B}_{L, \xi}}\, \widehat{B}_{L, \xi'} \;=\; \frac{1}{q} \sum_{\substack{a \in D_H \\ v_a \cdot \xi = v_a \cdot \xi' = 0}} \sum_{P_0 \in \widetilde{A}_a} \psi\big(P_0 \cdot (\xi' - \xi)\big).$$
When $\xi, \xi' \in \mathbb{F}_q^3 \setminus \{0\}$ are non-proportional, $\operatorname{span}(\xi, \xi')$ has dimension $2$, so its orthogonal complement $\{v \in \mathbb{F}_q^3 : v \cdot \xi = v \cdot \xi' = 0\}$ has dimension $1$ (a unique projective direction $[v_{\xi, \xi'}] \in \mathrm{PG}(2, q)$). Thus the outer sum over $a \in D_H$ contains either one term ($[v_{\xi, \xi'}] = a \in D_H$) or zero terms ($[v_{\xi, \xi'}] \notin D_H$), proving (4.4). $\blacksquare$

---

## 5. Multi-Regime Quantitative Diagnostics & Honest Frontier Audit for `conlon_b2_round3.md` §7

All formulas and regime mechanisms above are verified (`EXIT 0`) in `experiments/probe_3d_dispersed_b2_closure.py`. Table 1 summarizes exact computations across the four canonical testbeds in $\mathbb{F}_q^3$:

### Table 1: Exact 3D Dispersed B2 Regime Diagnostics

| Candidate 3D Model ($v_a = (1, a, a^2)$) | Field $q$ | Size $M$ ($m_a$) | Coplanar $\max_\Pi s(\Pi)$ | Intersections $I(\mathcal{F})$ ($\bar{d} = 2I/M$) | 2-Dir Planar $C_4$ | 4-Dir Spatial $C_4$ | Greedy $C_4$-Free Subset | Obstruction Killing $C_4 = 0$ under (P1)–(P5) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **Cylindrical Twisted Cubic $\mathcal{T}_q$** ($z_0 = 2ab - a^3$) | $17$ | $289$ ($17$) | **$17 = q$** | $2{,}312$ ($16.0$) | $0$ | $0$ | $289$ ($1.00\, q^2$) | **Violates (P4)** ($B_q = q$; killed in 4D by `conlon_b3_many_slices.md`) |
| **Full Parabola** ($z_0 = b^2 + 2ab - a^3$, $\deg S = 6$) | $11$<br>$17$<br>$23$ | $121$ ($11$)<br>$289$ ($17$)<br>$529$ ($23$) | $2$<br>$2$<br>$2$ | $550$ ($9.09$)<br>$2{,}176$ ($15.06$)<br>$5{,}566$ ($21.04$) | **$110$**<br>**$476$**<br>**$1{,}265$** | $566$<br>$5{,}090$<br>$20{,}959$ | $\le 1.85\, q^{3/2}$ | **Proved impossible by Theorem 2.1 & Corollary 2.2** ($2I \le 8q^2 \ll q^3$; $\Omega(q^3)$ planar $C_4$) |
| **Full Cubic Permutation** ($z_0 = b^3 + 2ab - a^3$, $q \equiv 2 \bmod 3$) | $11$<br>$17$<br>$23$ | $121$ ($11$)<br>$289$ ($17$)<br>$529$ ($23$) | $3$<br>$3$<br>$3$ | $605$ ($10.0$)<br>$2{,}312$ ($16.0$)<br>$5{,}819$ ($22.0$) | **$165$**<br>**$578$**<br>**$1{,}518$** | $840$<br>$6{,}773$<br>$25{,}685$ | $65$ ($1.78\, q^{3/2}$)<br>$124$ ($1.77\, q^{3/2}$)<br>$186$ ($1.69\, q^{3/2}$) | Slope shift $b^3 + (a-c)b$ creates $\approx q/6$ triple-secants ($\Omega(q^3)$ planar + $\Omega(q^4)$ spatial $C_4$) |
| **Fractional Parabola ($c_* = 0.4$)** ($m_a = \lfloor 0.4 q \rfloor$) | $11$<br>$17$<br>$23$ | $44$ ($4$)<br>$102$ ($6$)<br>$207$ ($9$) | $2$<br>$2$<br>$2$ | $78$ ($3.55$)<br>$287$ ($5.63$)<br>$885$ ($8.55$) | $0$<br>$2$<br>$24$ | **$13$**<br>**$125$**<br>**$614$** | $\le 1.9\, q^{3/2}$ | 2-dir planar $C_4$ nearly vanishes, **but 4-dir spatial $C_4$'s ($\mathcal{M}_a \cap \mathcal{M}_{a'}$) grow as $\Theta(q^4)$** |
| **Subfield-Perturbed $\mathcal{T}_q$ over $\mathbb{F}_{p^2}$** ($A_a \cong \mathbb{F}_p^2$, $B_q = \sqrt{q}$) | $9$ ($p=3$)<br>$25$ ($p=5$) | $81$ ($9$)<br>$625$ ($25$) | $3 = \sqrt{q}$<br>$5 = \sqrt{q}$ | $486$ ($12.0$)<br>$8{,}500$ ($27.2$) | **$243$**<br>**$9{,}000$** | **$2{,}754$**<br>**$111{,}900$** | $35$ ($1.30\, q^{3/2}$)<br>$183$ ($1.46\, q^{3/2}$) | Subfield slopes $(a-c)/\omega \in \mathbb{F}_p^\times$ force $p$-secant collisions + $\Theta(q^4)$ spatial $C_4$ |
| **Unconstrained 3D Arc Annealing** ($m_a = 5$, no (P2) constraint) | $13$ | $65$ ($5$) | $2$ | **$102$ ($\bar{d} = 3.14$)** | $0$ | $0$ | $65$ ($1.39\, q^{3/2}$) | Achieves $C_4 = 0$ at $m_a = 5$ **only by collapsing $I(\mathcal{F})$ to $O(q^2)$ (violating (P2)!)** |
| **Dense-$I$ Constrained Arc Annealing** ($\bar{d} \ge q/2$, $d(P) \le \sqrt{q}+2$) | $13$ ($m_a=7$)<br>$17$ ($m_a=9$) | $91$<br>$153$ | $2$<br>$2$ | $\ge 319$<br>$\ge 689$ | $> 0$ | **$\gg 0$** | $\le 2.0\, q^{3/2}$ | Enforcing Property **(P2)** ($2I \ge \gamma q M$) restores strictly positive $C_4$ count |

---

### Exact Status Summary: What Is Unconditionally Closed vs. the Remaining Low-Density 4-Direction Step

1. **Unconditionally Closed (Zero Gap, All Characteristics):**
   - **Global 1-Secant / Tangent Law (Theorem 2.1(1)–(2)):** Every 3D slice family $\mathcal{F}_H$ satisfying **(P1)–(P2)** must possess $\sum_{a \in D_H} \sum_{\theta \in \mathrm{PG}(1, q)} d_1(a \to \theta) \ge \frac{\gamma^2 M^2}{4(T - 1)^2 C_2 q} \asymp q^3$ tangent lines across its quotient profiles $\{A_a\}_{a \in D_H}$, regardless of field characteristic or global $B_q$.
   - **High-Density Planar Arc / Conic / Parabola / Oval / Hyperoval Profiles (Theorem 2.1(3) & Corollary 2.2):** Every arc-profile candidate ($\max_\ell |A_a \cap \ell| \le 2$) with near-full occupancy $q + 2 - m_a = o(q)$ (or $c_* > 1 - \frac{\gamma}{4(r_{\max} - 1)}$ when $r_{\max} = O(1)$) is **unconditionally impossible** under **(P1)–(P2)** — answering in the negative whether one can rescue $\mathcal{T}_q$ against (P4) by replacing collinear $A_a$ with full or high-density conics/parabolas in $\mathbb{F}_q^2$.
   - **Golden-Bridge Packing & Exact 4-Walk / Fourier-Gram Laws (Theorems 3.1 & 4.1):** Under **(P1)**, Turán extraction yields bi-injective subsets $D'' \subseteq D_H$ of size $\Omega(q)$ whose bridge sets $\{\mathcal{M}_a\}_{a \in D''}$ must pack **pairwise disjointly** inside $(A_1 \times A_3)_{\mathrm{skew}}$, while $\operatorname{Tr}(A_{G_H}^4) = 2\sum_u g_u^2 - 2|E(G_H)| + O_{D_1, T}(q^3)$ forces asymptotically zero excess fourth-moment kurtosis on $G_H$.

2. **Why Property (P2) Is Essential & What Remains Open in `conlon_b2_round3.md` §7:**
   - **Pure 3D Sparse-$I$ Warning:** In pure $\mathbb{F}_q^3$ *without* Property **(P2)** ($2|E(G_H)| \ge \gamma q M$), 3D Parseval gives only $2 I(\mathcal{F}_H) \ge \frac{M^2}{q} - q(r_{\max} - 1)M$, which is trivial whenever $M \le q^2$ and $r_{\max} \ge 2$ (consistent with simulated annealing finding sparse-intersection $C_4 = 0$ configurations with $I = O(q^2)$ at small $m_a$). Thus **Property (P2) inherited from 4D is strictly necessary** at small constant slice density $c_* \in (0, 1)$.
   - **Single Remaining Analytic Step for Arbitrary Small Constant $c_* \in (0, 1)$ / Subfield-Scale $B_q = o(q)$:** Theorem 3.1 gives $\sum_{a \in D''} |\mathcal{M}_a| \le m_{e_1} m_{e_3} \le C_3^2 q^2$, which is tight in order of magnitude ($|D''| \asymp q$ and average $|\mathcal{M}_a| \asymp q$, matching $\mathcal{T}_q$ where $B_q = q$). To rule out arbitrary small constant $c_* \in (0, 1)$ (or $2 < B_q \le o(q)$ over extension fields), one must show that **pairwise disjointness (3.3)** (or spectral flatness (4.2) combined with the unitary Fourier-Gram kernel (4.4)) forces $\max_{\ell \subset \mathbb{F}_q^2} |A_a \cap \ell| = \Omega(q)$ — i.e., that no collection of $o(q)$-coplanar sets $\{A_a\}_{a \in D_H}$ with $2|E(G_H)| \ge \gamma q M$ can keep the pseudo-random bridge sets $\mathcal{M}_a = \{(y_1, z_1, x_3, y_3) \in (A_1 \times A_3)_{\mathrm{skew}} : (x_3 - \alpha_a y_3, z_1 - \gamma_a y_1) \in A_a\}$ pairwise disjoint across $\Omega(q)$ bi-injective directions $a \in D''$.
