# Self-Contained Rigorous Proof of the Möbius–Weil Embedding and $\mathrm{CL}(-a b) = O(q^{5/2})$ Bound for Odd Prime Powers

**Status Calibration:**
- **Theorem 1 & Corollaries 1.1–1.2 (First-Principles $K^4$ Proof of $\mathrm{CL}(-a b) < 2 q^{5/2} + 2 q^2$, $\iota^{2+2}(\mathcal{F}_{-a b}) < q^{11/2} + q^5$, $\iota^{\mathrm{pair}}(\mathcal{F}_{-a b}) < 2 q^{11/2} + 2 q^5$, and $M_4(\mathcal{F}_{-a b}) < 2 q^{15/4} + 2 q^{7/2}$ for all odd prime powers $q \ge 3$):** `【已证（待独立复核）】` (100% self-contained algebraic derivation from the $K^4$ line equations; zero reliance on external project drafts or indirect Heisenberg pullback conventions).
- **External Number-Theoretic Input (Mixed Polynomial Character Sum Bound):** `【已证·引用】` W. M. Schmidt (1976), *Equations over Finite Fields: An Elementary Approach*, Lecture Notes in Mathematics, vol. 536, Springer, Chapter II, Theorem 2G (p. 45); also R. Lidl & H. Niederreiter (1997), *Finite Fields*, 2nd ed., Cambridge University Press, Theorem 5.41.
- **Deterministic From-Scratch Computational Verification:** `【数值（独立脚本全量通过）】` [probe_cl_minus_ab_weil_embedding.py](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/probe_cl_minus_ab_weil_embedding.py) (`--self-test`, `EXIT 0` in `3.35s`; imports nothing from any prior script, verifying direct $K^4$ far-end graphs edge-by-edge across $q \in \{3, 5, 7, 9\}$ and all $q(q - 1)$ character sums across $q \in \{5, 7, 9, 11, 13, 17, 19, 23, 25, 27\}$).
- **Global Calibration Note:** Conlon's Conjecture 1 ($M_4(q) = o(q^4)$ for general line families in $\mathbb{F}_q^4$) remains **OPEN**. This standalone document rigorously closes the canonical bilinear contact slope-field host $\mathcal{F}_{-a b} \subset \mathcal{K}_q$ over every finite field of odd characteristic.

---

## §1. Definitions and Statement of Main Results

Let $K = \mathbb{F}_q$ be any finite field of **odd** prime power order $q = p^r \ge 3$ ($p \ge 3$ prime, $r \ge 1$).

### Definition 1.1 (The Canonical Bilinear Slope-Field Host $\mathcal{F}_{-a b}$)
For each parameter quadruple $(a, b, d, e) \in K^4$, define the affine line $L(a, b, d, e) \subset K^4$ by
$$L(a, b, d, e) \;:=\; \big\{(x,\; a x + b,\; -a b x + d,\; b x + e) \;:\; x \in K\big\},$$
and define the 4-parameter line family
$$\mathcal{F}_{-a b} \;:=\; \big\{L(a, b, d, e) \;:\; (a, b, d, e) \in K^4\big\}.$$
Evaluating $L(a, b, d, e)$ at $x = 0$ uniquely recovers $(b, d, e)$ from $(0, b, d, e)$, and evaluating at $x = 1$ uniquely recovers $a = (a + b) - b$. Thus $(a, b, d, e) \mapsto L(a, b, d, e)$ is injective, every $L \in \mathcal{F}_{-a b}$ is an affine line of cardinality $q$ in $K^4$, and $\lvert\mathcal{F}_{-a b}\rvert = q^4$.

*(Geometric context, not needed in the proof below: every line of $\mathcal{F}_{-a b}$ satisfies the contact differential form $\mathrm{d}z + y\,\mathrm{d}w - w\,\mathrm{d}y$ up to exact differentials — specifically, under $(a, b, c, d, e)$ with $c = -a b$, it is the canonical bilinear 4D slope-field cross-section of the 5D contact line complex $\mathcal{K}_q$.)*

### Definition 1.2 (Geometric $C_4$, Colored Intersection Extremals, and Basepoint Far-End Graphs)
1. **Geometric quadrilateral ($C_4$) and triangle ($C_3$):** A *geometric quadrilateral* (respectively, *geometric triangle*) in $\mathcal{F}_{-a b}$ consists of four pairwise distinct lines $L_1, L_2, L_3, L_4 \in \mathcal{F}_{-a b}$ and four pairwise distinct points $X_1, X_2, X_3, X_4 \in K^4$ with $X_i \in L_i \cap L_{i+1}$ for $i \in \mathbb{Z}_4$ (respectively, three pairwise distinct lines meeting pairwise at three pairwise distinct points). Note that concurrent stars through a single point are permitted and are not cycles.
2. **Uncolored and $(2+2)$-colored extremal quantities:**
   - $M_4(\mathcal{F}_{-a b}) := \max\big\{\lvert\mathcal{L}\rvert : \mathcal{L} \subseteq \mathcal{F}_{-a b} \text{ contains no geometric } C_4\big\}$.
   - For two disjoint subsets $\mathcal{R}, \mathcal{B} \subseteq \mathcal{F}_{-a b}$ ($\mathcal{R} \cap \mathcal{B} = \emptyset$), define the red-blue intersection count
     $$I_{RB}(\mathcal{R}, \mathcal{B}) \;:=\; \big\lvert\big\{(R, B) \in \mathcal{R} \times \mathcal{B} \;:\; R \cap B \ne \emptyset\big\}\big\rvert.$$
   - Call $(\mathcal{R}, \mathcal{B})$ **paired-free** (`RRBB = 0`) if $\mathcal{R} \sqcup \mathcal{B}$ contains no geometric $C_4$ whose cyclic line colors $(L_1, L_2, L_3, L_4)$ are $(R, R, B, B)$ up to cyclic shift, and **$(2+2)$-free** if $\mathcal{R} \sqcup \mathcal{B}$ contains no geometric $C_4$ having two lines in $\mathcal{R}$ and two lines in $\mathcal{B}$ (neither paired `RRBB` nor alternating `RBRB`). Define
     $$\iota^{2+2}\big(\mathcal{F}_{-a b}\big) \;:=\; \max_{\substack{\mathcal{R}, \mathcal{B} \subseteq \mathcal{F}_{-a b},\; \mathcal{R} \cap \mathcal{B} = \emptyset \\ (\mathcal{R}, \mathcal{B}) \text{ is } (2+2)\text{-free}}} I_{RB}(\mathcal{R}, \mathcal{B}), \qquad \iota^{\mathrm{pair}}\big(\mathcal{F}_{-a b}\big) \;:=\; \max_{\substack{\mathcal{R}, \mathcal{B} \subseteq \mathcal{F}_{-a b},\; \mathcal{R} \cap \mathcal{B} = \emptyset \\ (\mathcal{R}, \mathcal{B}) \text{ is paired-free}}} I_{RB}(\mathcal{R}, \mathcal{B}).$$
3. **Basepoint far-end intersection graph $G_{X_0}$ and average independence functional $\mathrm{CL}(-a b)$:**
   For each basepoint $X_0 \in K^4$, define the local 2-step flag set
   $$V_{X_0} \;:=\; \big\{(\ell, P, L) \;:\; \ell \in \mathcal{F}_{-a b},\; X_0 \in \ell,\; P \in \ell \setminus \{X_0\},\; L \in \mathcal{F}_{-a b} \setminus \{\ell\},\; P \in L\big\},$$
   and define the simple undirected graph $G_{X_0} = (V_{X_0}, E_{X_0})$ by declaring $(\ell_1, P_1, L_1) \sim (\ell_2, P_2, L_2)$ if and only if
   $$\ell_1 \ne \ell_2 \qquad \text{and} \qquad \big(L_1 \setminus \{P_1\}\big) \cap \big(L_2 \setminus \{P_2\}\big) \;\ne\; \emptyset.$$
   Writing $\alpha(G)$ for the independence number of a finite simple graph $G$, define the averaged local independence functional
   $$\mathrm{CL}(-a b) \;:=\; \frac{1}{q^4} \sum_{X_0 \in K^4} \alpha(G_{X_0}).$$

---

### Theorem 1 (Möbius–Weil Structure and Non-Asymptotic $O(q^{5/2})$ Bound on $\mathrm{CL}(-a b)$)
Let $K = \mathbb{F}_q$ be any finite field of odd prime power order $q = p^r \ge 3$.
1. **(Exact local dichotomy across $K^4$):**
   - For every basepoint $X_0 = (0, y_0, z_0, w_0) \in \{0\} \times K^3$ ($q^3$ basepoints), $G_{X_0}$ has **zero edges**: $E(G_{X_0}) = \emptyset$ and $\alpha(G_{X_0}) = \lvert V_{X_0}\rvert = q(q - 1)^2$.
   - For every basepoint $X_0 = (x_0, y_0, z_0, w_0)$ with $x_0 \in K^\times$ ($q^3(q - 1)$ basepoints), $G_{X_0}$ has $\frac{1}{2} q(q - 1)(q^2 - 5 q + 8)$ edges and decomposes into $q(q - 1)$ isolated vertices together with $q - 1$ pairwise isomorphic connected components (when $q \ge 7$; invariant fibers $V_j$ for all $q \ge 3$) indexed by $j \in K^\times$. Deleting a single $K_q$ clique $V_j^{(0)}$ from $V_j$ yields a graph $G_{X_0}[V_j \setminus V_j^{(0)}]$ that is **isomorphic** to the induced subgraph on $K \times (K^\times \setminus \{\pm 1\})$ of the $(q - 3)$-regular abelian Cayley graph
     $$\mathcal{G}_q \;:=\; \mathrm{Cay}\!\left(K \times K^\times,\; \Gamma_q\right), \qquad \Gamma_q \;:=\; \left\{\left(\frac{\mu - 1}{\mu + 1},\; \mu\right) \;:\; \mu \in K^\times \setminus \{+1, -1\}\right\}.$$
2. **(Weil spectral cap on $\mathcal{G}_q$):** For every odd prime power $q \ge 5$, every non-trivial eigenvalue $\lambda$ of $\mathcal{G}_q$ satisfies $\lvert\lambda\rvert \le 2\sqrt{q} + 1$, and
   $$\alpha(\mathcal{G}_q) \;\le\; \frac{(2\sqrt{q} + 1)\, q(q - 1)}{q + 2\sqrt{q} - 2} \;<\; 2 q^{3/2}.$$
   (At $q = 3$, $\mathrm{CL}(-a b) = \frac{28}{3}$ exactly.)
3. **(Unconditional non-asymptotic bounds for all odd prime powers $q \ge 3$):** For every odd prime power $q \ge 3$,
   $$\mathrm{CL}(-a b) \;<\; (q - 1)^2\left(2\sqrt{q} + 2 + \frac{1}{q}\right) \;<\; 2 q^{5/2} + 2 q^2.$$

### Corollary 1.1 (Power-Saving Bounds on $\iota^{2+2}(\mathcal{F}_{-a b})$ and $\iota^{\mathrm{pair}}(\mathcal{F}_{-a b})$)
For every odd prime power $q \ge 3$,
$$\iota^{2+2}\big(\mathcal{F}_{-a b}\big) \;<\; \frac{1}{2}\, q^4(q - 1)\left(2\sqrt{q} + 2 + \frac{1}{q}\right) \;<\; q^{11/2} + q^5,$$
$$\iota^{\mathrm{pair}}\big(\mathcal{F}_{-a b}\big) \;<\; q^4(q - 1)\left(2\sqrt{q} + 2 + \frac{1}{q}\right) \;<\; 2 q^{11/2} + 2 q^5.$$

### Corollary 1.2 (Uncolored Quadrilateral-Free Bound on $\mathcal{F}_{-a b}$)
For every odd prime power $q \ge 3$, every geometric-$C_4$-free sub-family $\mathcal{L} \subseteq \mathcal{F}_{-a b}$ satisfies
$$\lvert\mathcal{L}\rvert \;\le\; M_4\big(\mathcal{F}_{-a b}\big) \;<\; 2 q^{15/4} + 2 q^{7/2}.$$

---

## §2. First-Principles $K^4$ Incidence Geometry and Double-Counting Reduction

We begin by proving point regularity, unique pairwise intersection, triangle-freeness, and the basepoint double-counting reduction directly in $K^4$.

### Lemma 2.1 (Point $q$-Regularity, Moment Differences, and Zero Geometric Triangles)
Let $K = \mathbb{F}_q$ be any finite field (of arbitrary characteristic).
1. **Point $q$-regularity:** For every point $X_0 = (x_0, y_0, z_0, w_0) \in K^4$ and every $a \in K$, there is a unique line in $\mathcal{F}_{-a b}$ with first slope $a$ passing through $X_0$, given by
   $$b = y_0 - a x_0, \qquad d = z_0 + a b x_0, \qquad e = w_0 - b x_0.$$
   In particular, every point of $K^4$ lies on exactly $q$ lines of $\mathcal{F}_{-a b}$, and $\lvert V_{X_0}\rvert = q(q - 1)^2$.
2. **Pairwise intersection:** Two distinct lines $L(a, b, d, e), L(a', b', d', e') \in \mathcal{F}_{-a b}$ intersect in at most one point. If they intersect at a point $X \in K^4$ with first coordinate $x \in K$, then $a \ne a'$ and
   $$(a' - a,\; b' - b,\; e' - e) \;=\; (a' - a)\,(1,\; -x,\; x^2).$$
3. **Zero geometric triangles:** $\mathcal{F}_{-a b}$ contains no geometric triangle ($T(\mathcal{F}_{-a b}) = 0$).

#### Proof of Lemma 2.1
1. Since $L(a, b, d, e)$ has a unique point with first coordinate $x_0$, namely $(x_0, a x_0 + b, -a b x_0 + d, b x_0 + e)$, we have $X_0 \in L(a, b, d, e)$ if and only if $b = y_0 - a x_0$, $d = z_0 + a b x_0$, and $e = w_0 - b x_0$. Thus $(b, d, e)$ is uniquely determined by $(X_0, a)$. Counting choices in $V_{X_0}$ gives $q$ choices for $\ell \ni X_0$, $q - 1$ choices for $P \in \ell \setminus \{X_0\}$, and $q - 1$ choices for $L \ni P$ with $L \ne \ell$, so $\lvert V_{X_0}\rvert = q(q - 1)^2$.
2. Two distinct affine lines in $K^4$ share at most one point. If $L(a, b, d, e) \ne L(a', b', d', e')$ both contain $X = (x, y, z, w)$, then $a \ne a'$ by part (1) applied at $X$. Equating their second and fourth coordinates at $x$ yields $a x + b = a' x + b'$, i.e. $b' - b = -(a' - a)x$, and $b x + e = b' x + e'$, i.e. $e' - e = -(b' - b)x = (a' - a) x^2$.
3. Suppose for contradiction that three pairwise distinct lines $L_i = L(a_i, b_i, d_i, e_i) \in \mathcal{F}_{-a b}$ ($i = 1, 2, 3$) intersect at three pairwise distinct points $X_{12} \in L_1 \cap L_2$, $X_{23} \in L_2 \cap L_3$, and $X_{31} \in L_3 \cap L_1$, with first coordinates $x_{12}, x_{23}, x_{31} \in K$. Because $X_{12} \ne X_{31}$ both lie on $L_1$ and $L_1$ has only one point per first coordinate, $x_{12} \ne x_{31}$; similarly $x_{12} \ne x_{23}$ (both on $L_2$) and $x_{23} \ne x_{31}$ (both on $L_3$). Setting $\delta_1 := a_2 - a_1$, $\delta_2 := a_3 - a_2$, $\delta_3 := a_1 - a_3$ (each non-zero by part (2)) and summing part (2) cyclically gives
   $$\begin{pmatrix} 1 & 1 & 1 \\ -x_{12} & -x_{23} & -x_{31} \\ x_{12}^2 & x_{23}^2 & x_{31}^2 \end{pmatrix} \begin{pmatrix} \delta_1 \\ \delta_2 \\ \delta_3 \end{pmatrix} \;=\; \begin{pmatrix} (a_2 - a_1) + (a_3 - a_2) + (a_1 - a_3) \\ (b_2 - b_1) + (b_3 - b_2) + (b_1 - b_3) \\ (e_2 - e_1) + (e_3 - e_2) + (e_1 - e_3) \end{pmatrix} \;=\; \begin{pmatrix} 0 \\ 0 \\ 0 \end{pmatrix}.$$
   The Vandermonde matrix on the left has determinant $-(x_{23} - x_{12})(x_{31} - x_{12})(x_{31} - x_{23}) \ne 0$, forcing $\delta_1 = \delta_2 = \delta_3 = 0$, a contradiction. $\square$

---

### Lemma 2.2 (Non-Degeneracy of $G_{X_0}$ Edges and Basepoint Double Counting)
1. **Every edge of $G_{X_0}$ is a genuine geometric $C_4$:** For any $X_0 \in K^4$, if $(\ell_1, P_1, L_1) \sim (\ell_2, P_2, L_2)$ in $G_{X_0}$ with $X_3 \in (L_1 \setminus \{P_1\}) \cap (L_2 \setminus \{P_2\})$, then $(\ell_1, L_1, L_2, \ell_2)$ are four pairwise distinct lines in $\mathcal{F}_{-a b}$ and $(X_0, P_1, X_3, P_2)$ are four pairwise distinct points in $K^4$ satisfying $X_0 \in \ell_2 \cap \ell_1$, $P_1 \in \ell_1 \cap L_1$, $X_3 \in L_1 \cap L_2$, and $P_2 \in L_2 \cap \ell_2$.
2. **Colored double-counting inequalities:** For every odd or even $q \ge 2$,
   $$\iota^{2+2}\big(\mathcal{F}_{-a b}\big) \;\le\; \frac{q^4}{2(q - 1)}\,\mathrm{CL}(-a b), \qquad \iota^{\mathrm{pair}}\big(\mathcal{F}_{-a b}\big) \;\le\; \frac{q^4}{q - 1}\,\mathrm{CL}(-a b).$$
3. **Uncolored reduction:** Every geometric-$C_4$-free subset $\mathcal{L} \subseteq \mathcal{F}_{-a b}$ satisfies
   $$\lvert\mathcal{L}\rvert \;\le\; 2 q \sqrt{\iota^{2+2}\big(\mathcal{F}_{-a b}\big)} + q^3.$$

#### Proof of Lemma 2.2
1. Let $(\ell_1, P_1, L_1) \sim (\ell_2, P_2, L_2)$ in $G_{X_0}$ with $X_3 \in (L_1 \setminus \{P_1\}) \cap (L_2 \setminus \{P_2\})$. We check all non-degeneracy conditions explicitly:
   - $P_1 \ne P_2$: If $P_1 = P_2$, then $\ell_1$ and $\ell_2$ both contain the two distinct points $X_0$ and $P_1 \in \ell_1 \setminus \{X_0\}$, forcing $\ell_1 = \ell_2$ and contradicting $\ell_1 \ne \ell_2$.
   - $L_1 \ne L_2$: Suppose $L_1 = L_2$. By definition of $V_{X_0}$, $L_1 \ne \ell_1$ and $L_1 = L_2 \ne \ell_2$, while $\ell_1 \ne \ell_2$. Moreover, $X_0 \in \ell_1 \cap \ell_2$, $P_1 \in \ell_1 \cap L_1$, and $P_2 \in \ell_2 \cap L_1$ are pairwise distinct ($P_1 \ne X_0$, $P_2 \ne X_0$, $P_1 \ne P_2$). Thus $(\ell_1, L_1, \ell_2)$ would form a geometric triangle in $\mathcal{F}_{-a b}$, contradicting Lemma 2.1(3). Hence $L_1 \ne L_2$.
   - *Distinctness of the four points $(X_0, P_1, X_3, P_2)$:* We have $P_1 \ne X_0$, $P_2 \ne X_0$, $P_1 \ne P_2$, and $X_3 \notin \{P_1, P_2\}$ by assumption. If $X_3 = X_0$, then $L_1$ and $\ell_1$ would both contain the distinct points $X_0$ and $P_1$, forcing $L_1 = \ell_1$, contradiction. Thus $X_0, P_1, X_3, P_2$ are pairwise distinct.
   - *Distinctness of the four lines $(\ell_1, L_1, L_2, \ell_2)$:* We already have $\ell_1 \ne \ell_2$, $L_1 \ne L_2$, $L_1 \ne \ell_1$, and $L_2 \ne \ell_2$. If $L_1 = \ell_2$, then $P_1 \in \ell_1 \cap L_1 = \ell_1 \cap \ell_2 = \{X_0\}$ (since $\ell_1 \ne \ell_2$), contradicting $P_1 \ne X_0$. Symmetrically $L_2 \ne \ell_1$. Hence $(\ell_1, L_1, L_2, \ell_2)$ is a genuine geometric $C_4$ with vertices $(X_0, P_1, X_3, P_2)$.
2. Let $\mathcal{R}, \mathcal{B} \subseteq \mathcal{F}_{-a b}$ be disjoint. For each $X_0 \in K^4$, define two disjoint subsets of $V_{X_0}$:
   $$U_{X_0}^{(R B)} \;:=\; \big\{(\ell, P, L) \in V_{X_0} : \ell \in \mathcal{R},\; L \in \mathcal{B}\big\}, \qquad U_{X_0}^{(B R)} \;:=\; \big\{(\ell, P, L) \in V_{X_0} : \ell \in \mathcal{B},\; L \in \mathcal{R}\big\},$$
   and put $U_{X_0} := U_{X_0}^{(R B)} \sqcup U_{X_0}^{(B R)}$. Each intersecting pair $(R, B) \in \mathcal{R} \times \mathcal{B}$ meets at a unique point $P \in R \cap B$ (Lemma 2.1(2), since $R \ne B$). Choosing any of the $q - 1$ points $X_0 \in R \setminus \{P\}$ produces a unique triple $(R, P, B) \in U_{X_0}^{(R B)}$ (since $R$ is the unique line through $X_0$ and $P$); conversely, every $(\ell, P, L) \in U_{X_0}^{(R B)}$ uniquely determines the intersecting pair $(\ell, L) \in \mathcal{R} \times \mathcal{B}$ and basepoint $X_0 \in \ell \setminus \{P\}$. Symmetrically, choosing $X_0 \in B \setminus \{P\}$ bijects onto $\bigsqcup_{X_0} U_{X_0}^{(B R)}$. Hence
   $$\sum_{X_0 \in K^4} \big\lvert U_{X_0}^{(R B)}\big\rvert \;=\; (q - 1)\, I_{RB}(\mathcal{R}, \mathcal{B}), \qquad \sum_{X_0 \in K^4} \lvert U_{X_0}\rvert \;=\; 2(q - 1)\, I_{RB}(\mathcal{R}, \mathcal{B}).$$
   By part (1), an edge in $G_{X_0}$ between two vertices of $U_{X_0}^{(R B)}$ gives a geometric $C_4$ $(\ell_1, L_1, L_2, \ell_2)$ with cyclic colors $(R, B, B, R)$ (`RRBB`); an edge between two vertices of $U_{X_0}^{(B R)}$ gives colors $(B, R, R, B)$ (`RRBB`); and an edge between $U_{X_0}^{(R B)}$ and $U_{X_0}^{(B R)}$ gives colors $(R, B, R, B)$ (`RBRB`). Therefore:
   - if $(\mathcal{R}, \mathcal{B})$ is paired-free, $U_{X_0}^{(R B)}$ is independent in $G_{X_0}$ for every $X_0 \in K^4$, giving $(q - 1) I_{RB} \le \sum_{X_0} \alpha(G_{X_0}) = q^4\, \mathrm{CL}(-a b)$;
   - if $(\mathcal{R}, \mathcal{B})$ is $(2+2)$-free, $U_{X_0}$ is independent in $G_{X_0}$ for every $X_0 \in K^4$, giving $2(q - 1) I_{RB} \le \sum_{X_0} \alpha(G_{X_0}) = q^4\, \mathrm{CL}(-a b)$.
3. Let $\mathcal{L} \subseteq \mathcal{F}_{-a b}$ be geometric-$C_4$-free of size $M := \lvert\mathcal{L}\rvert$, and let $d_{\mathcal{L}}(X) := \lvert\{L \in \mathcal{L} : X \in L\}\rvert$. By Lemma 2.1(2), the number of unordered intersecting pairs $\{L, L'\} \subseteq \mathcal{L}$ is $I(\mathcal{L}) = \sum_{X \in K^4} \binom{d_{\mathcal{L}}(X)}{2}$. Coloring each line of $\mathcal{L}$ independently Red or Blue with probability $1/2$ yields a disjoint $(2+2)$-free pair $(\mathcal{R}, \mathcal{B})$ (since $\mathcal{L}$ has no geometric $C_4$ at all) with $\mathbb{E}[I_{RB}(\mathcal{R}, \mathcal{B})] = \frac{1}{2} I(\mathcal{L})$, so $\iota^{2+2}(\mathcal{F}_{-a b}) \ge \frac{1}{2} I(\mathcal{L})$. Since $\sum_{X \in K^4} d_{\mathcal{L}}(X) = q M$, Cauchy–Schwarz over $\lvert K^4\rvert = q^4$ gives $\sum_{X \in K^4} d_{\mathcal{L}}(X)^2 \ge (q M)^2 / q^4 = M^2 / q^2$, whence
   $$\iota^{2+2}\big(\mathcal{F}_{-a b}\big) \;\ge\; \frac{1}{4} \sum_{X \in K^4} d_{\mathcal{L}}(X)\big(d_{\mathcal{L}}(X) - 1\big) \;\ge\; \frac{M^2}{4 q^2} - \frac{q M}{4}.$$
   Multiplying by $4 q^2$ and completing the square yields $\big(M - \frac{1}{2} q^3\big)^2 \le 4 q^2\, \iota^{2+2}(\mathcal{F}_{-a b}) + \frac{1}{4} q^6$. Taking square roots and applying $\sqrt{u + v} \le \sqrt{u} + \sqrt{v}$ gives $M \le 2 q \sqrt{\iota^{2+2}(\mathcal{F}_{-a b})} + q^3$. $\square$

---

## §3. Direct $K^4$ Edge Equations of $G_{X_0}$ and Exact Möbius Fiber Structure

Fix an arbitrary basepoint $X_0 = (x_0, y_0, z_0, w_0) \in K^4$. We first write down an explicit bijection $K^\times \times K^\times \times K \xrightarrow{\sim} V_{X_0}$ directly from the $K^4$ line equations, in which $(y_0, z_0, w_0)$ cancel completely from the adjacency system.

### Coordinate Parameterization of $V_{X_0}$ and System `(E1)–(E3)`
1. **First line $\ell(s) \ni X_0$:** By Lemma 2.1(1), every $\ell \in \mathcal{F}_{-a b}$ through $X_0$ is uniquely labeled by its first slope $s \in K$, with parameters
   $$b_s = y_0 - s x_0, \qquad d_s = z_0 + s b_s x_0, \qquad e_s = w_0 - b_s x_0.$$
2. **Intermediate point $P(u, s) \in \ell(s) \setminus \{X_0\}$:** Every point on $\ell(s) \setminus \{X_0\}$ has first coordinate $x_P = x_0 + u$ for a unique $u \in K^\times$, with $K^4$ coordinates
   $$P(u, s) \;=\; \big(x_0 + u,\;\; y_0 + s u,\;\; z_0 - y_0 s u + x_0 s^2 u,\;\; w_0 + y_0 u - x_0 s u\big).$$
3. **Far line $L(u, r, s) \in \mathcal{F}_{-a b} \setminus \{\ell(s)\}$ through $P(u, s)$:** By Lemma 2.1(1) applied at $P(u, s)$, every line $L \in \mathcal{F}_{-a b} \setminus \{\ell(s)\}$ through $P(u, s)$ is uniquely determined by its first slope $m \in K \setminus \{s\}$. Set
   $$r \;:=\; (s - m) u \;\in\; K^\times \qquad \Longleftrightarrow \qquad m \;=\; s - \frac{r}{u} \;\in\; K \setminus \{s\}.$$
   Thus $(u, r, s) \mapsto v(u, r, s) := (\ell(s), P(u, s), L(u, r, s))$ is a bijection from $K^\times \times K^\times \times K$ onto $V_{X_0}$.
   Since $L(u, r, s)$ has slope quadruple $(m, B_v, -m B_v, B_v)$ passing through $P(u, s)$ at $x = x_0 + u$, its second parameter is
   $$B_v \;=\; y_P - m(x_0 + u) \;=\; y_0 + s u - m x_0 - m u \;=\; y_0 - m x_0 + r.$$
   Evaluating $L(u, r, s)$ at any first coordinate $x = x_0 + t = (x_0 + u) + (t - u)$ ($t \in K$) gives
   $$\begin{aligned}
   y_v(t) &\;=\; (y_0 + s u) + m(t - u) \;=\; y_0 + m t + r, \\
   w_v(t) &\;=\; (w_0 + y_0 u - x_0 s u) + (y_0 - m x_0 + r)(t - u) \;=\; w_0 + y_0 t - x_0(m t + r) + r(t - u), \\
   z_v(t) &\;=\; (z_0 - y_0 s u + x_0 s^2 u) - m(y_0 - m x_0 + r)(t - u) \;=\; z_0 - y_0(m t + r) + x_0\big[s^2 u + m^2(t - u)\big] - m r(t - u).
   \end{aligned}$$

Because $P(u, s)$ is the unique point of $L(u, r, s)$ at $t = u$, two vertices $(u, r, s)$ and $(u', r', s')$ are adjacent in $G_{X_0}$ if and only if **$s \ne s'$** and there exists **$t \in K \setminus \{u, u'\}$** such that $(y_v(t), w_v(t), z_v(t)) = (y_{v'}(t), w_{v'}(t), z_{v'}(t))$. Equating $y_v(t) = y_{v'}(t)$, then substituting into $w_v(t) = w_{v'}(t)$ and $z_v(t) = z_{v'}(t)$, cancels $(y_0, z_0, w_0)$ identically and yields the exact necessary and sufficient system (where $m = s - r/u$ and $m' = s' - r'/u'$):
$$\begin{aligned}
\text{(E1)} &\qquad m t + r \;=\; m' t + r', \\
\text{(E2)} &\qquad r(t - u) \;=\; r'(t - u'), \\
\text{(E3)} &\qquad x_0\big[s^2 u + m^2(t - u)\big] - m r(t - u) \;=\; x_0\big[s'^2 u' + m'^2(t - u')\big] - m' r'(t - u').
\end{aligned}$$

---

### Proposition 3.1 (The Hyperplane $\{x_0 = 0\}$ Has Zero Edges)
For every $X_0 = (0, y_0, z_0, w_0) \in \{0\} \times K^3$ (in any characteristic), $E(G_{X_0}) = \emptyset$ and $\alpha(G_{X_0}) = q(q - 1)^2$.

#### Proof of Proposition 3.1
Suppose $(u, r, s) \sim (u', r', s')$ in $G_{X_0}$ via some $t \in K \setminus \{u, u'\}$. Let $W := r(t - u) = r'(t - u')$ by `(E2)`. Since $r \in K^\times$ and $t \ne u$, we have $W \ne 0$. Because $x_0 = 0$, `(E3)` reduces to $-m W = -m' W$, so dividing by $-W \ne 0$ gives $m = m'$. Substituting $m = m'$ into `(E1)` gives $r = r'$; substituting $r = r' \ne 0$ into `(E2)` gives $u = u'$. Hence $s = m + r/u = m' + r'/u' = s'$, contradicting $s \ne s'$. Thus $E(G_{X_0}) = \emptyset$. $\square$

---

### Proposition 3.2 (Exact Component and Möbius Edge Structure for $x_0 \in K^\times$)
Assume $q = p^r \ge 3$ is odd and fix $X_0 = (x_0, y_0, z_0, w_0) \in K^4$ with $x_0 \in K^\times$. Put $\kappa := x_0^{-1} \in K^\times$, define the invariant $J : K^\times \times K^\times \to K$ by
$$J(u, r) \;:=\; r\left(\frac{1}{u} + \kappa\right) \;=\; r\left(\frac{1}{u} + \frac{1}{x_0}\right),$$
and partition $V_{X_0} = \bigsqcup_{j \in K} V_j$ into the level sets $V_j := \{(u, r, s) \in V_{X_0} : J(u, r) = j\}$. Then:
1. **No cross-level edges and isolated $V_0$:** Every edge of $G_{X_0}$ connects two vertices with the same invariant $J(u, r) = J(u', r')$. For $j = 0$, $V_0 = \{(-x_0, r, s) : r \in K^\times,\, s \in K\}$ consists of $q(q - 1)$ isolated vertices ($E(G_{X_0}[V_0]) = \emptyset$).
2. **Möbius coordinates on $V_j$ ($j \in K^\times$):** For each $j \in K^\times$, $J(u, r) = j$ requires $u \in K^\times \setminus \{-x_0\}$ and uniquely determines $r = \frac{j u x_0}{x_0 + u} \in K^\times$. The Möbius transform
   $$z(u) \;:=\; \frac{2}{\kappa u} + 1 \;=\; \frac{2 x_0}{u} + 1$$
   maps $u \in K^\times \setminus \{-x_0\}$ bijectively onto $z \in K \setminus \{+1, -1\}$, with inverse formulas
   $$u \;=\; \frac{2}{\kappa(z - 1)}, \qquad r \;=\; \frac{2 j}{\kappa(z + 1)}, \qquad r u \;=\; \frac{4 j}{\kappa^2(z^2 - 1)},$$
   identifying $V_j \cong (K \setminus \{+1, -1\}) \times K$ via $(u, r, s) \leftrightarrow (z, s)$, with $z = 0 \iff u = -2 x_0$.
3. **Complete edge description of $G_{X_0}[V_j]$ ($j \in K^\times$):** Under the $(z, s) \in (K \setminus \{\pm 1\}) \times K$ coordinates on $V_j$, two distinct vertices $(z, s)$ and $(z', s')$ are adjacent in $G_{X_0}$ if and only if either:
   - **(Two-time clique at $z = 0$, $t = 0$):** $z = z' = 0$ and $s \ne s'$ (forming one complete graph $K_q$ on $V_j^{(0)} := \{(0, s) : s \in K\}$); or
   - **(Four-time matching edges, $t \ne 0$):** $z \ne z'$, $z + z' \ne 0$, and
     $$s' - s \;=\; j\,\frac{z' - z}{z' + z}.$$
4. **Exact edge count:** For every odd $q \ge 3$ and every $x_0 \in K^\times$, $\lvert E(G_{X_0})\rvert = \frac{1}{2} q(q - 1)(q^2 - 5 q + 8)$.

#### Proof of Proposition 3.2
We solve `(E1)–(E3)` with $s \ne s'$ and $t \in K \setminus \{u, u'\}$ by splitting into $t = 0$ and $t \ne 0$.

- **Case I ($t = 0$, valid since $u, u' \in K^\times$):**
  At $t = 0$, `(E1)` gives $r = r'$ and `(E2)` gives $-r u = -r' u'$, hence $u = u'$ (so $J(u, r) = J(u', r')$ trivially). Dividing `(E3)` at $t = 0$ (with $(u', r') = (u, r)$) by $x_0 = \kappa^{-1} \ne 0$ yields
  $$s^2 u - m^2 u + \kappa m r u \;=\; s'^2 u - m'^2 u + \kappa m' r u.$$
  Substituting $m = s - r/u$, the left-hand side simplifies to
  $$s^2 u - \left(s - \frac{r}{u}\right)^2 u + \kappa\left(s - \frac{r}{u}\right) r u \;=\; r u\left(\frac{2}{u} + \kappa\right) s - r^2\left(\frac{1}{u} + \kappa\right).$$
  Subtracting the $s'$-side cancels $-r^2(\frac{1}{u} + \kappa)$ and gives $r u\left(\frac{2}{u} + \kappa\right)(s - s') = 0$. Since $r, u \in K^\times$ and $s \ne s'$, a $t = 0$ edge exists if and only if $(u, r) = (u', r')$ and $\frac{2}{u} + \kappa = 0 \iff u = -2/\kappa = -2 x_0$ (which lies in $K^\times \setminus \{-x_0\}$ since $\operatorname{char}(K) \ne 2$). At $u = -2 x_0$, $J(-2 x_0, r) = r(-\frac{\kappa}{2} + \kappa) = \frac{1}{2}\kappa r \in K^\times$, so there are no $t = 0$ edges in $V_0$, and for each $j \in K^\times$ the unique fiber $r = 2 j / \kappa = 2 j x_0$ (corresponding to $z = 0$) induces a $K_q$ clique across $s \in K$.

- **Case II ($t \in K \setminus \{0, u, u'\}$):**
  Rewrite `(E2)` as $(r - r') t = r u - r' u'$. If $r = r'$, then $r(u - u') = 0 \implies u = u'$, and `(E1)` $(m - m')t = 0$ with $t \ne 0$ gives $m = m'$, whence $s = m + r/u = s'$, impossible. Therefore $r \ne r'$, and `(E2)` has a unique solution $t \in K \setminus \{0, u, u'\}$ if and only if
  $$r \ne r', \qquad u \ne u', \qquad r u \ne r' u', \qquad \text{with} \quad t \;=\; \frac{r u - r' u'}{r - r'}.$$
  (Indeed, $t \ne 0 \iff r u \ne r' u'$, while $t - u = \frac{r'(u - u')}{r - r'}$ and $t - u' = \frac{r(u - u')}{r - r'}$ are both non-zero if and only if $u \ne u'$.) Under these conditions, $W := r(t - u) = r'(t - u') = \frac{r r'(u - u')}{r - r'} \ne 0$, and `(E1)` holds if and only if
  $$m' - m \;=\; \frac{r - r'}{t} \;=\; \frac{(r - r')^2}{r u - r' u'}.$$
  In terms of $s = m + r/u$ and $s' = m' + r'/u'$, this slope relation is equivalent to
  $$s' - s \;=\; \frac{(r - r')^2}{r u - r' u'} + \frac{r' u - r u'}{u u'} \;=\; \frac{(r - r')^2 u u' + (r' u - r u')(r u - r' u')}{u u'(r u - r' u')} \;=\; \frac{r r'(u - u')^2}{u u'(r u - r' u')}, \tag{$\ast$}$$
  where the numerator simplifies via $(r^2 - 2 r r' + r'^2) u u' + (r r' u^2 - r^2 u u' - r'^2 u u' + r r' u'^2) = r r'(u - u')^2$. In particular, $s' - s \ne 0$ holds **automatically** whenever $r, r' \in K^\times$ and $u \ne u'$.

  Now substitute into `(E3)` divided by $x_0 = \kappa^{-1} \ne 0$:
  $$\big[s^2 u + m^2(t - u)\big] - \big[s'^2 u' + m'^2(t - u')\big] - \kappa(m - m') W \;=\; 0.$$
  Expanding $s^2 u + m^2(t - u) = (m + r/u)^2 u + m^2 t - m^2 u = m^2 t + 2 m r + r^2/u$ and using `(E1)` $(m - m')t = r' - r$, we have
  $$(m^2 - m'^2) t + 2(m r - m' r') \;=\; (r' - r)(m + m') + 2(m r - m' r') \;=\; (m - m')(r + r').$$
  Hence `(E3)/x_0` becomes
  $$(m - m')(r + r') + \frac{r^2}{u} - \frac{r'^2}{u'} - \kappa(m - m') W \;=\; 0.$$
  Since $m - m' = -\frac{(r - r')^2}{r u - r' u'}$ and $(m - m')W = -\frac{r r'(r - r')(u - u')}{r u - r' u'}$, multiplying by $u u'(r u - r' u') \ne 0$ transforms `(E3)` equivalently into
  $$-(r - r')^2(r + r') u u' + (r^2 u' - r'^2 u)(r u - r' u') + \kappa\, r r'(r - r')(u - u') u u' \;=\; 0.$$
  Expanding the first two terms,
  $$\begin{aligned}
  -(r^3 - r^2 r' - r r'^2 + r'^3) u u' + (r^3 u u' - r^2 r' u'^2 - r r'^2 u^2 + r'^3 u u') &\;=\; r r'\big(r u u' + r' u u' - r u'^2 - r' u^2\big) \\
  &\;=\; r r'(u - u')(r u' - r' u),
  \end{aligned}$$
  so the entire left-hand side factors cleanly as
  $$r r'(u - u')\big[(r u' - r' u) + \kappa(r - r') u u'\big] \;=\; r r'(u - u') u u'\left[r\left(\frac{1}{u} + \kappa\right) - r'\left(\frac{1}{u'} + \kappa\right)\right] \;=\; 0.$$
  Because $r r'(u - u') u u' \ne 0$, `(E3)` holds if and only if $J(u, r) = J(u', r')$.

- **Verification of parts (1)–(4):**
  1. Both Case I and Case II force $J(u, r) = J(u', r')$. On $V_0$, $J(u, r) = 0 \iff u = -\kappa^{-1} = -x_0$, so $u = u'$ for every pair in $V_0$ (ruling out Case II) and $u = -x_0 \ne -2 x_0$ (ruling out Case I). Thus $E(G_{X_0}[V_0]) = \emptyset$.
  2. Fix $j \in K^\times$. For $u \in K^\times$, $\frac{1}{u} + \kappa \ne 0 \iff u \ne -x_0$, and then $r = j / (\frac{1}{u} + \kappa) \in K^\times$ is uniquely determined. Under $z = \frac{2}{\kappa u} + 1$, $u \in K^\times \iff z \ne 1$ and $u \ne -x_0 \iff \kappa u \ne -1 \iff z \ne -1$ (note $+1 \ne -1$ as $q$ is odd). Solving for $u$ gives $u = \frac{2}{\kappa(z - 1)}$, hence $\frac{1}{u} + \kappa = \kappa\frac{z + 1}{2}$, $r = \frac{2 j}{\kappa(z + 1)}$, and $r u = \frac{4 j}{\kappa^2(z^2 - 1)}$ (all denominators non-zero on $z \in K \setminus \{\pm 1\}$, including $z = 0$).
  3. On $V_j$ ($j \in K^\times$), Case I gives the $K_q$ clique on $z = z' = 0$. For Case II, since $u(z)$ and $r(z)$ are both injective on $z \in K \setminus \{\pm 1\}$, both $u \ne u'$ and $r \ne r'$ are equivalent to $z \ne z'$; meanwhile $r u \ne r' u' \iff z^2 \ne z'^2$, which for $z \ne z'$ is equivalent to $z + z' \ne 0$. Substituting $u = \frac{2}{\kappa(z - 1)}$, $r = \frac{2 j}{\kappa(z + 1)}$, and $r u = \frac{4 j}{\kappa^2(z^2 - 1)}$ into $(\ast)$ yields
     $$\frac{r r'}{u u'} \;=\; j^2\,\frac{(z - 1)(z' - 1)}{(z + 1)(z' + 1)}, \qquad (u - u')^2 \;=\; \frac{4(z' - z)^2}{\kappa^2(z - 1)^2(z' - 1)^2}, \qquad r u - r' u' \;=\; \frac{4 j (z' - z)(z' + z)}{\kappa^2(z^2 - 1)(z'^2 - 1)},$$
     and multiplying these expressions cancels every $(z \pm 1)$ and $(z' \pm 1)$ factor identically to give $s' - s = j\,\frac{z' - z}{z' + z}$. Conversely, whenever $z \ne z'$, $z + z' \ne 0$ in $K \setminus \{\pm 1\}$ and $s' - s = j\,\frac{z' - z}{z' + z}$, reversing the steps produces $t = \frac{r u - r' u'}{r - r'} \in K \setminus \{0, u, u'\}$ and $s \ne s'$ satisfying `(E1)–(E3)`.
  4. On $S := K \setminus \{\pm 1\}$ ($\lvert S\rvert = q - 2$), the number of ordered pairs $(z, z') \in S^2$ with $z' \ne z$ and $z' \ne -z$ is $(q - 2)^2 - (q - 2) - (q - 2) + 1 = (q - 3)^2$ (since $\{z' = z\} \cap \{z' = -z\} = \{(0, 0)\}$ has size $1$). Each of the $\frac{1}{2}(q - 3)^2$ unordered pairs $\{z, z'\}$ contributes a matching of $q$ edges in $V_j$, plus $\binom{q}{2} = \frac{1}{2} q(q - 1)$ clique edges at $z = 0$, giving $\frac{1}{2} q\big[(q - 1) + (q - 3)^2\big] = \frac{1}{2} q(q^2 - 5 q + 8)$ edges per $V_j$, and $\frac{1}{2} q(q - 1)(q^2 - 5 q + 8)$ edges in total across $j \in K^\times$. $\square$

---

## §4. Exact Abelian Cayley Embedding, Weil Mixed-Character Spectrum, and Proof of Theorem 1

### Proposition 4.1 (Induced-Subgraph Isomorphism into the Abelian Cayley Graph $\mathcal{G}_q$)
Let $q = p^r \ge 3$ be odd, let $A_q := K \times K^\times$ be the finite abelian group of order $N := q(q - 1)$ with group law $(y_1, z_1) \star (y_2, z_2) := (y_1 + y_2,\; z_1 z_2)$, and define
$$\Gamma_q \;:=\; \left\{\left(\frac{\mu - 1}{\mu + 1},\; \mu\right) \;:\; \mu \in K^\times \setminus \{+1, -1\}\right\} \;\subset\; A_q.$$
1. $\Gamma_q$ has cardinality $q - 3$, does not contain the identity $(0, 1)$, and satisfies $\Gamma_q^{-1} = \Gamma_q$; hence $\mathcal{G}_q := \mathrm{Cay}(A_q, \Gamma_q)$ (with $(y, z) \sim (y', z') \iff (y' - y,\; z' z^{-1}) \in \Gamma_q$) is a well-defined undirected $(q - 3)$-regular simple graph on $q(q - 1)$ vertices.
2. For every $X_0 \in K^\times \times K^3$ and every $j \in K^\times$, let $V_j^{(0)} := \{(0, s) \in V_j : s \in K\}$ and $V_j^{(*)} := V_j \setminus V_j^{(0)} = (K^\times \setminus \{\pm 1\}) \times K$. Then the map
   $$\iota_j : V_j^{(*)} \;\longrightarrow\; K \times \big(K^\times \setminus \{+1, -1\}\big) \;\subset\; A_q, \qquad \iota_j(z, s) \;:=\; \big(j^{-1} s,\; z\big)$$
   is an **exact graph isomorphism** from the induced subgraph $G_{X_0}[V_j^{(*)}]$ onto the induced subgraph $\mathcal{G}_q\big[K \times (K^\times \setminus \{\pm 1\})\big]$.
3. Consequently, for every $X_0 \in K^\times \times K^3$,
   $$\alpha(G_{X_0}) \;\le\; (q - 1)\big(\alpha(\mathcal{G}_q) + q + 1\big).$$

#### Proof of Proposition 4.1
1. Since $q$ is odd, $+1 \ne -1$, so $\lvert K^\times \setminus \{\pm 1\}\rvert = q - 3$, $\mu + 1 \in K^\times$ for all $\mu \in K^\times \setminus \{\pm 1\}$, and projection onto $\mu$ shows $\lvert\Gamma_q\rvert = q - 3$. Because $\mu \ne 1$, $(0, 1) \notin \Gamma_q$. For $\mu \in K^\times \setminus \{\pm 1\}$, we also have $\mu^{-1} \in K^\times \setminus \{\pm 1\}$ and
   $$\left(\frac{\mu^{-1} - 1}{\mu^{-1} + 1},\; \mu^{-1}\right) \;=\; \left(\frac{1 - \mu}{1 + \mu},\; \mu^{-1}\right) \;=\; \left(-\frac{\mu - 1}{\mu + 1},\; \mu^{-1}\right) \;=\; \left(\frac{\mu - 1}{\mu + 1},\; \mu\right)^{-1} \;\in\; \Gamma_q,$$
   so $\Gamma_q^{-1} = \Gamma_q$.
2. Clearly $\iota_j(z, s) = (j^{-1} s, z)$ is a bijection onto $S_q := K \times (K^\times \setminus \{\pm 1\})$, with inverse $(y, z) \mapsto (z, j y)$. Let $(z, s), (z', s') \in V_j^{(*)}$ be two distinct vertices ($z, z' \in K^\times \setminus \{\pm 1\}$). Because neither vertex has $z = 0$, Proposition 3.2(3) states that $(z, s) \sim (z', s')$ in $G_{X_0}$ if and only if $z' \notin \{z, -z\}$ and $s' - s = j\,\frac{z' - z}{z' + z}$. Setting $\mu := z' z^{-1} \in K^\times$, the condition $z' \notin \{z, -z\}$ is equivalent to $\mu \in K^\times \setminus \{+1, -1\}$, and under $\mu = z' z^{-1}$,
   $$s' - s \;=\; j\,\frac{z' - z}{z' + z} \;\Longleftrightarrow\; j^{-1} s' - j^{-1} s \;=\; \frac{z' z^{-1} - 1}{z' z^{-1} + 1} \;=\; \frac{\mu - 1}{\mu + 1} \;\Longleftrightarrow\; \big(j^{-1} s' - j^{-1} s,\; z' z^{-1}\big) \;\in\; \Gamma_q.$$
   Thus $(z, s) \sim (z', s')$ in $G_{X_0}[V_j^{(*)}]$ if and only if $\iota_j(z, s) \sim \iota_j(z', s')$ in $\mathcal{G}_q[S_q]$.
3. For each $j \in K^\times$, $V_j^{(0)}$ is a $K_q$ clique (Proposition 3.2(3)), so $\alpha(G_{X_0}[V_j^{(0)}]) = 1$. By part (2) and induced-subgraph monotonicity $S_q \subset A_q$, $\alpha(G_{X_0}[V_j^{(*)}]) = \alpha(\mathcal{G}_q[S_q]) \le \alpha(\mathcal{G}_q)$, whence $\alpha(G_{X_0}[V_j]) \le \alpha(G_{X_0}[V_j^{(0)}]) + \alpha(G_{X_0}[V_j^{(*)}]) \le 1 + \alpha(\mathcal{G}_q)$. Since $G_{X_0}$ is the disjoint union of $G_{X_0}[V_0]$ ($q(q - 1)$ isolated vertices, Proposition 3.2(1)) and $\bigsqcup_{j \in K^\times} G_{X_0}[V_j]$, we obtain
   $$\alpha(G_{X_0}) \;=\; q(q - 1) + \sum_{j \in K^\times} \alpha\big(G_{X_0}[V_j]\big) \;\le\; q(q - 1) + (q - 1)\big(1 + \alpha(\mathcal{G}_q)\big) \;=\; (q - 1)\big(\alpha(\mathcal{G}_q) + q + 1\big). \quad \square$$

---

### Lemma 4.2 (Weil Mixed-Character Eigenvalues and Spectral Ratio Bound on $\mathcal{G}_q$)
For every odd prime power $q = p^r \ge 5$:
1. Every non-trivial eigenvalue $\lambda$ of the adjacency matrix of $\mathcal{G}_q$ satisfies $\lvert\lambda\rvert \le 2\sqrt{q} + 1$.
2. The independence number of $\mathcal{G}_q$ satisfies
   $$\alpha(\mathcal{G}_q) \;\le\; \frac{(2\sqrt{q} + 1)\, q(q - 1)}{q + 2\sqrt{q} - 2} \;<\; 2 q^{3/2}.$$

#### Proof of Lemma 4.2
1. Let $\psi : K \to \mathbb{C}^\times$ be the canonical additive character $\psi(y) := \exp\big(\frac{2\pi i}{p}\operatorname{Tr}_{K/\mathbb{F}_p}(y)\big)$, where $\operatorname{Tr}_{K/\mathbb{F}_p}(y) = \sum_{k=0}^{r-1} y^{p^k}$ is surjective onto $\mathbb{F}_p$ (so $\psi$ is non-trivial), and let $\widehat{K^\times}$ be the group of $q - 1$ multiplicative characters $\chi : K^\times \to \mathbb{C}^\times$ (with trivial character $\chi_0 \equiv 1$). As $(a, \chi)$ ranges over $K \times \widehat{K^\times}$, the $N = q(q - 1)$ characters $\gamma_{a, \chi}(y, z) := \psi(a y)\chi(z)$ form a complete orthogonal set of characters of $A_q = K \times K^\times$. For the adjacency operator $(M f)(x) := \sum_{g \in \Gamma_q} f(x \star g)$, we have $(M \gamma_{a, \chi})(x) = \lambda_{a, \chi}\,\gamma_{a, \chi}(x)$ with real eigenvalues (since $\Gamma_q = \Gamma_q^{-1}$)
   $$\lambda_{a, \chi} \;=\; \sum_{(\delta, \mu) \in \Gamma_q} \psi(a \delta)\,\chi(\mu) \;=\; \sum_{\mu \in K^\times \setminus \{+1, -1\}} \psi\!\left(a\,\frac{\mu - 1}{\mu + 1}\right)\chi(\mu) \;\in\; \mathbb{R}.$$
   - **Trivial character $(a, \chi) = (0, \chi_0)$:** $\lambda_{0, \chi_0} = \lvert\Gamma_q\rvert = q - 3$.
   - **Boundary case $a = 0, \chi \ne \chi_0$:** By orthogonality $\sum_{\mu \in K^\times} \chi(\mu) = 0$,
     $$\lambda_{0, \chi} \;=\; \sum_{\mu \in K^\times \setminus \{\pm 1\}} \chi(\mu) \;=\; -\chi(1) - \chi(-1) \;=\; -1 - \chi(-1) \;\in\; \{-2, 0\},$$
     so $\lvert\lambda_{0, \chi}\rvert \le 2 < 2\sqrt{q} + 1$.
   - **Boundary case $a \in K^\times, \chi = \chi_0$:** The Fractional linear map $\delta(\mu) := \frac{\mu - 1}{\mu + 1}$ maps $K \setminus \{-1\}$ bijectively onto $K \setminus \{1\}$ (inverse $\mu(\delta) = \frac{1 + \delta}{1 - \delta}$), sending $\mu = 0 \mapsto \delta = -1$ and $\mu = 1 \mapsto \delta = 0$. Hence $\delta$ maps $K^\times \setminus \{\pm 1\}$ bijectively onto $K \setminus \{0, +1, -1\}$. By additive character orthogonality $\sum_{\delta \in K} \psi(a \delta) = 0$ ($a \ne 0$),
     $$\lambda_{a, \chi_0} \;=\; \sum_{\delta \in K \setminus \{0, \pm 1\}} \psi(a \delta) \;=\; -\psi(0) - \psi(a) - \psi(-a) \;=\; -1 - \psi(a) - \psi(-a),$$
     so $\lvert\lambda_{a, \chi_0}\rvert \le 3 < 2\sqrt{q} + 1$ (since $q \ge 5 \implies 2\sqrt{q} + 1 > 5$).
   - **Generic case $a \in K^\times$ and $\chi \ne \chi_0$:** Re-indexing by $\delta = \frac{\mu - 1}{\mu + 1} \in K \setminus \{0, \pm 1\}$ gives
     $$\lambda_{a, \chi} \;=\; \sum_{\delta \in K \setminus \{0, \pm 1\}} \psi(a \delta)\,\chi\!\left(\frac{1 + \delta}{1 - \delta}\right).$$
     Since $p \ge 3$, make the affine substitution $\delta = 1 - 2 v \iff v = \frac{1 - \delta}{2}$, which maps $\delta \in K \setminus \{1, -1, 0\}$ bijectively onto $v \in K \setminus \{0, 1, \frac{1}{2}\}$, with $\frac{1 + \delta}{1 - \delta} = \frac{2(1 - v)}{2 v} = \frac{1 - v}{v}$ and $\psi(a \delta) = \psi(a)\psi(-2 a v)$. Restoring the $v = \frac{1}{2}$ term — where $\psi(a)\psi(-2 a \cdot \frac{1}{2})\chi\big(\frac{1/2}{1/2}\big) = \psi(a)\psi(-a)\chi(1) = 1$ — yields
     $$\lambda_{a, \chi} \;=\; \psi(a)\, S_{a, \chi} - 1, \qquad S_{a, \chi} \;:=\; \sum_{v \in K \setminus \{0, 1\}} \psi(-2 a v)\,\chi\!\left(\frac{1 - v}{v}\right).$$
     Let $d_\chi := \operatorname{ord}(\chi) \ge 2$ be the multiplicative order of $\chi$ in $\widehat{K^\times}$ ($d_\chi \mid (q - 1)$), extend $\chi$ to $K$ by $\chi(0) := 0$, and define $f, g \in K[v]$ by
     $$f(v) \;:=\; -2 a v, \qquad g(v) \;:=\; (1 - v)\, v^{d_\chi - 1}.$$
     For every $v \in K \setminus \{0, 1\}$, $\chi(v^{d_\chi}) = 1$ implies $\chi(g(v)) = \chi\big(\frac{1 - v}{v}\big)$, while $d_\chi - 1 \ge 1$ ensures $g(0) = g(1) = 0$ so $\chi(g(0)) = \chi(g(1)) = 0$. Hence
     $$S_{a, \chi} \;=\; \sum_{v \in K} \psi\big(f(v)\big)\,\chi\big(g(v)\big).$$
     We check the hypotheses of **Schmidt (1976, Ch. II, Theorem 2G, p. 45)** (equivalently Lidl & Niederreiter 1997, Theorem 5.41):
     - $\psi$ is a non-trivial additive character of $K = \mathbb{F}_q$ and $\chi$ is a multiplicative character of order $d_\chi > 1$ with $\chi(0) = 0$;
     - $f(v) = -2 a v$ has degree $n := \deg f = 1$ (since $p \ge 3$ and $a \ne 0$), which satisfies $\gcd(n, p) = 1$ and therefore cannot be written as $h(v)^p - h(v) + c$ for any $h \in \overline{K}[v], c \in \overline{K}$ (as $\deg(h^p - h + c)$ is either $\le 0$ or $\ge p \ge 3$);
     - $g(v) = (1 - v) v^{d_\chi - 1}$ has $m := 2$ distinct roots $\{0, 1\}$ in $\overline{K}$, and its root $v = 1$ has multiplicity $1 \not\equiv 0 \pmod{d_\chi}$, so $g(v)$ is also not of the form $c_0 P(v)^{d_\chi}$ in $\overline{K}[v]$.
     By Schmidt's Theorem 2G,
     $$\lvert S_{a, \chi}\rvert \;\le\; (m + n - 1)\sqrt{q} \;=\; (2 + 1 - 1)\sqrt{q} \;=\; 2\sqrt{q},$$
     and therefore $\lvert\lambda_{a, \chi}\rvert = \lvert\psi(a) S_{a, \chi} - 1\rvert \le \lvert S_{a, \chi}\rvert + 1 \le 2\sqrt{q} + 1$.

2. *(Self-contained spectral ratio bound, valid without assuming connectedness of $\mathcal{G}_q$):* Set $d := q - 3 \ge 2$ and $\Lambda := 2\sqrt{q} + 1 > 0$. By part (1), $\lambda_{a, \chi} \ge -\Lambda$ for every $(a, \chi) \ne (0, \chi_0)$. Let $I \subseteq A_q$ be any non-empty independent set in $\mathcal{G}_q$ of size $\alpha := \lvert I\rvert$, and expand its indicator vector $\mathbf{1}_I \in \mathbb{C}^N$ in the orthonormal eigenbasis $\{\phi_{a, \chi} := N^{-1/2}\gamma_{a, \chi}\}$ of $M$ as $\mathbf{1}_I = \sum_{a, \chi} c_{a, \chi}\phi_{a, \chi}$. Then $c_{0, \chi_0} = \langle \mathbf{1}_I, N^{-1/2}\mathbf{1}\rangle = \alpha / \sqrt{N}$, and Parseval's identity gives $\sum_{(a, \chi) \ne (0, \chi_0)} \lvert c_{a, \chi}\rvert^2 = \lVert\mathbf{1}_I\rVert_2^2 - \lvert c_{0, \chi_0}\rvert^2 = \alpha - \frac{\alpha^2}{N}$. Because $I$ is independent in $\mathcal{G}_q$,
   $$0 \;=\; \langle \mathbf{1}_I, M \mathbf{1}_I\rangle \;=\; d\,\lvert c_{0, \chi_0}\rvert^2 + \sum_{(a, \chi) \ne (0, \chi_0)} \lambda_{a, \chi}\lvert c_{a, \chi}\rvert^2 \;\ge\; d\,\frac{\alpha^2}{N} - \Lambda\left(\alpha - \frac{\alpha^2}{N}\right).$$
   Dividing by $\alpha > 0$ yields $\alpha \le \frac{\Lambda N}{d + \Lambda} = \frac{(2\sqrt{q} + 1) q(q - 1)}{q + 2\sqrt{q} - 2}$. Finally,
   $$2 q^{3/2}(q + 2\sqrt{q} - 2) - (2\sqrt{q} + 1)(q^2 - q) \;=\; 3 q^2 - 2 q^{3/2} + q \;=\; q\big(2 q + (\sqrt{q} - 1)^2\big) \;>\; 0,$$
   proving $\frac{(2\sqrt{q} + 1) q(q - 1)}{q + 2\sqrt{q} - 2} < 2 q^{3/2}$ for all $q \ge 5$. $\square$

---

### Proof of Theorem 1 and Corollaries 1.1–1.2
1. **Theorem 1(1)–(2):** Part (1) is established in Propositions 3.1, 3.2, and 4.1; part (2) is Lemma 4.2 (and at $q = 3$, for $x_0 = 0$ there are $3^3 = 27$ basepoints with $\alpha(G_{X_0}) = 3 \cdot 2^2 = 12$, while for $x_0 \in \mathbb{F}_3^\times$ there are $54$ basepoints where $K \setminus \{\pm 1\} = \{0\}$, so each of $V_1, V_2$ is a single $K_3$ clique with $\alpha = 1$ plus $6$ isolated vertices in $V_0$, giving $\alpha(G_{X_0}) = 6 + 1 + 1 = 8$ and $\mathrm{CL}(-a b) = \frac{27 \cdot 12 + 54 \cdot 8}{81} = \frac{28}{3}$).
2. **Theorem 1(3):** Note first that for $q = 3$, $\alpha(\mathcal{G}_3) = \lvert A_3\rvert = 6 < 2 \cdot 3^{3/2} = 6\sqrt{3}$, so $\alpha(\mathcal{G}_q) < 2 q^{3/2}$ in fact holds for **every** odd prime power $q \ge 3$. Combining Proposition 3.1 ($q^3$ basepoints with $x_0 = 0$, each having $\alpha(G_{X_0}) = q(q - 1)^2$) and Proposition 4.1(3) ($q^3(q - 1)$ basepoints with $x_0 \in K^\times$, each having $\alpha(G_{X_0}) < (q - 1)(2 q^{3/2} + q + 1)$) yields, for every odd prime power $q \ge 3$,
   $$\begin{aligned}
   \mathrm{CL}(-a b) &\;=\; \frac{1}{q^4} \sum_{X_0 \in K^4} \alpha(G_{X_0}) \;<\; \frac{q^3 \cdot q(q - 1)^2 + q^3(q - 1) \cdot (q - 1)\big(2 q^{3/2} + q + 1\big)}{q^4} \\
   &\;=\; (q - 1)^2\left[1 + \frac{2 q^{3/2} + q + 1}{q}\right] \;=\; (q - 1)^2\left(2\sqrt{q} + 2 + \frac{1}{q}\right).
   \end{aligned}$$
   Moreover, expanding $(q - 1)\big(2\sqrt{q} + 2 + \frac{1}{q}\big)$ gives
   $$(q - 1)\left(2\sqrt{q} + 2 + \frac{1}{q}\right) \;=\; 2 q^{3/2} + 2 q - \left(2\sqrt{q} + 1 + \frac{1}{q}\right) \;<\; 2 q^{3/2} + 2 q \qquad (\forall\, q > 0). \tag{$\dagger$}$$
   Multiplying $(\dagger)$ by $0 < q - 1 < q$ gives $(q - 1)^2\big(2\sqrt{q} + 2 + \frac{1}{q}\big) < 2 q^{5/2} + 2 q^2$.
3. **Corollaries 1.1 and 1.2:** Substituting Theorem 1(3) and $(\dagger)$ into Lemma 2.2(2) yields
   $$\iota^{2+2}\big(\mathcal{F}_{-a b}\big) \;\le\; \frac{q^4}{2(q - 1)}\,\mathrm{CL}(-a b) \;<\; \frac{1}{2}\, q^4(q - 1)\left(2\sqrt{q} + 2 + \frac{1}{q}\right) \;<\; q^{11/2} + q^5,$$
   $$\iota^{\mathrm{pair}}\big(\mathcal{F}_{-a b}\big) \;\le\; \frac{q^4}{q - 1}\,\mathrm{CL}(-a b) \;<\; q^4(q - 1)\left(2\sqrt{q} + 2 + \frac{1}{q}\right) \;<\; 2 q^{11/2} + 2 q^5.$$
   Finally, substituting $\iota^{2+2}(\mathcal{F}_{-a b}) < q^{11/2}(1 + q^{-1/2})$ into Lemma 2.2(3) and using $\sqrt{1 + t} < 1 + \frac{t}{2}$ ($t > 0$) gives, for every $q \ge 3$,
   $$M_4\big(\mathcal{F}_{-a b}\big) \;<\; 2 q \cdot q^{11/4}\left(1 + \frac{1}{2} q^{-1/2}\right) + q^3 \;=\; 2 q^{15/4} + q^{13/4} + q^3 \;<\; 2 q^{15/4} + 2 q^{7/2},$$
   since $q \ge 3 \implies 1 < q^{1/4} < q^{1/2} \implies q^3 < q^{13/4} < q^{7/2}$. $\square$

---

## §5. Diagnostic Remarks, Standalone Verification Ledger, and Referee Checklist

### Remark 5.1 (Where Odd Characteristic $p \ge 3$ Is Used)
The hypothesis $\operatorname{char}(K) \ne 2$ enters at three exact points:
1. the two-time clique locus $u = -2 x_0 \in K^\times \setminus \{-x_0\}$ in Proposition 3.2 (in $\operatorname{char} 2$, $-2 x_0 = 0 \notin K^\times$);
2. the Möbius coordinate $z(u) = \frac{2 x_0}{u} + 1 \in K \setminus \{+1, -1\}$ in Proposition 3.2(2) and $\Gamma_q$ in Proposition 4.1(1) (which collapses to $z \equiv 1$ in $\operatorname{char} 2$);
3. the affine substitution $\delta = 1 - 2 v$ and degree-1 linear phase $f(v) = -2 a v$ ($\deg f = 1 < p$) in Lemma 4.2(1).

### Remark 5.2 (Scope Boundary Within the Broader Attack on Conlon's Conjecture 1)
1. **Why basepoint averaging (`CL`) is essential:** Proposition 3.1 proves from first principles that $\mathcal{F}_{-a b}$ has an entire affine hyperplane $\{x_0 = 0\} \subset K^4$ of $q^3$ basepoints with $E(G_{X_0}) = \emptyset$ and $\alpha(G_{X_0}) = q(q - 1)^2 = \Theta(q^3)$, yet because $\{x_0 = 0\}$ has density $1/q$ in $K^4$ and the remaining $q^3(q - 1)$ basepoints satisfy $\alpha(G_{X_0}) < 2 q^{5/2} + O(q^2)$, the global $K^4$ average still drops by $\sqrt{q}$ to $\mathrm{CL}(-a b) = O(q^{5/2})$.
2. **What remains open beyond $\mathcal{F}_{-a b}$:** Theorem 1 applies specifically to the canonical bilinear host $\mathcal{F}_{-a b}$ ($q$ odd). Extending $\mathrm{CL}(\alpha) = o(q^3)$ to general triangle-free 3-variable slope fields $\mathcal{F}_\alpha \subset \mathcal{K}_q$, closing the star-residual assembly inside $\mathcal{K}_q$, and resolving Conlon's Conjecture 1 for unrestricted line families in $\mathbb{F}_q^4$ remain **OPEN**.

### Standalone Verification Ledger
All assertions in §2–§4 are independently tested from scratch (importing zero project modules) in [probe_cl_minus_ab_weil_embedding.py](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/probe_cl_minus_ab_weil_embedding.py) (`python3 -B experiments/probe_cl_minus_ab_weil_embedding.py --self-test`, `EXIT 0` in `3.35s`):

| Suite | Code Location | Mathematical Claims Verified | Tested Fields $q$ | Outcome |
| :--- | :--- | :--- | :--- | :--- |
| **Suite 1** | [probe_cl_minus_ab_weil_embedding.py](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/probe_cl_minus_ab_weil_embedding.py#L234-L350) | Direct $K^4$ line construction, $q$-regularity, $T(\mathcal{F}_{-a b}) = 0$, full geometric $C_4$ enumeration (`81` at $q=3$, `10000` at $q=5$), $\sum_{X_0} \lvert U_{X_0}\rvert = 2(q-1)I_{RB}$, and 0 internal edges in $U_{X_0} \subset G_{X_0}$ | $q \in \{3, 5\}$ | **PASS (`0` discrepancies)** |
| **Suite 2** | [probe_cl_minus_ab_weil_embedding.py](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/probe_cl_minus_ab_weil_embedding.py#L356-L470) | Direct $K^4$ far-end graph $G_{X_0}$ vs. full Proposition 3.1–3.2 edge reconstruction (`0` edges at $x_0 = 0$; `6, 80, 462, 1584` edges at $x_0 \ne 0$) and exact induced isomorphism $G_{X_0}[V_j^{(*)}] \cong \mathcal{G}_q[K \times (K^\times \setminus \{\pm 1\})]$ | $q \in \{3, 5, 7, 9\}$ (incl. $\mathbb{F}_9$, 48 basepoints) | **PASS (`0` edge discrepancies)** |
| **Suite 3** | [probe_cl_minus_ab_weil_embedding.py](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/probe_cl_minus_ab_weil_embedding.py#L477-L556) | Exact evaluation of all $q(q - 1)$ character sums $\lambda_{a, \chi}$ of $\mathcal{G}_q$, boundary identities, mixed-sum cap $\lvert S_{a, \chi}\rvert \le 2\sqrt{q}$, ratio bound $< 2 q^{3/2}$, and Theorem 1 / Corollary 1.1 bounds | $q \in \{5, 7, 9, 11, 13, 17, 19, 23, 25, 27\}$ (incl. $\mathbb{F}_9, \mathbb{F}_{25}, \mathbb{F}_{27}$) | **PASS** |

### Priority Referee Audit Checklist
For an independent line-by-line referee audit, the five critical transitions to check are:
1. **Non-degeneracy of $G_{X_0}$ edges (Lemma 2.2(1)):** Confirm that $T(\mathcal{F}_{-a b}) = 0$ (Lemma 2.1(3)) is the exact ingredient preventing $L_1 = L_2$ when $\ell_1 \ne \ell_2$ and $(L_1 \setminus \{P_1\}) \cap (L_2 \setminus \{P_2\}) \ne \emptyset$.
2. **Factorization of `(E3)` for $t \ne 0$ (Proposition 3.2, Case II):** Check the polynomial cancellation $-(r - r')^2(r + r') u u' + (r^2 u' - r'^2 u)(r u - r' u') = r r'(u - u')(r u' - r' u)$, which forces $J(u, r) = J(u', r')$.
3. **Möbius collapse of $(\ast)$ including $z = 0$ (Proposition 3.2(3)):** Check that $\frac{r r'(u - u')^2}{u u'(r u - r' u')} = j\,\frac{z' - z}{z' + z}$ holds on all of $K \setminus \{\pm 1\}$ (including $z = 0$ or $z' = 0$), and that restricting to $V_j^{(*)} = V_j \setminus \{z = 0\}$ yields $z, z' \in K^\times \setminus \{\pm 1\}$ where $\mu = z' z^{-1}$ defines the isomorphism $\iota_j$ of Proposition 4.1(2).
4. **Mixed-character sum hypotheses (Lemma 4.2(1)):** Check the missing-point restoration at $v = 1/2$ ($\delta = 0$, contributing $+1$) and the parameters $n = \deg(-2 a v) = 1 < p$, $m = \lvert\{0, 1\}\rvert = 2$ in Schmidt (1976, Ch. II, Theorem 2G), giving $(m + n - 1)\sqrt{q} = 2\sqrt{q}$.
5. **Disconnectedness-safe spectral ratio bound (Lemma 4.2(2)):** Confirm the 5-line Parseval inequality in the orthonormal character basis of $A_q$, which applies even at $q = 5$ where $\mathcal{G}_5 \cong 5 C_4$ is disconnected.
