# One-Shot Finite-Field Polynomial-Method Audit for Conlon's Conjecture 1 in $\mathbb{F}_q^4$

**Date:** 2026-12-16  
**Paradigm Audited:** Finite-Field Polynomial Method & Algebraic Elimination (Dvir / DKSS Method of Multiplicities / Stepanov Auxiliary Polynomials / Guth–Katz Algebraic Partitioning / Croot–Lev–Pach Slice-Rank)  
**Companion Exact Verification Suite:** [`../experiments/probe_oneshot_polynomial_method.py`](../experiments/probe_oneshot_polynomial_method.py) (`--self-test` passes in $2.26\text{ s}$ with `EXIT 0` across $q \in \{3, 4, 5, 7\}$)  
**Binary Verdict on Breaking the $q^4$ Barrier ($M_4(q) = o(q^4)$):** **NO** (unconditional impossibility proofs and explicit counterexamples established for all four polynomial-method encodings).

---

## 1. Executive Summary & Summary Table of Mechanisms

In finite-field Kakeya over $\mathbb{F}_q^n$, Dvir (2009) and Dvir–Kopparty–Saraf–Sudakov (DKSS, 2013) bypassed $L^2$ Fourier obstructions by exploiting a crisp algebraic property separating **flat straight lines** from **curved algebraic arcs**:
- On any **flat affine line** $L = \{P_0 + t a : t \in \mathbb{F}_q\} \subset \mathbb{F}_q^4$, every polynomial $Q \in \mathbb{F}_q[x_1, x_2, x_3, x_4]$ of total degree $\le d$ restricts to a univariate polynomial $g(t) = Q(P_0 + t a) \in \mathbb{F}_q[t]$ of formal degree **$\le d$**.
- On a **curved Wenger twisted cubic** $C_a(t) = (t, a_1 t - a_2, a_1 t^2 - a_3, a_1 t^3 - a_4)$ (which supports girth-10 incidences far above $q^{7/2}$), even a *linear* form $Q(x) = x_4$ restricts to degree **$3$** ($3 d$ in general, $3\times$ higher!).

We audit all four polynomial-method mechanisms at full rigor on Conlon's Red–Blue 2-step formulation ($F_X \cap G_X = \emptyset$ and $\mathcal{E}_{RB} \cap \mathcal{E}_{BR} = \emptyset$ for $|\mathcal{L}| = \delta q^4$ lines in $\mathbb{F}_q^4$, [main path](../notes/conlon_main_path.md)):

| Mechanism | Ambient Space & Encoding | Degree / Multiplicity Budget | Exact Obstruction & Explicit Counterexample | Breaks $q^4$? |
| :--- | :--- | :--- | :--- | :---: |
| **1A. 4D DKSS Multiplicities** | $Q \in \mathbb{F}_q[x_1..x_4]_{\le d}$ with $\operatorname{mult}(Q, Y) \ge m$ on $F_X$ ($|F_X| \asymp \frac{1}{4}\delta_0^2 q^4$) | $\frac{d}{m} \approx \left(\frac{|F_X|}{q^4}\right)^{1/4} q \approx \frac{\sqrt{\delta_0}}{\sqrt{2}}\, q < q - 1$ | Backward propagation $F_X \to \mathcal{L}_R(X) \to \{X\}$ **collapses to 1 point** $\{X\}$ with $\operatorname{mult}(Q, X) \le m \ll d$; top-degree direction cone has density $c \le \rho \implies c^{1/3} < \rho^{1/4}$. **Split-Quadric Local Counterexample** (§2.3) gives $\|F_0\|, \|G_0\| = \frac{1}{2}q(q-1)(q^2-1) \approx \frac{1}{2}q^4$, $F_0 \cap G_0 = \emptyset$. | **NO** |
| **1B/C. 8D Joint $(X,Y)$ Multiplicities & Anti-Symmetry** | $Q \in \mathbb{F}_q[X, Y]_{\le d}$ (general, symmetric $\mathcal{S}_d$, or anti-symmetric $\mathcal{A}_d$) on $\mathcal{E}_{RB} \subset \mathbb{F}_q^8$ | $\frac{d}{m} \approx \left(\frac{|\mathcal{E}_{RB}|}{q^8}\right)^{1/8} q \approx \frac{\delta_0^{1/4}}{2^{1/4}}\, q \ll q$ | Propagation fills $L \times M$, $L \times L$, $M \times M$, but intersects opposite-order planes $M_1 \times L_2$ ($\mathcal{E}_{BR}$) **only on the two axes** $(M_1 \times \{Q'\}) \cup (\{Q'\} \times L_2)$ ($s^{m'} t^{m'}$ has deg $2m' \ll d$). Inhomogeneous $Q=1$ vs $Q=0$ fails on *all* connected families via $(P, P)$. Explicit closed-form $Q = \prod E_4^{(u,v)}(X,Y)^m$ (§3.3) survives on `flat_weak_sidon`. | **NO** |
| **2. CLP / Slice-Rank & Line-Space Matrix Rank** | Quadratic wedge $W(\ell, \ell') = (b'-b)\times(a-a') = 0$ on $\mathbb{F}_q^6$, indicator $J = \prod_{j=1}^3(1 - W_j^{q-1})$ | $\deg J = 6(q - 1)$ ($\operatorname{rk}(W_j) = 6$); 4-cycle tensor $\deg T = 24(q - 1)$ | **Double Barrier:** (i) 6D slice-rank gives $\Theta(q^6) \gg q^4$ (worse than trivial point factorization $\operatorname{rk}(N_R N_B^T) \le q^4$); (ii) in fixed $d=4$ as $q \to \infty$, Fermat exponent $q-1$ forces slice-rank $\ge k \operatorname{Vol}_4(r/k) q^4 = \Theta(q^4)$ even for 1 linear equation ($\frac{7}{18}q^4$ for 3-AP; $\frac{1}{1536}q^4$ for 1 linear 4-cycle eq). | **NO** |
| **3 & 4. Stepanov Frobenius & Guth–Katz 4D/6D** | $\Phi(x) = \sum A_{\mathbf{e}}(x)(x^p)^{\mathbf{e}}$ on $\mathbb{F}_p^4$; vanishing ideals $I_{\le D}(\mathcal{L})$ in $\mathbb{F}_q^4$ or $\mathbb{F}_q^6$ | Stepanov $\dim \le \frac{1}{24}\binom{d+4}{4}$; 6D codim-2 complete intersection $d_1 \ll q^{2/3}, d_2 \ll q^{4/5}$ | Stepanov subspace is strictly dominated by full DKSS space for combinatorial sets; 4D union $\bigcup_{L \in \mathcal{L}} L$ saturates $\Theta(q^4)$ points (zero poly of deg $< q$), while subsampling to $\varepsilon q^3$ hits genuine $C_4$-free spreads ($q^{7/2}$); 6D Bezout degree $O(q^{4/3}) \gg q^{1/2}$ holds equally for random sets and $C_4$-rich `Monster A` ($D=1$). | **NO** |

---

## 2. Mechanism 1A: 4-Variable Hasse–Schmidt Multiplicity Propagation & Split-Quadric Impossibility Theorem

### 2.1 Exact Characteristic-Free Hasse–Schmidt Line Propagation Lemma

For $Q \in \mathbb{F}_q[x_1, \dots, x_n]$ and $\alpha \in \mathbb{Z}_{\ge 0}^n$, define the Hasse–Schmidt derivative $Q^{(\alpha)}(x)$ via $Q(x + z) = \sum_{\alpha} Q^{(\alpha)}(x) z^\alpha$ in $\mathbb{F}_q[x, z]$. Because $(x^\gamma)^{(\alpha)} = \binom{\gamma}{\alpha} x^{\gamma - \alpha}$ involves no division by $\alpha!$, this definition and the Chu–Vandermonde identity $(Q^{(\beta)})^{(\gamma)} = \binom{\beta + \gamma}{\beta} Q^{(\beta + \gamma)}$ hold over **every** finite field $\mathbb{F}_q$ (including characteristic $2$ and $m \ge \operatorname{char}(\mathbb{F}_q)$).

**Lemma 2.1 (Punctured Flat-Line Multiplicity Propagation).** *Let $L = \{P_0 + t a : t \in \mathbb{F}_q\} \subset \mathbb{F}_q^n$ ($a \ne 0$) be a flat affine line, and let $S \subset L$ have $|S| = r \ge 2$ points. If $\deg Q \le d$ and $\operatorname{mult}(Q, P) \ge m$ for all $P \in S$, then at every point $P \in L$ (in particular at every missing point $P_0 \in L \setminus S$),*
$$
\operatorname{mult}(Q, P) \ge m_{\mathrm{prop}}(r, m, d) := \max\left(0,\ \left\lceil \frac{r m - d}{r - 1} \right\rceil\right).
$$
*For a punctured line $r = q - 1$ and $d = \alpha q m$ ($\alpha < 1 - 1/q$), this yields $m_{\mathrm{prop}} = \left\lceil \frac{(q - 1) m - d}{q - 2} \right\rceil = (1 - \alpha) m + O(m/q)$.*

*Proof.* Fix any $\beta \in \mathbb{Z}_{\ge 0}^n$ with $|\beta| = k < m_{\mathrm{prop}}(r, m, d)$. Then $\deg(Q^{(\beta)}) \le d - k$, and by $(Q^{(\beta)})^{(\gamma)} = \binom{\beta+\gamma}{\beta} Q^{(\beta+\gamma)}$, $\operatorname{mult}(Q^{(\beta)}, P) \ge m - k$ at each of the $r$ points $P \in S$. Restricting $Q^{(\beta)}$ to the flat line $L$ yields a univariate polynomial $g_\beta(t) = Q^{(\beta)}(P_0 + t a) \in \mathbb{F}_q[t]$ of degree $\le d - k$ whose sum of root multiplicities over $S$ is at least $r(m - k)$. By choice of $k < \frac{r m - d}{r - 1}$, we have $r(m - k) > d - k \ge \deg g_\beta$, so $g_\beta(t) \equiv 0$ in $\mathbb{F}_q[t]$ by generalized Schwartz–Zippel. In particular $Q^{(\beta)}(P) = 0$ for all $P \in L$ and all $|\beta| < m_{\mathrm{prop}}$. $\square$

*(Remark on Curved Wenger Failure.)* On a curved Wenger twisted cubic $C_a(t) = (t, a_1 t - a_2, a_1 t^2 - a_3, a_1 t^3 - a_4)$, $Q^{(\beta)}(C_a(t))$ has formal univariate degree up to **$3(d - k)$**, so vanishing at $q - 1$ points fails whenever $(q - 1) m \le 3 d$. Module 1 of `probe_oneshot_polynomial_method.py` confirms `rank_delta == 0` on flat lines versus `rank_delta == 1` (explicit non-vanishing at $P_0$) on curved cubics across all $q \in \{3, 4, 5, 7\}$, including $m = \operatorname{char}(\mathbb{F}_q)$ ($q=3, m=3, d=5$ and $q=4, m=2, d=4$).

### 2.2 Why 4-Variable Propagation on $F_X$ Halts at $\{X\}$ Without Contradiction

Suppose $|\mathcal{L}| = \delta q^4$ is $C_4$-free. Subsampling lines independently to small constant density $\delta_0 \in (0, \delta]$ preserves $C_4$-freeness and yields, for a typical good vertex $X \in \mathbb{F}_q^4$, $|F_X| = \rho q^4$ with $\rho = (1 - o(1))\frac{1}{4}\delta_0^2 \ll 1$.
1. **Interpolation:** Choosing $d = \lceil (\rho^{1/4} + \varepsilon) q m \rceil$ guarantees $\binom{d + 4}{4} > |F_X| \binom{m + 3}{4}$ as $m \to \infty$, so there exists $Q \in \mathbb{F}_q[x_1, x_2, x_3, x_4]_{\le d} \setminus \{0\}$ with $\operatorname{mult}(Q, Y) \ge m$ for all $Y \in F_X$, where $\alpha := \frac{d}{q m} \approx \rho^{1/4} \approx \frac{\sqrt{\delta_0}}{\sqrt{2}} \ll 1$.
2. **Step-1 Propagation ($F_X \to \mathcal{L}_R(X)$):** Along every punctured Blue line $M \setminus \{P_M\} \subset F_X$ ($r = q - 1$), Lemma 2.1 forces $\operatorname{mult}(Q, P_M) \ge m_1 \approx (1 - \alpha) m$.
3. **Step-2 Propagation ($\mathcal{L}_R(X) \to \{X\}$):** Even under the maximally favorable hypothesis that on a Red line $L \ni X$ all $q - 1$ points $P \in L \setminus \{X\}$ have $d_B(P) \ge 1$, Lemma 2.1 along $L$ forces $\operatorname{mult}(Q, X) \ge m_2 \approx (1 - 2\alpha) m$.
4. **Exact Collapse:**
   - At $X$, $Q$ vanishes to multiplicity $m_2 < m \ll d \approx \alpha q m$ at **a single point**. Along any first-step Blue line $M' \ni X$ leading toward $G_X$, a degree-$d$ univariate polynomial with root multiplicity $m_2 \ll d$ at **one** point $t = 0$ imposes zero constraint on $M' \setminus \{X\}$ or on $G_X$.
   - On the homogeneous degree-$d$ top part $Q_d$: along each Blue line direction $a \in \mathcal{D}_X$, $\operatorname{mult}(Q_d, a) \ge (1 - \alpha) m$. Because same-endpoint collisions at $X$ are $O(\delta_0^2 q^3) \ll \delta_0^2 q^4$ ([path bounds](conlon_path_bounds.md) §2), $|F_X| = (1 - o(1)) q |\mathcal{B}_X| \ge (1 - o(1)) q |\mathcal{D}_X|$, so the projective direction density $c := |\mathcal{D}_X|/q^3$ satisfies $c \le (1 + o(1)) \rho$. Vanishing of $Q_d \equiv 0$ on $\mathbb{P}^3$ requires $c (1 - \alpha)^3 > \alpha^3 \iff c^{1/3} > \frac{\rho^{1/4}}{1 - \rho^{1/4}}$, which **fails identically** for all $\rho \in (0, 1)$ since $c^{1/3} \le \rho^{1/3} < \rho^{1/4} < \frac{\rho^{1/4}}{1 - \rho^{1/4}}$.

### 2.3 Theorem 2.2 (Split-Quadric Local Counterexample at a Single Vertex $X$)

We prove unconditionally that **no** polynomial-method argument (of any degree or multiplicity) inspecting only the single-vertex Red–Blue 2-step geometry $(F_X, G_X)$ can refute $F_X \cap G_X = \emptyset$.

**Theorem 2.2.** *For every odd prime power $q$, let $H_{\mathrm{split}}(x_1, x_2, x_3, x_4) = x_1 x_2 - x_3 x_4$ on $\mathbb{F}_q^4$ with symmetric polar bilinear form $B(x, y) = x_1 y_2 + x_2 y_1 - x_3 y_4 - x_4 y_3$. At $X = (0, 0, 0, 0)$:*
1. *Place $q + 1$ Red lines through $X$ filling the isotropic 2-plane $\Pi_R = \{x_2 = x_4 = 0\} \subset \{H_{\mathrm{split}} = 0\}$, and $q + 1$ Blue lines through $X$ filling the transverse isotropic 2-plane $\Pi_B = \{x_1 = x_3 = 0\} \subset \{H_{\mathrm{split}} = 0\}$ ($\Pi_R \cap \Pi_B = \{X\}$).*
2. *At each $P \in \Pi_R \setminus \{0\}$, attach as punctured Blue lines all $\{P + t u : t \in \mathbb{F}_q^*\}$ with $B(P, u) = 0$ and $H_{\mathrm{split}}(u) \in \mathrm{Sq}^*(\mathbb{F}_q)$ ($\frac{1}{2} q(q - 1)$ lines per midpoint $P$). Let $F_0$ be their union.*
3. *At each $Q' \in \Pi_B \setminus \{0\}$, attach as punctured Red lines all $\{Q' + t v : t \in \mathbb{F}_q^*\}$ with $B(Q', v) = 0$ and $H_{\mathrm{split}}(v) \in \mathrm{NonSq}(\mathbb{F}_q)$ ($\frac{1}{2} q(q - 1)$ lines per midpoint $Q'$). Let $G_0$ be their union.*

*Then $F_0$ and $G_0$ satisfy:*
$$
F_0 = \{x \in \mathbb{F}_q^4 : H_{\mathrm{split}}(x) \in \mathrm{Sq}^*(\mathbb{F}_q)\}, \qquad
G_0 = \{x \in \mathbb{F}_q^4 : H_{\mathrm{split}}(x) \in \mathrm{NonSq}(\mathbb{F}_q)\},
$$
$$
F_0 \cap G_0 = \emptyset, \qquad |F_0| = |G_0| = \frac{1}{2} q (q - 1)(q^2 - 1) = \left(\tfrac{1}{2} - O(q^{-2})\right) q^4,
$$
*each of $F_0, G_0$ contains punctured straight lines in $\frac{1}{2} q(q^2 - 1) = (\frac{1}{2} - O(q^{-2})) q^3$ distinct 4D projective directions, and the degree-$(q - 1)$ polynomial $Q_{\mathrm{sep}}(x) := H_{\mathrm{split}}(x)^{(q-1)/2} - 1$ vanishes identically on $F_0$ while taking constant nonzero value $-2 \pmod q$ on all of $G_0$.*

*Proof.* For $P \in \Pi_R \setminus \{0\}$ and $B(P, u) = 0$, $H_{\mathrm{split}}(P + t u) = H_{\mathrm{split}}(P) + t B(P, u) + t^2 H_{\mathrm{split}}(u) = t^2 H_{\mathrm{split}}(u) \in \mathrm{Sq}^*(\mathbb{F}_q)$ for all $t \in \mathbb{F}_q^*$, so $F_0 \subset \{H_{\mathrm{split}} \in \mathrm{Sq}^*\}$. Conversely, for any $Y = (y_1, y_2, y_3, y_4)$ with $H_{\mathrm{split}}(Y) \in \mathrm{Sq}^*$, we cannot have $(y_2, y_4) = (0, 0)$ (else $H_{\mathrm{split}}(Y) = 0$), so $P := (y_4, 0, y_2, 0) \in \Pi_R \setminus \{0\}$ satisfies $B(P, Y) = y_4 y_2 - y_2 y_4 = 0$. Setting $u := Y - P$ gives $B(P, u) = B(P, Y) - 2 H_{\mathrm{split}}(P) = 0$ and $H_{\mathrm{split}}(u) = H_{\mathrm{split}}(Y) \in \mathrm{Sq}^*$, so $Y = P + 1 \cdot u \in F_0$. The proof for $G_0$ using $Q' = (0, z_3, 0, z_1) \in \Pi_B \setminus \{0\}$ is identical. Counting solutions to $x_1 x_2 - x_3 x_4 = c \ne 0$ gives $(q-1)q^2 + q(q-1) = q(q^2 - 1)$ points per $c \in \mathbb{F}_q^*$, and multiplying by $|\mathrm{Sq}^*| = \frac{q-1}{2}$ yields $|F_0| = |G_0| = \frac{1}{2} q(q-1)(q^2-1)$. Module 2B of `probe_oneshot_polynomial_method.py` verifies exact equality ($24/81$ at $q=3$, $240/625$ at $q=5$, $1008/2401$ at $q=7$). $\square$

---

## 3. Mechanism 1B & 1C: Joint 8-Variable $(X, Y) \in \mathbb{F}_q^4 \times \mathbb{F}_q^4$ Multiplicity Propagation & Anti-Symmetry

To incorporate global cross-vertex consistency ($\mathcal{E}_{RB} \cap \mathcal{E}_{BR} = \emptyset$, where $(X, Y) \in \mathcal{E}_{BR} \iff (Y, X) \in \mathcal{E}_{RB}$), consider the 8-variable space $\mathbb{F}_q^4 \times \mathbb{F}_q^4 \cong \mathbb{F}_q^8$:
$$
\mathcal{E}_{RB} = \bigcup_{\substack{(L, M) \in \mathcal{L}_R \times \mathcal{L}_B \\ L \cap M = \{P\}}} (L \setminus \{P\}) \times (M \setminus \{P\}), \qquad |\mathcal{E}_{RB}| \asymp \frac{1}{4}\delta_0^2 q^8.
$$

### 3.1 Exact 8-Variable Multiplicity Budget & Complete Propagation Hull

Interpolating $Q(X, Y) \in \mathbb{F}_q[X, Y]_{\le d} \setminus \{0\}$ with $\operatorname{mult}(Q, (X, Y)) \ge m$ on $\mathcal{E}_{RB}$ requires $\binom{d + 8}{8} > |\mathcal{E}_{RB}| \binom{m + 7}{8}$, giving:
$$
\alpha_8 := \frac{d}{q m} \approx \left(\frac{|\mathcal{E}_{RB}|}{q^8}\right)^{1/8} \approx \left(\frac{1}{4}\delta_0^2\right)^{1/8} = 2^{-1/4} \delta_0^{1/4} \ll 1 \quad (\text{for } \delta_0 \ll 1).
$$

Let us trace every propagation step in $\mathbb{F}_q^8$:
1. **Across each Red $\times$ Blue 2D affine plane $\Pi_{L, M} = L \times M$ ($L \cap M = \{P\}$):** Applying Lemma 2.1 first along fibers $\{P + s a_L\} \times (M \setminus \{P\})$ ($s \ne 0$) and $(L \setminus \{P\}) \times \{P + t a_M\}$ ($t \ne 0$) forces multiplicity $m_1 \approx (1 - \alpha_8) m$ on $L \times \{P\}$ and $\{P\} \times M$, and then multiplicity $m_2 \approx (1 - 2\alpha_8) m$ at $(P, P)$ (and everywhere on $L \times M$).
2. **Across monochromatic planes $L \times L$ ($L \in \mathcal{L}_R$) and $M \times M$ ($M \in \mathcal{L}_B$):** If $\ge (1 - \varepsilon) q$ points $P \in L$ have $d_B(P) \ge 1$, then for each $X \in L$, $(X, P) \in \{X\} \times L$ has multiplicity $\ge m_1$ at $\ge (1 - \varepsilon) q$ points, propagating to all of $L \times L$ (and similarly $M \times M$) with multiplicity $m_3 \approx (1 - 3\alpha_8) m$.
3. **Why Propagation Completely Stops Before $\mathcal{E}_{BR}$ (and Before $\mathbb{F}_q^8$):**
   - Consider any **Blue $\times$ Red** 2D plane $M_1 \times L_2$ ($M_1 \in \mathcal{L}_B, L_2 \in \mathcal{L}_R, M_1 \cap L_2 = \{Q'\}$) hosting points of $\mathcal{E}_{BR}$. What is the intersection of $M_1 \times L_2$ with the entire propagated locus $\mathcal{Z}_{\mathrm{prop}} := \bigcup_{L \cap M \ne \emptyset} (L \times M) \cup \bigcup_L (L \times L) \cup \bigcup_M (M \times M)$?
     - $(M_1 \times M_1) \cap (M_1 \times L_2) = M_1 \times \{Q'\}$ (axis $t = 0$),
     - $(L_2 \times L_2) \cap (M_1 \times L_2) = \{Q'\} \times L_2$ (axis $s = 0$),
     - For any $(L, M) \in \mathcal{L}_R \times \mathcal{L}_B$ with $L \cap M = \{P\}$, a point $(X, Z) \in ((L \times M) \cap (M_1 \times L_2)) \setminus \big((M_1 \times \{Q'\}) \cup (\{Q'\} \times L_2)\big)$ would have $X \in L \cap M_1$, $Q' \in M_1 \cap L_2$, $Z \in L_2 \cap M$, $P \in M \cap L$ — **a non-degenerate 4-cycle $(L, M_1, L_2, M)$**, which does not exist because $\mathcal{L}_0$ is $C_4$-free!
   - Thus on $M_1 \times L_2 \cong \mathbb{F}_q^2$, $Q|_{M_1 \times L_2}(s, t)$ is merely divisible by $s^{m_3} t^{m_3}$ of degree $2 m_3 < 2 m \ll d \approx \alpha_8 q m$, imposing zero obstruction to $Q \not\equiv 0$!
   - Any other affine line $\Lambda \subset \mathbb{F}_q^8$ generically intersects $\mathcal{E}_{RB}$ in $\approx \frac{1}{4}\delta_0^2 q$ points, which is strictly below the propagation threshold $\alpha_8 q \approx 2^{-1/4}\delta_0^{1/4} q$ ($\delta_0^2 \ll \delta_0^{1/4}$).

### 3.2 Symmetric, Anti-Symmetric, and Inhomogeneous Tournament Encodings

- **Symmetric ($\mathcal{S}_d = \{Q(Y,X) = Q(X,Y)\}$) and Anti-Symmetric ($\mathcal{A}_d = \{Q(Y,X) = -Q(X,Y)\}$) Subspaces:** Both subspaces have dimension $\frac{1}{2}\binom{d+8}{8}(1 + O(1/d))$. Since $(X, Y) \in \mathcal{E}_{RB} \implies (Y, X) \notin \mathcal{E}_{RB}$ and $X \ne Y$, imposing $\operatorname{mult}(Q, (X, Y)) \ge m$ on $\mathcal{E}_{RB}$ imposes $|\mathcal{E}_{RB}|\binom{m+7}{8}$ homogeneous linear equations on $\mathcal{S}_d$ (or $\mathcal{A}_d$). By homogeneous linear algebra, nonzero symmetric and anti-symmetric polynomials exist at $\frac{d}{q m} \approx (2 \cdot \frac{1}{4}\delta_0^2)^{1/8} = 2^{-1/8}\delta_0^{1/4} \ll 1$, automatically vanishing on **both** $\mathcal{E}_{RB}$ and $\mathcal{E}_{BR}$ without contradiction.
- **Inhomogeneous Separation ($\operatorname{mult}(Q - 1, \cdot) \ge m$ on $\mathcal{E}_{RB}$, $\operatorname{mult}(Q, \cdot) \ge m$ on $\mathcal{E}_{BR}$):** When $d < (1 - o(1)) \frac{1}{2} q m$, propagation on $L_1 \times M_1$ ($L_1 \cap M_1 = \{P\}$) forces $Q(P, P) = 1$, while propagation on $M_2 \times L_2$ ($M_2 \cap L_2 = \{P\}$) at any vertex $P$ with $d_R(P), d_B(P) \ge 1$ forces $Q(P, P) = 0$. Hence the inhomogeneous linear system $A c = b$ is **always inconsistent** ($\operatorname{rank}[A \mid b] = \operatorname{rank}(A) + 1$) on *every* connected Red–Blue line family — including 100% $C_4$-free `flat_weak_sidon` (verified in Module 3A) — because of row dependencies along product planes, yielding zero contradiction against $C_4$-freeness.
- **Meta-Obstruction:** Homogeneous vanishing $I_{d, m}(\mathcal{E}_{RB}) \ne \{0\}$ at $\frac{d}{qm} \approx 2^{-1/4}\delta_0^{1/4}$ holds even if $\mathcal{L}$ is $C_4$-rich `Monster A` subsampled to $\delta_0 q^4$ lines (since $|\mathcal{E}_{RB}| \le \frac{1}{2}\delta_0^2 q^8$ still holds!). Thus no existence/propagation argument on $I_{d, m}(\mathcal{E}_{RB})$ alone can distinguish $C_4$-free families from `Monster A`.

### 3.3 Explicit Closed-Form 8-Variable Multiplicity Witness on `flat_weak_sidon`

On `flat_weak_sidon` (odd $q$), lines of slope $u \in \mathbb{F}_q$ are $\{(t, u t + b, u^2 t + z_0, b t + w_0) : t \in \mathbb{F}_q\}$. Eliminating the intersection midpoint $P$ between a Red line of slope $u \in S_R$ through $X$ and a Blue line of slope $v \in S_B$ ($u \ne v$) through $Y$ yields $p_1 = \frac{v y_1 - u x_1 - (y_2 - x_2)}{v - u}$ and the exact quadratic polynomial:
$$
E_4^{(u, v)}(X, Y) := (v - u)(y_4 - x_4) - (y_2 - v y_1)\big(u(x_1 - y_1) + y_2 - x_2\big) + (x_2 - u x_1)\big(v(x_1 - y_1) + y_2 - x_2\big).
$$
For any partition $S_{\mathrm{Sidon}} = S_R \sqcup S_B$ with $|S_R| = |S_B| = k \le \frac{1}{4}\sqrt{q}$ ($2k q^3 \asymp \frac{1}{2}q^{7/2}$ $C_4$-free lines), the explicit polynomial
$$
Q(X, Y) := \prod_{(u, v) \in S_R \times S_B} \big(E_4^{(u, v)}(X, Y)\big)^m
$$
has $\deg Q = 2 k^2 m \le \frac{1}{8} q m < (q - 1) m$, satisfies $\operatorname{mult}(Q, (X, Y)) \ge m$ at $100\%$ of $(X, Y) \in \mathcal{E}_{RB}$, and is nonzero on almost all of $\mathcal{E}_{BR}$ (verified at $100\%$ non-vanishing on $\mathcal{E}_{BR}$ for $k = 1, m = 2$ across $q \in \{3, 5, 7\}$ in Module 3B).

---

## 4. Mechanism 2: Croot–Lev–Pach Slice-Rank & Polynomial Matrix Rank on Line-Space $\mathbb{F}_q^6$

### 4.1 Exact Quadratic Wedge Criterion & Bilinear Rank in $\mathbb{F}_q^6$

Parameterize non-vertical lines in $\mathbb{F}_q^4$ as $\ell = (a, b) \in \mathbb{F}_q^3 \times \mathbb{F}_q^3 = \mathbb{F}_q^6$, representing $\{t \mapsto (t, a t + b)\}$. Because parallel lines ($a = a'$) never intersect finitely, partitioning slopes randomly into disjoint sets $A_R \sqcup A_B = \mathbb{F}_q^3$ preserves $\frac{1}{2}$ of all finite intersections in expectation while guaranteeing $a - a' \ne 0$ for all $(\ell, \ell') \in \mathcal{L}_R \times \mathcal{L}_B$.

**Proposition 4.1.** *For $\ell = (a, b)$ and $\ell' = (a', b')$ in $\mathbb{F}_q^6$ with $a \ne a'$, $\ell$ and $\ell'$ intersect at a finite point in $\mathbb{F}_q^4$ if and only if $W(\ell, \ell') := (b' - b) \times (a - a') = (0, 0, 0)$ in $\mathbb{F}_q^3$. Each component $W_j(\ell, \ell')$ is a quadratic polynomial of exact bilinear rank $6$ over $\mathbb{F}_q$, and the exact $\{0, 1\}$-valued intersection indicator over $\mathbb{F}_q$ is*
$$
J(\ell, \ell') = \prod_{j=1}^3 \Big(1 - W_j(\ell, \ell')^{q - 1}\Big), \qquad \deg J = 6(q - 1).
$$

### 4.2 The Double Barrier Against Slice-Rank Breaking $q^4$

1. **6D Ambient-Space Inflation ($\Theta(q^6) \gg q^4$):** Every monomial $m_1(\ell) m_2(\ell')$ in $J(\ell, \ell')$ has $\deg_\ell + \deg_{\ell'} \le 6(q - 1)$, so $\min(\deg_\ell, \deg_{\ell'}) \le 3(q - 1)$. Reducing individual coordinates modulo $z^q - z$ in **6 variables** $\ell \in \mathbb{F}_q^6$ yields the slice-rank upper bound
   $$
   \operatorname{slice-rank}(J) \le 2 \cdot \#\left\{\alpha \in \{0, \dots, q - 1\}^6 : \sum_{i=1}^6 \alpha_i \le 3(q - 1)\right\} = q^6 + \Theta(q^5) \gg q^4,
   $$
   which is $q^2$ times weaker than the trivial geometric point-space factorization $M_{RB} = N_R N_B^T$ ($\operatorname{rank}(M_{RB}) \le |\mathbb{F}_q^4| = q^4$, verified across all 12 family-field pairs in Module 4A). For the 4-line cycle tensor $T(\ell_1, \ell_2, \ell_3, \ell_4) = J(\ell_1, \ell_2) J(\ell_2, \ell_3) J(\ell_3, \ell_4) J(\ell_4, \ell_1)$, total degree is $24(q - 1)$, giving threshold $\frac{24(q-1)}{4} = 6(q - 1)$ (100% of $\{0, \dots, q-1\}^6$).

2. **Theorem 4.2 (Fixed-Dimension $q \to \infty$ Fermat-Exponent Volume Barrier in $\mathbb{F}_q^4$).** *Let $d = 4$ be fixed and let $q \to \infty$ (in particular over prime fields $q = p \to \infty$). Any slice-rank / multi-slice-rank indicator built over $\mathbb{F}_q$ from $r \ge 1$ polynomial equations $E_1 = \dots = E_r = 0$ ($\deg E_s \ge 1$) on $k$ points in $\mathbb{F}_q^4$ via Fermat's identity $\prod_{s=1}^r (1 - E_s^{q - 1})$ has total degree $D \ge r(q - 1)$, per-leg degree threshold $c(q - 1)$ with $c := \frac{D}{k(q - 1)} \ge \frac{r}{k} > 0$, and reduced monomial slice-rank bound*
   $$
   B_{4, k}(c; q) = k \cdot \#\left\{\alpha \in \{0, \dots, q - 1\}^4 : \sum_{i=1}^4 \alpha_i \le c(q - 1)\right\} = \big(k \operatorname{Vol}_4(c) + O(q^{-1})\big)\, q^4 = \Theta_{r, k}(q^4),
   $$
   *where $\operatorname{Vol}_4(c) = \operatorname{Vol}(\{u \in [0, 1]^4 : u_1 + u_2 + u_3 + u_4 \le c\}) \ge \frac{\min(c, 1)^4}{24} > 0$.*

   In sharp contrast to the Cap-Set regime ($q$ fixed, $n \to \infty$), where $\operatorname{Vol}_n(c) q^n = (c_q)^n = o(q^n)$, in **fixed dimension $d = 4$ as $q \to \infty$** the slice-rank method cannot give $o(q^4)$ even for 3-AP ($x + y - 2z = 0$, $r = 4, k = 3, c = 4/3 \implies 3 \operatorname{Vol}_4(4/3) q^4 = \frac{7}{18} q^4 \approx 0.38889\, q^4$) or even for a hypothetical **single linear equation** on 4-tuples ($r = 1, k = 4, c = 1/4 \implies 4 \operatorname{Vol}_4(1/4) q^4 = \frac{1}{1536} q^4$, verified up to $q = 257$ in Module 4B). Furthermore, any single-direction endpoint reduction $f_{v, s}$ ([main path](../notes/conlon_main_path.md) §4) admits an explicit combinatorial model of size $q^3 \lfloor q/2 \rfloor = \Theta(q^4)$ satisfying simultaneous disjointness across all $s \in \mathbb{F}_q^*$.

---

## 5. Mechanisms 3 & 4: Stepanov Frobenius Auxiliary Polynomials & Guth–Katz 4D/6D Partitioning

### 5.1 Stepanov Frobenius Subspaces Are Strictly Dominated by Full DKSS Spaces

Over prime fields $\mathbb{F}_p$, a Stepanov auxiliary polynomial $\Phi(x) = \sum_{|\mathbf{e}| \le d_1} A_{\mathbf{e}}(x) (x_1^p)^{e_1}\cdots (x_4^p)^{e_4}$ ($\deg A_{\mathbf{e}} \le d_0 < p$) satisfies $((x^p)^{\mathbf{e}})^{(\gamma)} \equiv 0$ for $1 \le |\gamma| < p$ and restricts along a flat line $P_0 + t a$ to formal univariate degree $\le d_0 + p d_1$ (since $(P_{0, i} + t a_i)^p = P_{0, i} + a_i t^p$). However, $\Phi$ is simply a linear subspace of $\mathbb{F}_p[x_1, x_2, x_3, x_4]_{\le d_0 + p d_1}$ of dimension
$$
\binom{d_0 + 4}{4}\binom{d_1 + 4}{4} \le \frac{1}{24} \binom{d_0 + p d_1 + 4}{4}.
$$
Unlike Weil-bound problems where the target set $S$ is defined a priori by a low-degree algebraic equation $f(x)^{(p-1)/2} = 1$, for an arbitrary combinatorial line family $\mathcal{L}$ vanishing on $F_X$ must be imposed by linear parameter counting, so the full DKSS polynomial space strictly dominates Stepanov's subspace at the identical formal degree threshold $d = d_0 + p d_1$ (verified in Module 5A: at $q=5, d=6$, full DKSS nullity is $96$ versus Stepanov nullity $0$).

### 5.2 Guth–Katz Algebraic Incidence Elimination in $\mathbb{F}_q^4$ and Line-Space $\mathbb{F}_q^6$

1. **4D Point-Space Saturation:** In Guth–Katz over $\mathbb{R}^3$ (or sparse lines $M \ll q^2$ in $\mathbb{F}_q^3$), the lines occupy a zero-density subset of ambient space. In $\mathbb{F}_q^4$ with $M = \delta q^4$ lines, the point union $\bigcup_{L \in \mathcal{L}} L$ has $\Theta_\delta(q^4)$ points (and $100\%$ of $\mathbb{F}_q^4$ on point-regular spread families, Module 5B), so **zero** nonzero polynomial in $\mathbb{F}_q[x_1, x_2, x_3, x_4]$ of individual degree $< q$ vanishes on $\bigcup_{L \in \mathcal{L}} L$. Subsampling $\mathcal{L}$ down to $M' = \varepsilon q^3$ lines allows a degree-$O(\varepsilon^{1/4} q)$ hypersurface in $\mathbb{F}_q^4$, **but $C_4$-free families of size $q^{7/2} \gg \varepsilon q^3$ genuinely exist** (`flat_weak_sidon`), so no contradiction can exist at scale $O(q^3)$!
2. **6D Line-Space Complete Intersections:** Viewing $\mathcal{L}$ as $\delta q^4$ points in $\mathbb{F}_q^6$, choosing minimal-degree $P_1 \in I(\mathcal{L}) \setminus \{0\}$ ($\deg P_1 = d_1 \le (720\delta)^{1/6} q^{2/3}$) and quotienting $\mathbb{F}_q[a, b]_{\le D_2} / (P_1)$ yields a second coprime polynomial $P_2 \in I(\mathcal{L}_1)$ on a dense irreducible component with $d_2 = O(\delta^{1/5} q^{4/5})$ and Bezout degree $\deg(Z(P_1) \cap Z(P_2)) \le d_1 d_2 = O(\delta^{1/3} q^{4/3})$. However:
   - This bound uses **zero** line-incidence geometry — it holds identically for an arbitrary random subset $S \subset \mathbb{F}_q^6$ of size $\delta q^4$ and for $C_4$-rich `Monster A` ($|\mathcal{L}| = q^4$, which lies in a degree-$1$ codimension-$2$ linear subspace $a_3 = a_1 + b_2,\ b_3 = 2 b_1 + a_2$, Module 5B).
   - Restricting $P_1$ to a point-star 3-plane $\Sigma_X = \{(a, y - x_0 a) : a \in \mathbb{F}_q^3\} \subset \mathbb{F}_q^6$ gives a 3-variable polynomial of degree $O(q^{2/3})$ vanishing at $d_{\mathcal{L}}(X) \asymp \delta q$ points, whereas $\binom{O(q^{2/3}) + 3}{3} \asymp q^2 \gg \delta q$, so no star propagation occurs.
   - At Bezout degree $O(q^{4/3}) \gg q^{1/2}$, Lang–Weil error terms $O((d_1 d_2)^2 q^{7/2}) = O(q^{37/6}) \gg q^4$ blow up completely, preventing algebraic decomposition into bounded-degree host surfaces.

---

## 6. Conclusion & Verification Summary

All assertions and counterexamples above are constructively verified in [`../experiments/probe_oneshot_polynomial_method.py`](../experiments/probe_oneshot_polynomial_method.py) (`python3 experiments/probe_oneshot_polynomial_method.py --self-test`, runtime $2.26\text{ s}$, `EXIT 0`):
- **Flat vs Curved Litmus (Module 1):** Univariate degree $1$ vs $3$ (for $q \ge 4$) and exact Hasse–Schmidt propagation `rank_delta == 0` (flat) vs `rank_delta == 1` (curved Wenger) across $q \in \{3, 4, 5, 7\}$, including $m = \operatorname{char}(\mathbb{F}_q)$.
- **4D DKSS & Split-Quadric Counterexample (Module 2):** Surviving polynomials in $I_{d, m}(F_X) \setminus \{0\}$ across all 16 $(q, \text{family})$ pairs, plus exact verification of $H_{\mathrm{split}}(x) = x_1 x_2 - x_3 x_4$ achieving $|F_0| = |G_0| = \frac{1}{2}q(q-1)(q^2-1)$, $F_0 \cap G_0 = \emptyset$, and $\frac{1}{2}q(q^2-1)$ projective directions at $q \in \{3, 5, 7\}$.
- **8D $(X, Y)$ Multiplicity, Anti-Symmetry, & Explicit Witness (Module 3):** Survival of general, symmetric, and anti-symmetric 8D polynomials on $\mathcal{E}_{RB}$, inconsistency of inhomogeneous $Q=1/0$ separation via $(P, P)$, and $100\%$ multiplicity-$2$ vanishing on $\mathcal{E}_{RB}$ with $100\%$ non-vanishing on $\mathcal{E}_{BR}$ for $Q(X, Y) = (E_4^{(u, v)}(X, Y))^2$ on `flat_weak_sidon`.
- **6D Line-Space Slice-Rank & 4D Volume Barrier (Module 4):** Exact match of $J(\ell, \ell') = \prod_{j=1}^3(1 - W_j^{q-1})$ ($\operatorname{rk}(W_1) = 6$), $\operatorname{rk}(M_{RB}) \le q^4 \ll q^6$, and numerical convergence of fixed-dimension $d=4$ Fermat slice-rank bounds to $\frac{7}{18} q^4$ (3-AP) and $\frac{1}{1536} q^4$ (1 linear 4-cycle equation).
- **Stepanov & Guth–Katz 4D/6D (Module 5):** Strict nullity dominance of full DKSS over Stepanov Frobenius subspaces, $100\%$ 4D point saturation on spreads, and low-degree 6D vanishing ideals shared by $C_4$-free spreads and $C_4$-rich `Monster A`.

**Final Binary Verdict:** **NO** — None of the four one-shot finite-field polynomial-method mechanisms (Dvir/DKSS Multiplicities in 4D or 8D, Stepanov Frobenius polynomials, Guth–Katz 4D/6D partitioning, or Croot–Lev–Pach Slice-Rank) breaks the $q^4$ barrier for general $C_4$-free line families in $\mathbb{F}_q^4$.
