# Problem Landscape: $k = 4$ Girth Conjecture & Conlon's Conjecture

> 2026-12-16 更新见[研究索引](conlon_audit.md)。下文第 5 节是早期路线分类，部分状态和上界已修订。

## 1. Exact Definitions

### Erdős Girth Conjecture ($k=4$)
Let $\operatorname{ex}(n, \{C_3, C_4, \dots, C_8\})$ be the maximum number of edges in an $n$-vertex graph of girth $\ge 9$.
Since every graph contains a bipartite subgraph with at least half its edges, up to constant factors this is equivalent to
$$\operatorname{ex}(n, \{C_4, C_6, C_8\})$$
for bipartite graphs (girth $\ge 10$).

- **Upper bound:** $\operatorname{ex}(n, C_8) = O(n^{5/4})$ (Bondy–Simonovits, 1974), and Moore bound gives $\operatorname{ex}(n, \{C_3,\dots,C_8\}) \le \left(\frac{1}{2} + o(1)\right) n^{5/4}$ (and $\approx 2^{-5/4} n^{5/4}$ for bipartite graphs).
- **Best known lower bound:** $\Omega(n^{6/5})$ (generalized hexagons $H(q)$ give bipartite girth $12$ with $n = 2(q^5 + \dots + 1)$ vertices and $(q+1)n/2 \approx c n^{6/5}$ edges; Lazebnik–Ustimenko–Woldar $CD(k,q)$ also gives exponent $1 + \frac{2}{3(4)-2} = \frac{6}{5}$ at $k=4$).

### Conlon's Conjecture 1 (2021)
Let $\mathcal{L}$ be a set of affine lines in $\mathbb{F}_q^4$.
- A **$C_3$ of lines** (triangle) is three distinct lines $\ell_1, \ell_2, \ell_3 \in \mathcal{L}$ whose pairwise intersections $p_1 = \ell_1 \cap \ell_2$, $p_2 = \ell_2 \cap \ell_3$, $p_3 = \ell_3 \cap \ell_1$ are three distinct points.
- A **$C_4$ of lines** (quadrilateral) is four distinct lines $\ell_1, \ell_2, \ell_3, \ell_4 \in \mathcal{L}$ such that $p_i = \ell_i \cap \ell_{i+1}$ (mod 4) are four distinct points. (Note: opposite lines $\ell_1, \ell_3$ or $\ell_2, \ell_4$ may or may not intersect.)

**Conjecture (Conlon, 2021):** If $\mathcal{L}$ is a set of affine lines in $\mathbb{F}_q^4$ with no $C_4$ of lines, then $|\mathcal{L}| = o(q^4)$ as $q \to \infty$.

**Stronger/related girth-10 question:** What is the maximum $|\mathcal{L}|$ with neither $C_3$ nor $C_4$ of lines?

---

## 2. Why Classical Algebraic Constructions Break at $k = 4$

### 2.1 Geometric View of Wenger Graphs $W_k(q)$ (Conlon, 2021)
In $\mathbb{F}_q^k$, let $D = \{ v(t) = (1, t, t^2, \dots, t^{k-1}) : t \in \mathbb{F}_q \}$ be the directions on the moment curve, and let $\mathcal{L}$ be ALL affine lines with direction in $D$.
- $|\mathcal{L}| = q \cdot q^{k-1} = q^k$, $|P| = q^k$, edges $= q^{k+1} = \Theta(N^{1+1/k})$.
- A $C_r$ of lines with vertices $p_1, \dots, p_r$ and directions $v(t_1), \dots, v(t_r)$ satisfies:
  $$\sum_{i=1}^r \lambda_i v(t_i) = 0, \qquad \lambda_i \in \mathbb{F}_q^\times, \quad t_i \ne t_{i+1} \pmod r.$$
- Since any $\le k$ vectors in $D$ are linearly independent, if $r \le k$ or if at most $k$ distinct directions appear, every direction appearing in the sum must appear with total coefficient $0$, hence **at least twice**.
  - $k = 2, r = 2$ ($C_4$): two lines can't meet twice.
  - $k = 3, r = 3$ ($C_6$): 3 edges cannot have every used direction appear $\ge 2$ times. Works!
  - $k = 5, r = 5$ ($C_{10}$): 5 edges cannot have every used direction appear $\ge 2$ times without some direction appearing $\ge 3$ times, which in a 5-cycle forces two adjacent edges to share a direction ($t_i = t_{i+1}$), contradiction! Works!
  - **$k = 4, r = 4$ ($C_8$):** A **parallelogram** uses $t_1 = t_3 \ne t_2 = t_4$ with $\lambda_1 + \lambda_3 = 0$, $\lambda_2 + \lambda_4 = 0$! This satisfies all conditions regardless of linear independence of $D$.

### 2.2 Feit–Higman Theorem (1964)
For generalized $m$-gons (bipartite graphs of girth $2m$ and diameter $m$ with uniform degrees $(s+1, t+1)$ where $s, t \ge 2$):
- Finite generalized $m$-gons exist **only** for $m \in \{3, 4, 6, 8\}$ (Wait: for $s = t$, only $m \in \{3, 4, 6\}$, corresponding to girth $6, 8, 12$, i.e., $k = 2, 3, 5$; generalized octagons $m = 8$, girth $16$, exist only with $2st$ a square, e.g., $s = q, t = q^2$, giving $\Theta(n^{1 + 1/9})$ rather than $n^{1 + 1/7}$!).
- In particular, **no finite generalized pentagon ($m = 5$, girth $10$, $k = 4$) exists**!

---

## 3. Structural Anatomy of $C_4$ of Lines in $\mathbb{F}_q^4$

A $C_4$ of lines $(\ell_1, \ell_2, \ell_3, \ell_4)$ with distinct vertices $p_1, p_2, p_3, p_4$ spans an affine subspace $\operatorname{aff}(p_1, p_2, p_3, p_4)$ of dimension **2 or 3**:
1. **Planar $C_4$ (dim 2):** All 4 lines lie in a single affine 2-plane $\Pi \subset \mathbb{F}_q^4$.
   - *Subcase 1a:* Parallelogram ($\ell_1 \parallel \ell_3$ and $\ell_2 \parallel \ell_4$).
   - *Subcase 1b:* Trapezoid or general quadrilateral in $\Pi$.
2. **Skew $C_4$ (dim 3):** The 4 vertices are affinely independent and span an affine 3-space $H \subset \mathbb{F}_q^4$.

### Basic Counting Scales when $|\mathcal{L}| = c q^4$
- Points in $\mathbb{F}_q^4$: $q^4$.
- Average point degree $d(p) = |\{\ell \in \mathcal{L} : p \in \ell\}|$: $c q$.
- Intersecting pairs of lines (cherries / wedges):
  $$W = \sum_{p \in \mathbb{F}_q^4} \binom{d(p)}{2} \ge q^4 \binom{cq}{2} = \left(\frac{c^2}{2} - o(1)\right) q^6.$$
- Total affine 2-planes in $\mathbb{F}_q^4$:
  $$\#(\text{2-planes}) = q^2 \begin{bmatrix} 4 \\ 2 \end{bmatrix}_q = q^2 (q^2 + 1)(q^2 + q + 1) = (1 + o(1)) q^6.$$
- **Key coincidence:** The number of intersecting line pairs $W = \Theta(c^2 q^6)$ is on the **exact same order** as the number of affine 2-planes in $\mathbb{F}_q^4$!
- Moreover, for each 2-plane $\Pi$, let $m(\Pi) = |\mathcal{L} \cap \Pi|$ and let $w(\Pi)$ be the number of intersecting pairs of lines in $\mathcal{L} \cap \Pi$.
  - Every intersecting pair determines a **unique** 2-plane $\Pi$, so $\sum_{\Pi} w(\Pi) = W \ge \frac{c^2}{2} q^6$.
  - What is the maximum of $w(\Pi)$ (and $m(\Pi)$) inside a single 2-plane $\Pi \cong \mathbb{F}_q^2$ without creating a planar $C_4$ of lines?
    - A pencil of parallel lines: $m \le q$, $w = 0$.
    - A star through one point $p_0 \in \Pi$: $m \le q+1$, $w = \binom{m}{2} \le \binom{q+1}{2}$.
    - A star through $p_0$ plus ONE line $\ell^*$ not through $p_0$: still no $C_4$ of lines! (Any 4-cycle must use $\ell^*$ and 3 star lines, impossible since all star lines meet at $p_0$.)
    - Two lines not through $p_0$ plus $\ge 2$ lines through $p_0$ not passing through their intersection $\implies$ creates a $C_4$ of lines!
  - **Wait:** Notice that a star of size $s$ in $\Pi$ can contribute $\binom{s}{2}$ wedges, and we only need $\sum_\Pi w(\Pi) = \Theta(q^6)$, which is possible even if only $\Theta(q^4)$ 2-planes each have a star of size $\Theta(q)$ — OR if $\Theta(q^6)$ 2-planes each have $O(1)$ intersecting lines!

---

## 4. Candidate Research Tracks

### Track A: Attacking Conlon's Conjecture 1 (Upper Bound $|\mathcal{L}| = o(q^4)$)
1. **Hyperplane / 3-space slicing:** Every skew $C_4$ lies in a unique 3-space $H \cong \mathbb{F}_q^3$. Count lines per 3-space and analyze the $C_4$-of-lines-free problem in $\mathbb{F}_q^3$ first!
   - *Warm-up problem:* What is the maximum number of lines in $\mathbb{F}_q^3$ with no $C_4$ of lines? (Trivially $O(q^{3})$? Wait: in $\mathbb{F}_q^3$, $N = q^3$ points, a $C_8$-free incidence graph has $O(N^{5/4})$ edges, wait: $q |\mathcal{L}| \le O((q^3 + |\mathcal{L}|)^{5/4})$ gives $|\mathcal{L}| = O(q^{11/4})$? Let's check: if $|\mathcal{L}| = q^\alpha$ with $\alpha \le 3$, edges $= q^{\alpha+1} \le O((q^3)^{5/4}) = O(q^{15/4}) \implies \alpha \le 11/4$! Even better, Zarankiewicz / Naor–Verstraëte asymmetric $C_8$-free bound!)
   - Wait: can we get a much tighter bound in $\mathbb{F}_q^3$, and relate $\mathbb{F}_q^4$ to $\mathbb{F}_q^3$ via projections / hyperplane sections?
2. **Direction-set structure:** Partition $\mathcal{L}$ by direction $d \in \mathbb{P}^3(\mathbb{F}_q)$ ($q^3+q^2+q+1$ directions).
   - If $|\mathcal{L}| = c q^4$, the average number of parallel lines per direction is $\approx c q$.
   - Two directions $d_1 \ne d_2$ determine a parallel family of 2-planes $\Pi + x$ spanned by $\langle d_1, d_2 \rangle$. Inside each such 2-plane, forbidding **parallelograms** alone means the bipartite graph between lines of direction $d_1$ and lines of direction $d_2$ lying in $\Pi + x$ is **$K_{2,2}$-free**? Wait: EVERY line of direction $d_1$ in $\Pi+x$ intersects EVERY line of direction $d_2$ in $\Pi+x$!
   - **WAIT A SECOND!** Read that again!!
     In any affine 2-plane $\Pi$ spanned by $d_1, d_2$: if $\mathcal{L} \cap \Pi$ contains $\ge 2$ lines of direction $d_1$ AND $\ge 2$ lines of direction $d_2$, those 4 lines AUTOMATICALLY form a parallelogram (a $C_4$ of lines)!!
   - Therefore, for EVERY pair of directions $(d_1, d_2)$ and EVERY 2-plane $\Pi$ parallel to $\langle d_1, d_2 \rangle$:
     $$\min\big(|\mathcal{L}_{d_1} \cap \Pi|,\; |\mathcal{L}_{d_2} \cap \Pi|\big) \le 1!$$
   - Let's check how strong this parallelogram-free constraint alone is! (Notice: for each direction $d$, the set of lines $\mathcal{L}_d$ is a subset $S_d \subset \mathbb{F}_q^4 / \langle d \rangle \cong \mathbb{F}_q^3$ of average size $\approx c q$. Projecting along $d_2$ maps $S_{d_1}$ to $\mathbb{F}_q^4 / \langle d_1, d_2 \rangle \cong \mathbb{F}_q^2$. The parallelogram-free condition says: in $\mathbb{F}_q^2$, the fibers of $S_{d_1}$ and $S_{d_2}$ that have size $\ge 2$ MUST BE DISJOINT!)
3. **Graph / Hypergraph removal & regularity:** Does the algebraic / affine structure force supersaturation of $C_4$ of lines via additive combinatorics / Fourier analysis over $\mathbb{F}_q^4$?

### Track B: Constructive & Computational Exploration
1. Compute exact / near-exact maxima for small $q$ ($q = 2, 3, 4, 5$) in $\mathbb{F}_q^3$ and $\mathbb{F}_q^4$ for:
   - No $C_4$ of lines (Conlon's Conjecture 1),
   - No parallelogram of lines (isolation test!),
   - Neither $C_3$ nor $C_4$ of lines (girth $\ge 10$ incidence graph).
2. Test non-linear algebraic varieties (curves, quadrics, Veronese/Segre varieties, group-theoretic Cayley / coset / Lie-type constructions) to check if $\Omega(n^{6/5 + \varepsilon})$ is reachable for girth $\ge 9$ or $C_8$-free graphs.

---

## 5. Current Four-Region Frontier Status (2026-12-16)

Under the Route A v7 / v10 + Route B v2 / v3 decomposition of Conlon's Conjecture 1 ($M_4(q) = o(q^4)$):

1. **Region I ($\ge 3$ dense $q^3$-kernels):** **CLOSED** ($O(q^{3.9})$, Route A v7 Loomis–Whitney).
2. **Region III (2-plane concentration):** **CLOSED** ($O(q^{5 - 1/1600})$ excess flags across all prime powers $q = p^k$, Route A v10).
3. **Region II (Two $q^3$-kernels $\iff$ Two-Kernel Host $\mathcal{H}_{F(m,b),\, G(m,b)}$):**
   - **Closed subfamilies:** All conical/sub-quadratic direction surfaces (`Theorem II.1`), all polynomial hosts $\mathcal{H}_{m^2,b}, \mathcal{H}_{m^2,mb}, \mathcal{H}_{m^2,b^2}, \mathcal{H}_{m^3,b}$, **all-characteristic degree-free quadratic-partner hosts $\mathcal{H}_{\alpha m^2+\beta m+\gamma,\, g(b)}$ (and 7-parameter $\mathrm{AGL}_4$ orbit) for completely arbitrary unknown $g : \mathbb{F}_q \to \mathbb{F}_q$** (`Theorem 2.2`, $O(q^{15/4})$ in char 2, $O(q^{31/8})$ in odd char), char-2 $\mathcal{H}_{g(m),\, \alpha b^2+\beta b+\gamma}$ (`Theorem 2.3`, $O(q^{31/8})$), **all-characteristic bivariate additive-slope + dual-arbitrary-intercept hosts $\mathcal{H}_{A_1(m)+g_1(b),\, A_2(m)+g_2(b)}$** and oblique/reciprocal $\mathrm{AGL}_4$ orbits (`Theorem 2.4`, $O(p^{d/2}q^{15/4})$), and sublinear-range hosts $|\operatorname{Im}(g)| = o(q)$ (`Theorem 2.1`, $|E| \le 5|\operatorname{Im}(g)|q^3$).
   - **Exact remaining Region II wall:** Non-quadratic/non-additive arbitrary separable hosts $\mathcal{H}_{f(m),\, g(b)}$ (where Proposition 2.6's $(\frac{1}{2}-o(1))p^4$ Half-Domain Barrier proves $\ge 3$-intercept coupling through $g$ is mandatory) and genuinely non-separable arbitrary bivariate hosts $\mathcal{H}_{F(m,b),\, G(m,b)}$.
4. **Region IV (Dispersed directions, Route 1):**
   - **Closed subfamilies & structural reductions:** All polynomial $P_H = 0$ 3D congruences (`Theorem B.1` & `Theorem 1.5`, $\Delta \ge 4$), all $\mathrm{PGL}_4(\mathbb{F}_q)$ projective images of the bilinear model $\mathcal{B}_q$ and Twisted Cubic $\mathcal{T}_q$ (`Theorem 1.4`), all degree-free separable arbitrary-function 3D congruences $\mathcal{L}_{f,g}(\Omega)$ (`Theorem 1.3`, $M_H = O(q^{8/5} + \Delta^{1/3}q^{4/3}) = o(q^2)$), and **unconditional 4D slice extraction with sublinear midpoint degree $d_{\mathcal{S}_H}(X) = O_\delta(q^{1-1/3200}) = o(q)$** (`Theorem 1.2`, eliminating the Half-Star/Spread counterexample $\mathcal{L}_{\mathrm{HS}}$ of `Proposition 1.1`).
   - **Exact remaining Region IV wall:** Prove Corrected 3D Gate B ($M_H = O(q^2),\ C_4 = 0,\ P_H = o(q^3),\ d_{L,H} = O(q),\ d_H(X) = o(q) \implies W_2^{\mathrm{skew,uniq}}(G_H^*) = o(q^4)$) for non-separable non-algebraic $\mathbf{F} : \Omega \to \mathbb{F}_q^2$, and close the 4D Regime I ($O(q^2)$ global directions) cross-slice bridge.
