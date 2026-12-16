# Small Targets Report: Exact $O(q^{9/4})$ Bound in $\mathbb{F}_q^3$ & Small-$q$ Diagnostics in $\mathbb{F}_q^4$

> **更新**　允许三角形的三维问题已有[分层计数推导](conlon_path_bounds.md)，将上界改进为 $O(q^2)$。

Date: 2026-12-15. Self-contained proof and verified computational diagnostics.

---

## 1. Main Theorems in $\mathbb{F}_q^3$ (Small Target 1)

Let $M_3(q)$ denote the maximum size of a set $\mathcal{L}$ of affine lines in $\mathbb{F}_q^3$ containing no $C_4$ of lines (four distinct lines $\ell_1, \ell_2, \ell_3, \ell_4$ intersecting cyclically at four distinct points). Let $M_3^{\mathrm{g10}}(q)$ denote the maximum size when triangles ($C_3$ of lines) are also forbidden (girth $\ge 10$ in the point-line incidence graph).

Previously, symmetric Bondy–Simonovits gave $M_3(q) = O(q^{11/4})$ (used in Route A v1 §3.3), and asymmetric Naor–Verstraëte / primal 2-path counting gives $M_3(q) \le (1 + o(1)) q^{5/2}$. We improve both bounds cleanly:

- **Theorem 1 (No $C_4$ of lines in $\mathbb{F}_q^3$):**
  $$M_3(q) \le \big(2^{3/4} + o(1)\big)\, q^{9/4} \approx 1.682\, q^{9/4}.$$
- **Theorem 2 (No $C_3, C_4$ of lines in $\mathbb{F}_q^3$ / girth $\ge 10$):**
  $$M_3^{\mathrm{g10}}(q) \le \left(\frac{3 + \sqrt{5}}{2} + o(1)\right) q^2 \approx 2.618\, q^2.$$
  *(More generally, any girth-$\ge 10$ bipartite graph $G = (A, B; E)$ with $|A| = N$ and uniform $B$-degree $q \ge 2$ satisfies $\frac{(q-1)^2}{N}|B| < |B|^{1/2} + (q-1)$.)*
- **Proposition 3 (Explicit Lower Bound in $\mathbb{F}_q^3$):**
  $$M_3(q) \ge 2q^2 + q, \qquad M_3^{\mathrm{g10}}(q) \ge q^2 + q + 1.$$
  *Proof:* For $M_3^{\mathrm{g10}}(q)$, take all $q^2 + q + 1$ lines through the origin $0 \in \mathbb{F}_q^3$ (a full star). For $M_3(q)$, add a regular spread of $\mathbb{P}^3(\mathbb{F}_q)$ ($q^2 + 1$ pairwise skew projective lines), deleting the unique line through $0$ and the at most one line lying in the plane at infinity; this leaves at least $q^2 - 1$ pairwise skew affine lines $\mathcal{F}$ not through $0$. Because lines in $\mathcal{F}$ are pairwise skew in $\mathbb{P}^3$, no two lie in a common 2-plane through $0$, so no $C_4$ can use $\ge 2$ lines of $\mathcal{F}$ and $2$ star lines, nor can two lines of $\mathcal{F}$ intersect. Hence $|\mathcal{L}| \ge (q^2 + q + 1) + (q^2 - 1) = 2q^2 + q$. $\square$

- **Corollary 4 (Sharpening Route A v1 §3.3):**
  In v1 §3.3 (arbitrary hyperplane complete fibers in $\mathbb{F}_q^4$), slicing a projective plane of $B$ directions into $q$ affine 3-spaces gives a 3-space with at least $Bq$ lines. Applying Theorem 1 yields $Bq = O(q^{9/4})$, i.e. $B = O(q^{5/4})$ (improving $O(q^{7/4})$).

- **Proposition 5 (Universal Heavy-Direction Bound in $\mathbb{F}_q^3$):**
  In any $C_4$-free family $\mathcal{L}$ in $\mathbb{F}_q^3$, the subset $\mathcal{H}$ of lines whose direction has multiplicity $\ge 4q$ satisfies $|\mathcal{H}| \le 10 q^2$.
  *Proof:* Let $H = |\mathcal{H}|$ and $D$ be the number of directions in $\mathcal{H}$, so $D \le H/(4q)$. In $\mathbb{F}_q^3$, each direction $a$ lies in $q(q+1)$ affine 2-planes. Planes with $t \ge 3$ lines of direction $a$ have at most $1$ transversal line (Plane Lemma), contributing $\sum t \le \sqrt{q(q+1) \cdot 3\binom{H_a}{2}} \le 2q H_a$ intersecting pairs; summing over $a$ gives $\le 2q H$. Remaining pairs (both directions $\le 2$ lines in the plane) contribute $\le 4q \binom{D}{2} \le 2q D^2$. Comparing with $2I_H \ge H^2/q - qH$ yields $H^2 \le 5q^2 H + 4q^2 D^2 \implies H \le 5q^2 + 2qD \le 5q^2 + H/2 \implies H \le 10q^2$. $\square$

---

## 2. Complete Proof of Theorems 1 and 2

Let $\mathcal{L}$ be a $C_4$-of-lines-free set of $M$ affine lines in $\mathbb{F}_q^3$. Let $I = \sum_{p \in \mathbb{F}_q^3} \binom{d(p)}{2}$ be the number of unordered intersecting pairs and $T$ the number of unordered triangles.

### Step 1: Primal 2-Path Bound on $I$
By Route A v3 §2 (Plane Lemma and exact 2-path collision identities, which hold verbatim in $\mathbb{F}_q^3$), we have $T \le I$ and
$$\big[2(q-1)^2 - 6(q-2)\big] I \le q^3(q^3 - 1) \implies I \le \left(\frac{1}{2} + o(1)\right) q^4.$$

### Step 2: Strictly-Bad Pairs and Pairwise Disjointness
Call an affine 2-plane $\Pi \subset \mathbb{F}_q^3$ **triangular** if $\mathcal{L} \cap \Pi$ contains at least one triangle. By the Plane Lemma (v3 §2), in every triangular 2-plane $\Pi$, all lines of $\mathcal{L} \cap \Pi$ except one pass through a single finite point $c(\Pi) \in \Pi$. Denote this exceptional line by $e(\Pi)$ (unique if $|\mathcal{L} \cap \Pi| \ge 4$; if $|\mathcal{L} \cap \Pi| = 3$, fix one of the three lines arbitrarily as $e(\Pi)$ and its opposite vertex as $c(\Pi)$). Let $s_\Pi = |\mathcal{L} \cap \Pi| - 1 \ge 2$ be the number of lines in $\Pi$ through $c(\Pi)$.

For an ordered intersecting pair $(u, L)$ of distinct lines in $\mathcal{L}$, let $\Pi = \operatorname{aff}(u, L)$. Call $L$ **strictly bad for $u$** if $\Pi$ is triangular and **either $L = e(\Pi)$ or $u = e(\Pi)$** (Type 1 and Type 2). Notice that if both $u$ and $L$ pass through $c(\Pi)$ (Type 3), then $L$ is **not** strictly bad for $u$.

For each $u \in \mathcal{L}$, define $\mathcal{P}_2^{\text{s-good}}(u)$ to be the set of unordered pairs $\{L_1, L_2\} \subset \mathcal{L} \setminus \{u\}$ such that:
1. $L_1$ and $L_2$ intersect $u$ at two **distinct** points $p_1 \ne p_2 \in u$, and
2. neither $L_1$ nor $L_2$ is strictly bad for $u$.

**Claim (Pairwise Disjointness):** For all distinct $u, v \in \mathcal{L}$, $\mathcal{P}_2^{\text{s-good}}(u) \cap \mathcal{P}_2^{\text{s-good}}(v) = \varnothing$.

*Proof:* Suppose $\{L_1, L_2\} \in \mathcal{P}_2^{\text{s-good}}(u) \cap \mathcal{P}_2^{\text{s-good}}(v)$ with $u \ne v$. Let $p_i = u \cap L_i$ ($p_1 \ne p_2$) and $q_i = v \cap L_i$ ($q_1 \ne q_2$). Clearly $u, L_1, v, L_2$ are four distinct lines.
- If $p_1 = q_2$, then $L_2$ shares two distinct points $p_1, p_2$ with $u$, impossible. Symmetrically $p_2 \ne q_1$.
- If $p_1, p_2, q_1, q_2$ are all distinct, then $(u, L_1, v, L_2)$ is a $C_4$ of lines, contradiction.
- Hence either $p_1 = q_1$ or $p_2 = q_2$. Without loss of generality $p_1 = q_1 = u \cap v$. Then $p_2 \ne q_2$ (else $u, v$ share $p_1, p_2$), so $\{u, v, L_2\}$ is a triangle in $\Pi = \operatorname{aff}(u, v, L_2)$. By definition of $e(\Pi)$, exactly one of $u, v, L_2$ equals $e(\Pi)$:
  - If $L_2 = e(\Pi)$, then $L_2$ is strictly bad for $u$ (Type 1), contradiction.
  - If $u = e(\Pi)$, then $L_2$ is strictly bad for $u$ (Type 2), contradiction.
  - If $v = e(\Pi)$, then $L_2$ is strictly bad for $v$ (Type 2), contradiction. $\square$

### Step 3: Bounding Strictly-Bad Pairs
In each triangular 2-plane $\Pi$, there are at most $s_\Pi$ Type 1 pairs $(u, e(\Pi))$ and at most $s_\Pi$ Type 2 pairs $(e(\Pi), L)$, totaling at most $2 s_\Pi$ strictly bad ordered pairs. Since every pair of lines through $c(\Pi)$ is an intersecting pair unique to $\Pi$, $\sum_{\Pi \text{ tri}} \binom{s_\Pi}{2} \le I$. Since $s_\Pi \ge 2 \implies s_\Pi^2 \le 4\binom{s_\Pi}{2}$, Cauchy–Schwarz over the $N_\Pi = q^3 + q^2 + q$ affine 2-planes of $\mathbb{F}_q^3$ gives
$$B_{\text{s-bad}} \le 2 \sum_{\Pi \text{ tri}} s_\Pi \le 2 \sqrt{N_\Pi \cdot 4 I} = 4 \sqrt{N_\Pi I} = \big(2\sqrt{2} + o(1)\big) q^{7/2}.$$
(When $T = 0$, $B_{\text{s-bad}} = 0$.)

### Step 4: Dual Line-to-Line 2-Path Lower Bound
For each $u \in \mathcal{L}$ and $p \in u$, let $g(u, p)$ be the number of lines $L \in \mathcal{L} \setminus \{u\}$ through $p$ that are not strictly bad for $u$. Let $G_u = \sum_{p \in u} g(u, p)$, choose $p^*(u) \in u$ maximizing $g(u, p)$, and set $s_u = G_u - g(u, p^*(u))$. Then
$$|\mathcal{P}_2^{\text{s-good}}(u)| = \sum_{\{p, p'\} \subset u} g(u, p) g(u, p') = \frac{1}{2}\!\left(G_u^2 - \sum_{p \in u} g(u, p)^2\right) \ge \frac{1}{2}\!\left(G_u^2 - g(u, p^*(u)) G_u\right) = \frac{1}{2} G_u s_u \ge \frac{1}{2} s_u^2.$$
By pairwise disjointness,
$$\frac{1}{2} \sum_{u \in \mathcal{L}} s_u^2 \le \sum_{u \in \mathcal{L}} |\mathcal{P}_2^{\text{s-good}}(u)| \le \binom{M}{2} < \frac{M^2}{2}.$$
Now form the pruned bipartite incidence graph $G^*$ by removing the single edge $(u, p^*(u))$ from each line $u \in \mathcal{L}$. Then $e(G^*) = (q - 1) M$, and for every $u \in \mathcal{L}$,
$$\sum_{p \in u \setminus \{p^*(u)\}} (d(p) - 1) \ge \sum_{p \in N_{G^*}(u)} (d_{G^*}(p) - 1).$$
Summing over all $u \in \mathcal{L}$ and applying Jensen over the $q^3$ points of $\mathbb{F}_q^3$,
$$\sum_{u \in \mathcal{L}} s_u \ge \sum_{p \in \mathbb{F}_q^3} d_{G^*}(p)\big(d_{G^*}(p) - 1\big) - B_{\text{s-bad}} \ge \frac{(q-1)^2 M^2}{q^3} - (q - 1) M - B_{\text{s-bad}}.$$
Applying Cauchy–Schwarz $\frac{1}{M}(\sum_u s_u)^2 \le \sum_u s_u^2 < M^2$ gives
$$\frac{(q-1)^2 M^2}{q^3} < M^{3/2} + (q - 1) M + B_{\text{s-bad}}.$$
- If $T = 0$ ($B_{\text{s-bad}} = 0$): dividing by $M$ gives $\frac{(q-1)^2}{q^3} M < M^{1/2} + (q-1)$, yielding $M \le \big(\frac{3+\sqrt{5}}{2} + o(1)\big) q^2$ (**Theorem 2**).
- In general ($B_{\text{s-bad}} \le (2\sqrt{2} + o(1)) q^{7/2}$): multiplying by $q$ gives $(1 - o(1)) M^2 < q M^{3/2} + q^2 M + (2\sqrt{2} + o(1)) q^{9/2}$, hence $M \le (2^{3/4} + o(1)) q^{9/4}$ (**Theorem 1**). $\square$

---

## 3. Small-$q$ Diagnostics & Lower Bounds in $\mathbb{F}_q^4$ (Small Target 2)

### Explicit Lower Bound in $\mathbb{F}_q^4$ (from Route A v1 + v5 §3)
In the v1 host $L(m,b,z_0,w_0) = (x, b+mx, z_0+m^2x, w_0+bx)$ (odd characteristic), Route A v5 §3 showed that every $C_4$ of lines uses four distinct slopes $a,b,c,d$ satisfying $b - a = d - c$, and every triple of distinct slopes is linearly independent (so $T = 0$). Restricting $m$ to a **Sidon set** $A \subset \mathbb{F}_q$ ($|A| = (1 - o(1))\sqrt{q}$, no four distinct elements with $a + d = b + c$) gives:
$$M_4(q) \ge M_4^{\mathrm{g10}}(q) \ge (1 - o(1)) q^{7/2}.$$
For $q = 5$, any $3$-element set $A \subset \mathbb{F}_5$ vacuously satisfies $R(A) = 0$, giving **$375$ affine lines** in $\mathbb{F}_5^4$ with $C_3 = C_4 = 0$ (verified by [verify_f3_theorem.py](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/verify_f3_theorem.py)).

### ILS Local Search Summary ([search_c4free.cpp](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/search_c4free.cpp))

| Space | Mode | Best $M$ | $M / q^2$ (3D) or $M / q^4$ (4D) | $M / q^{7/2}$ (4D) | Key Structural Feature |
| :--- | :--- | ---: | ---: | ---: | :--- |
| $\mathbb{F}_2^3$ | no-$C_4$ / no-$C_3,C_4$ | 11 / 10 | 2.750 / 2.500 | — | Near star+spread |
| $\mathbb{F}_3^3$ | no-$C_4$ / no-$C_3,C_4$ | 22 / 19 | 2.444 / 2.111 | — | Near star+spread |
| $\mathbb{F}_5^3$ | no-$C_4$ / no-$C_3,C_4$ | 52 / 40 | 2.080 / 1.600 | — | Full star ($d_{\max}=31$) + 21 lines (Star+Spread = 55) |
| $\mathbb{F}_7^3$ | no-$C_4$ / no-$C_3,C_4$ | 93 / 69 | 1.898 / 1.408 | — | Full star ($d_{\max}=57$) + 36 lines (Star+Spread = 105) |
| $\mathbb{F}_{11}^3$ | no-$C_4$ | 202 | 1.669 | — | Full star ($d_{\max}=133$) + 69 lines (Star+Spread = 253) |
| $\mathbb{F}_2^4$ | no-$C_4$ / no-$C_3,C_4$ | 32 / 28 | 2.000 / 1.750 | 2.828 / 2.475 | Nearly regular ($d_{\text{avg}}=4.0$, $d_{\max}=5$) |
| $\mathbb{F}_3^4$ | no-$C_4$ / no-$C_3,C_4$ | 93 / 85 | 1.148 / 1.049 | 1.989 / 1.818 | Nearly regular ($d_{\text{avg}}=3.44$, $d_{\max}=6$); Sidon-v1 = 81 |
| $\mathbb{F}_5^4$ | no-$C_4$ / no-$C_3,C_4$ | 336 / 313 | 0.538 / 0.501 | 1.202 / 1.120 | Almost all dirs (140/156), tiny $T=103$; **Sidon-v1 = 375** ($0.600 q^4$) |

### Key Takeaways Feeding into Main $o(q^4)$ Attack
1. In $\mathbb{F}_q^3$, the dual 2-path bound breaks the primal Moore bound ($q^{5/2} \to q^{9/4}$) because the incidence graph is asymmetric ($q^3$ vs $M$).
2. In $\mathbb{F}_q^4$, $M = \delta q^4$ is balanced ($q^4$ points vs $\delta q^4$ lines), so **neither** primal nor dual 2-path bounds nor hyperplane slicing alone can beat $\delta = \Theta(1)$ (the generalized pentagon barrier).
3. Numerically, $M_4(q) / q^4$ drops sharply ($2.00 \to 1.15 \to 0.60$), and already at $q = 5$ the algebraic Sidon-v1 construction ($\Theta(q^{7/2})$) beats unconstrained ILS — consistent with Conlon's Conjecture 1 ($M_4(q) = o(q^4)$).
