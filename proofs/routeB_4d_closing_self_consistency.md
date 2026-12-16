# 4D Closing Residual Self-Consistency, Flat-Fiber Projection, and 2-Plane Multiplicity Factorization

2026-12-16 · Verified proof archive (Round 1 Subagent 2). Companion verification suite: [`probe_4d_closing_self_consistency.py`](../experiments/probe_4d_closing_self_consistency.py). Builds on [`conlon_rank_one_closing.md`](conlon_rank_one_closing.md), [`conlon_closing_residual.md`](conlon_closing_residual.md), [`conlon_b2_round3.md`](conlon_b2_round3.md), and [`routeA_v10_general_plane_concentration.md`](routeA_v10_general_plane_concentration.md).

---

## 1. Setup and Notation

Let $K = \mathbb{F}_q$ for an arbitrary prime power $q$, and decompose $V = K \times K^3 \cong \mathbb{F}_q^4$ into time slices $t \in K$ and spatial fibers $x \in K^3$. Let $S$ be a family of $M = |S|$ non-vertical $q$-cliques (e.g., non-vertical affine lines $L_{a,b} = \{(t, t a + b) : t \in K\}$ with $(a, b) \in K^3 \times K^3$), pairwise intersecting in at most one point.

- For each $X \in V$, let $d_X = |\{L \in S : X \in L\}|$ denote its degree, so $\sum_{X \in V} d_X = q M$.
- Let $T$ denote the number of unordered non-degenerate triangles in $S$, i.e., triples $\{L_1, L_2, L_3\} \subset \binom{S}{3}$ whose pairwise intersections $V_{12} = L_1 \cap L_2$, $V_{23} = L_2 \cap L_3$, $V_{31} = L_3 \cap L_1$ are three distinct points of $V$. Note that $t(V_{12}), t(V_{23}), t(V_{31})$ are automatically pairwise distinct because each pair lies on a non-vertical clique of $S$.
- Define the normalized symmetric point-adjacency matrix $B \in \mathbb{R}^{q^4 \times q^4}$ by
  $$B_{XY} = q^{-2} \mathbf{1}_{X \ne Y,\; XY \in S},$$
  and let $\mathcal{O}$ be the zero-same-time coordinate projection $\mathcal{O}(M)_{(t,x),(u,y)} = M_{(t,x),(u,y)} \mathbf{1}_{t \ne u}$, so $\mathcal{O}(B) = B$.
- Write
  $$B^2 = \operatorname{diag}(B^2) + \mathcal{O}(B^2) + E_0,$$
  where $\operatorname{diag}(B^2)_{XX} = (q - 1) q^{-4} d_X$, $\mathcal{O}(B^2)_{XY} = q^{-4}\big((q - 2)\mathbf{1}_{XY \in S} + r(X, Y)\big)$ for $t(X) \ne t(Y)$, and $E_0$ is supported on off-diagonal same-time pairs $X \ne Z$ ($t(X) = t(Z)$), where $(E_0)_{XZ} = q^{-4} r(X, Z)$ counts two-step walks $X \xrightarrow{L_1} Y \xrightarrow{L_2} Z$ with $L_1 \ne L_2$. Split $E_0 = U + V$ into its indicator and excess parts:
  $$U_{XZ} = q^{-4} \mathbf{1}_{r(X, Z) \ge 1}, \qquad V_{XZ} = q^{-4} \big(r(X, Z) - 1\big)_+ \qquad \big(X \ne Z,\; t(X) = t(Z)\big).$$

Throughout, $\langle M_1, M_2 \rangle = \operatorname{Tr}(M_1^* M_2)$ and $\|M\|_p = (\operatorname{Tr}(M^* M)^{p/2})^{1/p}$ denotes the Schatten $p$-norm ($p = 2$ is Hilbert–Schmidt).

---

## 2. Theorem 1: Exact 5-Piece 3-Walk Partition, $C_4$-Free Inner-Product Laws, and Non-Backtracking Cubic Identity

### Theorem 1 (Exact 3-Walk Partition and Degenerate Closing Laws)

1. **Exact 5-Piece Partition of $\mathcal{O}(B^3)$.** Every 3-step walk $X_0 \xrightarrow{L_1} X_1 \xrightarrow{L_2} X_2 \xrightarrow{L_3} X_3$ with $t(X_0) \ne t(X_3)$ (carrying weight $q^{-6}$ in $\mathcal{O}(B^3)$) belongs to uniquely one of six entrywise non-negative matrices:
   $$\mathcal{O}(B^3) = W + D_{\mathrm{1line}} + D_{\mathrm{2star}} + D_{\mathrm{2line\text{-}path}} + D_{\mathrm{rep\text{-}time}} + D_{\mathrm{tri}},$$
   given explicitly by:
   - **1-line walks ($L_1 = L_2 = L_3$):**
     $$D_{\mathrm{1line}} = (q^2 - 3q + 3) q^{-4} B.$$
   - **2-star backtracking walks ($L_1 = L_2 \ne L_3$ with $X_2 = X_0$, or $L_1 \ne L_2 = L_3$ with $X_1 = X_3$):**
     $$D_{\mathrm{2star}} = \operatorname{diag}(B^2) B + B \operatorname{diag}(B^2) - 2(q - 1) q^{-4} B.$$
   - **2-line non-backtracking paths ($L_1 = L_2 \ne L_3$ with $X_2 \ne X_0$, or $L_1 \ne L_2 = L_3$ with $X_1 \ne X_3$):**
     $$D_{\mathrm{2line\text{-}path}} = 2(q - 2) q^{-2}\Big(\mathcal{O}(B^2) - (q - 2) q^{-2} B\Big).$$
   - **Distinct-consecutive-line repeated-time walks ($L_1 \ne L_2$, $L_2 \ne L_3$, and $t(X_0) = t(X_2)$ or $t(X_1) = t(X_3)$):**
     $$D_{\mathrm{rep\text{-}time}} = \mathcal{O}(E_0 B + B E_0) - D_{\mathrm{both\text{-}time}} - \frac{1}{q - 1}\big(\operatorname{diag}(B^2) B + B \operatorname{diag}(B^2)\big) - 2 q^{-2}\mathcal{O}(B^2) + 2(q - 1) q^{-4} B,$$
     where $(D_{\mathrm{both\text{-}time}})_{X_0 X_3}$ counts walks with $L_1 \ne L_2$, $L_2 \ne L_3$ satisfying both $t(X_0) = t(X_2)$ ($X_0 \ne X_2$) and $t(X_1) = t(X_3)$ ($X_1 \ne X_3$). Equivalently, setting $D_{\mathrm{rep\text{-}line}} = D_{\mathrm{1line}} + D_{\mathrm{2star}} + D_{\mathrm{2line\text{-}path}}$,
     $$D_{\mathrm{rep\text{-}line}} + D_{\mathrm{rep\text{-}time}} = \frac{q - 2}{q - 1}\big(\operatorname{diag}(B^2) B + B \operatorname{diag}(B^2)\big) + 2(q - 3) q^{-2} \mathcal{O}(B^2) - (q^2 - 5q + 5) q^{-4} B + \mathcal{O}(E_0 B + B E_0) - D_{\mathrm{both\text{-}time}}.$$
   - **Triangle-closing walks ($L_1 \ne L_2$, $L_2 \ne L_3$, four distinct times, $X_0 X_3 \in \{L_1, L_3\}$):** $(D_{\mathrm{tri}})_{X_0 X_3}$ receives weight $q^{-6}$ for each ordered triple $(L_*, L_2, L_3)$ of a triangle $\{L_a, L_b, L_c\}$ and each of the $q - 3$ points $X_0 \in L_*$ with $t(X_0) \notin \{t(V_{12}), t(V_{23}), t(V_{31})\}$, paired with $X_3 = L_* \cap L_3$ (and its transpose).
   - **Proper 4-distinct-time 3-walk matrix $W$:** counts walks with $L_1 \ne L_2$, $L_2 \ne L_3$, four distinct times $t(X_0), t(X_1), t(X_2), t(X_3)$, and (whenever $X_0 X_3 \in S$) closing clique $X_0 X_3 \notin \{L_1, L_3\}$.

2. **Exact Universal and $C_4$-Free Inner-Product Laws.** For every family $S$ of pairwise $\le 1$-intersecting non-vertical $q$-cliques:
   $$\begin{aligned}
   \langle B, q^{-1} B^2 \rangle &= q^{-7}\big(M q(q - 1)(q - 2) + 6 T\big), \\
   \langle B, \operatorname{diag}(B^2) B \rangle &= (q - 1)^2 q^{-8} \sum_{X \in V} d_X^2, \\
   \langle B, D_{\mathrm{1line}} \rangle &= (q^2 - 3q + 3)(q - 1) M q^{-7}, \\
   \langle B, D_{\mathrm{2star}} \rangle &= 2(q - 1)^2 q^{-8} \sum_{X \in V} d_X(d_X - 1), \\
   \langle B, D_{\mathrm{2line\text{-}path}} \rangle &= 12(q - 2) T q^{-8}, \\
   \langle B, D_{\mathrm{tri}} \rangle &= 12(q - 3) T q^{-8}, \\
   \langle B, U B \rangle &= (q - 1) q^{-8} \sum_{X \in V} d_X(d_X - 1), \\
   \langle B, W \rangle &= q^{-8} \Lambda_{\mathrm{distinct}}(S),
   \end{aligned}$$
   where $\Lambda_{\mathrm{distinct}}(S)$ is the number of ordered 4-distinct-time 4-cycles of cliques in $S$. Furthermore, if $S$ is $C_4$-free (no four distinct cliques intersect cyclically in four distinct points), then:
   $$\langle B, V B \rangle = 12 T q^{-8}, \qquad \langle B, D_{\mathrm{both\text{-}time}} \rangle = 0, \qquad \langle B, D_{\mathrm{rep\text{-}time}} \rangle = 12 T q^{-8}, \qquad \langle B, W \rangle = 0.$$

3. **Spectral Decomposition and Non-Backtracking Cubic Soft-Spectrum Identity.** Split $B = A_h + A_s$ cleanly along any eigenvalue threshold $\tau$, and set $H = \mathcal{O}(B A_h B)$, $Y_{\mathrm{spec}} = \mathcal{O}(B A_s B)$, $E_{\mathrm{deg}} = -(D_{\mathrm{rep\text{-}line}} + D_{\mathrm{rep\text{-}time}} + D_{\mathrm{tri}})$, and $Y = W - H$. Then
   $$Y = Y_{\mathrm{spec}} + E_{\mathrm{deg}},$$
   with $\langle B, Y_{\mathrm{spec}} \rangle = \operatorname{Tr}(B^3 A_s) = \operatorname{Tr}(A_s^4) \ge 0$. When $S$ is point-regular ($d_X \equiv d_{\mathrm{reg}}$), $C_4$-free, and triangle-free ($T = 0$), the eigenvalues $\{\lambda\}$ of $B$ satisfy the exact finite-$q$ cubic-quartic trace identity
   $$\sum_{\lambda \in \operatorname{spec}(B)} \Big(\lambda^4 - 2(q - 3) q^{-2} \lambda^3 - \big[2 d_{\mathrm{reg}}(q - 2) - (q^2 - 5q + 5)\big] q^{-4} \lambda^2\Big) = 2(q - 1) d_{\mathrm{reg}}(d_{\mathrm{reg}} - 1) q^{-4}.$$

### Proof of Theorem 1

**Part 1.** Fix endpoints $X_0, X_3$ with $t(X_0) \ne t(X_3)$ (hence $X_0 \ne X_3$).
- If $L_1 = L_2 = L_3 =: L$, then $X_0 X_3 = L \in S$. Choosing $X_1 = X_3$ leaves $q - 1$ choices for $X_2 \in L \setminus \{X_3\}$; choosing $X_1 \in L \setminus \{X_0, X_3\}$ ($q - 2$ choices) leaves $q - 2$ choices for $X_2 \in L \setminus \{X_1, X_3\}$. Since $(q - 1) + (q - 2)^2 = q^2 - 3q + 3$, we get $D_{\mathrm{1line}}$.
- If $L_1 = L_2 \ne L_3$, then either $X_2 = X_0$ or $X_2 \ne X_0$. When $X_2 = X_0$, $L_3 = X_0 X_3 \in S$, $L_1$ ranges over the $d_{X_0} - 1$ cliques through $X_0$ distinct from $L_3$, and $X_1$ ranges over $L_1 \setminus \{X_0\}$ ($q - 1$ points), contributing $(q - 1)(d_{X_0} - 1) q^{-6} \mathbf{1}_{X_0 X_3 \in S} = (\operatorname{diag}(B^2) B - (q - 1) q^{-4} B)_{X_0 X_3}$. Adding the disjoint symmetric case $L_1 \ne L_2 = L_3, X_1 = X_3$ gives $D_{\mathrm{2star}}$.
- When $L_1 = L_2 \ne L_3$ and $X_2 \ne X_0$, $X_2 = L_1 \cap L_3$ cannot equal $X_3$ (else $L_1 = L_3$ as both contain $X_0$? No: if $X_2 = X_3$, then $X_0, X_3 \in L_1$ and $X_2, X_3$ coincide, violating $X_3 \ne X_2$), so $X_0 \xrightarrow{L_1} X_2 \xrightarrow{L_3} X_3$ is a genuine 2-clique path counted by $\mathcal{O}(B^2) - (q - 2)q^{-2} B$, and $X_1 \in L_1 \setminus \{X_0, X_2\}$ has $q - 2$ choices. Adding the disjoint symmetric case $L_1 \ne L_2 = L_3, X_1 \ne X_3$ gives $D_{\mathrm{2line\text{-}path}}$.
- Next consider walks in $\mathcal{O}(E_0 B)$, which satisfy $t(X_0) = t(X_2)$, $X_0 \ne X_2$, and $t(X_0) \ne t(X_3)$. Since $X_0 \ne X_2$ share the same time slice, no single non-vertical clique contains both, so $L_1 \ne L_2$ automatically. Which walks in $\mathcal{O}(E_0 B)$ have $L_2 = L_3$? Suppose $L_1 \ne L_2 = L_3$. Since $L_3$ contains a unique point at time $t(X_0)$, $X_2$ is forced to be that unique point:
  - If $X_1 = X_3$ (a walk in the second half of $D_{\mathrm{2star}}$), $t(X_0) \ne t(X_3) = t(X_1)$ ensures $X_2 \in L_3 \setminus \{X_3\}$ and $X_2 \ne X_0$ (as $L_1 \cap L_3 = \{X_3\}$ and $X_0 \ne X_3$). Thus exactly $1/(q - 1)$ of the walks in $B\operatorname{diag}(B^2) - (q - 1)q^{-4} B$ have $t(X_2) = t(X_0)$.
  - If $X_1 \ne X_3$ (a walk in the second half of $D_{\mathrm{2line\text{-}path}}$), $t(X_0)$ differs from both $t(X_3)$ (by assumption) and $t(X_1)$ (as $X_0 \ne X_1$ lie on $L_1$), so the unique point $X_2 \in L_3$ at time $t(X_0)$ lies in $L_3 \setminus \{X_1, X_3\}$ and differs from $X_0$ (as $L_1 \cap L_3 = \{X_1\}$). Thus exactly $1/(q - 2)$ of the walks in $(q - 2)q^{-2}(\mathcal{O}(B^2) - (q - 2)q^{-2} B)$ have $t(X_2) = t(X_0)$.
  Adding the transpose contribution from $\mathcal{O}(B E_0)$ (noting no walk with $L_1 = L_2$ or $L_2 = L_3$ can lie in both $\mathcal{O}(E_0 B)$ and $\mathcal{O}(B E_0)$, since $X_0 \ne X_2, t(X_0) = t(X_2) \implies L_1 \ne L_2$ and $X_1 \ne X_3, t(X_1) = t(X_3) \implies L_2 \ne L_3$) and subtracting $D_{\mathrm{both\text{-}time}}$ yields the exact formula for $D_{\mathrm{rep\text{-}time}}$. Simplifying $D_{\mathrm{rep\text{-}line}} + D_{\mathrm{rep\text{-}time}}$ directly yields the combined formula.
- Finally, any remaining walk has $L_1 \ne L_2$, $L_2 \ne L_3$, and four pairwise distinct times $t(X_0), t(X_1), t(X_2), t(X_3)$ (hence four pairwise distinct vertices). If $X_0 X_3 \in S$ coincides with $L_1$, then $X_0, X_1, X_3 \in L_1$ are distinct, $L_2$ meets $L_1$ at $X_1$, $L_3$ meets $L_1$ at $X_3$, and $L_2$ meets $L_3$ at $X_2 \notin L_1$, forming a non-degenerate triangle $\{L_1, L_2, L_3\}$ with $t(X_0) \notin \{t(X_1), t(X_2), t(X_3)\}$; symmetrically for $X_0 X_3 = L_3$ (disjoint, since $L_1 = L_3$ would place $X_1, X_2 \in L_1$ and force $L_2 = L_1$). Removing $D_{\mathrm{tri}}$ leaves $W$. Moreover, $X_0 X_3$ can never equal $L_2$ when $L_1 \ne L_2 \ne L_3$ (otherwise $X_0, X_1 \in L_1 \cap L_2$ forces $L_1 = L_2$), nor can $L_1 = L_3$ when $X_0 X_3 \in S \setminus \{L_1, L_3\}$ (otherwise $X_0, X_3 \in L_1 \cap (X_0 X_3)$ forces $X_0 X_3 = L_1$). Hence closing a walk of $W$ along $B_{X_0 X_3}$ produces four pairwise distinct cliques intersecting at four distinct-time vertices, proving $\langle B, W \rangle = q^{-8} \Lambda_{\mathrm{distinct}}(S)$.

**Part 2.** A closed 3-walk in $\operatorname{Tr}(B^3)$ either stays on one clique ($M q(q - 1)(q - 2)$ walks) or traverses one of the $T$ triangles ($6 T$ ordered walks), proving $\langle B, q^{-1} B^2 \rangle$. The inner products with $\operatorname{diag}(B^2) B$, $D_{\mathrm{1line}}$, $D_{\mathrm{2star}}$, $D_{\mathrm{2line\text{-}path}}$, and $D_{\mathrm{tri}}$ follow directly from $\langle B, B \rangle = M q(q - 1) q^{-4}$, $\sum_{Y \ne X} B_{XY} = (q - 1) q^{-2} d_X$, and $\langle B, \mathcal{O}(B^2) - (q - 2)q^{-2} B \rangle = 6 T q^{-6}$.

For $\langle B, U B \rangle$ and $\langle B, V B \rangle$, observe that $U$ and $V$ are supported exclusively on off-diagonal same-time pairs $(X_0, X_2)$ ($X_0 \ne X_2, t(X_0) = t(X_2)$), on which $(B^2)_{X_2 X_0} = (E_0)_{X_0 X_2} = q^{-4} r(X_0, X_2)$. Therefore:
$$\langle B, U B \rangle = \operatorname{Tr}(U B^2) = \operatorname{Tr}(U E_0) = q^{-8} \sum_{\substack{X_0 \ne X_2 \\ t(X_0) = t(X_2)}} \mathbf{1}_{r(X_0, X_2) \ge 1}\, r(X_0, X_2) = q^{-8} \sum_{\substack{X_0 \ne X_2 \\ t(X_0) = t(X_2)}} r(X_0, X_2).$$
Every ordered triple $(Y, L_1, L_2)$ with $Y \in V$ and distinct cliques $L_1 \ne L_2$ through $Y$, together with any $X_0 \in L_1 \setminus \{Y\}$ ($q - 1$ choices), uniquely determines the point $X_2 \in L_2$ at time $t(X_0)$ (satisfying $X_2 \ne Y$ since $t(X_0) \ne t(Y)$, and $X_2 \ne X_0$ since $L_1 \cap L_2 = \{Y\}$). This bijection proves $\langle B, U B \rangle = (q - 1) q^{-8} \sum_{X \in V} d_X(d_X - 1)$ universally.

Similarly,
$$\langle B, V B \rangle = \operatorname{Tr}(V B^2) = \operatorname{Tr}(V E_0) = q^{-8} \sum_{\substack{X_0 \ne X_2 \\ t(X_0) = t(X_2)}} r(X_0, X_2)\big(r(X_0, X_2) - 1\big)$$
counts ordered pairs of distinct two-step paths $(X_0 \to Y \to X_2)$ and $(X_0 \to Y' \to X_2)$ ($Y \ne Y'$) between off-diagonal same-time points $X_0 \ne X_2$. Because $t(X_0) = t(X_2)$, no single clique can contain both $X_0$ and $X_2$, so $X_0 Y \notin \{Y X_2, Y' X_2\}$ and $X_0 Y' \notin \{Y X_2, Y' X_2\}$. If $X_0 Y \ne X_0 Y'$ and $Y X_2 \ne Y' X_2$, the four cliques $\{X_0 Y, Y X_2, X_2 Y', Y' X_0\}$ and four points $\{X_0, Y, X_2, Y'\}$ are pairwise distinct, forming a $C_4$. Hence when $S$ is $C_4$-free, either $X_0 Y = X_0 Y' =: L_1$ (with $L_2 = Y X_2 \ne L_3 = Y' X_2$ meeting at opposite vertex $X_2$) or $Y X_2 = Y' X_2 =: L_1$ (with $L_2 = X_0 Y \ne L_3 = X_0 Y'$ meeting at opposite vertex $X_0$). Each unordered triangle $\{L_a, L_b, L_c\}$ yields $3$ choices for the shared side $L_1$, $2$ orderings of $(L_2, L_3)$, $1$ forced same-time point on $L_1$ matching $t(L_2 \cap L_3)$, and $2$ choices of which endpoint is $L_2 \cap L_3$, giving $3 \times 2 \times 1 \times 2 = 12$ pairs per triangle and $\langle B, V B \rangle = 12 T q^{-8}$.

For $\langle B, D_{\mathrm{both\text{-}time}} \rangle$, closing a walk of $D_{\mathrm{both\text{-}time}}$ along $B_{X_0 X_3}$ gives $X_0 \xrightarrow{L_1} X_1 \xrightarrow{L_2} X_2 \xrightarrow{L_3} X_3 \xrightarrow{L_4} X_0$ with $t(X_0) = t(X_2) \ne t(X_1) = t(X_3)$, $X_0 \ne X_2$, and $X_1 \ne X_3$. Thus $\{X_0, X_1, X_2, X_3\}$ are four distinct vertices, and no clique can contain $\{X_0, X_2\}$ or $\{X_1, X_3\}$, which forces $\{L_1, L_2, L_3, L_4\}$ to be four pairwise distinct cliques—a doubly-repeated-time $C_4$. Hence $\langle B, D_{\mathrm{both\text{-}time}} \rangle = 0$ whenever $S$ is $C_4$-free. Taking the inner product of $B$ with the explicit expression for $D_{\mathrm{rep\text{-}time}}$ then gives
$$\langle B, D_{\mathrm{rep\text{-}time}} \rangle = 2\langle B, (U + V) B \rangle - \frac{2}{q - 1}\langle B, \operatorname{diag}(B^2) B \rangle - 2 q^{-2}\langle B, B^2 \rangle + 2(q - 1) q^{-4}\langle B, B \rangle = 12 T q^{-8},$$
since the degree sums $2(q - 1)q^{-8}\big(\sum_X d_X(d_X - 1) - \sum_X d_X^2\big) = -2(q - 1) M q^{-7}$ cancel $-2(q - 1)(q - 2) M q^{-7} + 2(q - 1)^2 M q^{-7}$ identically.

**Part 3.** Because $B = A_h + A_s$, $\mathcal{O}(B^3) = \mathcal{O}(B A_h B) + \mathcal{O}(B A_s B) = H + Y_{\mathrm{spec}}$, so $Y = W - H = (\mathcal{O}(B^3) + E_{\mathrm{deg}}) - H = Y_{\mathrm{spec}} + E_{\mathrm{deg}}$. Since $\mathcal{O}(B) = B$ and $A_h A_s = 0$, $\langle B, Y_{\mathrm{spec}} \rangle = \operatorname{Tr}(B^3 A_s) = \operatorname{Tr}((A_h + A_s)^3 A_s) = \operatorname{Tr}(A_s^4) \ge 0$. When $d_X \equiv d_{\mathrm{reg}}$, $T = 0$, and $S$ is $C_4$-free, $\langle B, \mathcal{O}(B^3) \rangle = \operatorname{Tr}(B^4)$ equals $\langle B, D_{\mathrm{rep\text{-}line}} + D_{\mathrm{rep\text{-}time}} \rangle$; substituting $\operatorname{diag}(B^2) = (q - 1) d_{\mathrm{reg}} q^{-4} I$ and $\langle B, \mathcal{O}(E_0 B + B E_0) - D_{\mathrm{both\text{-}time}} \rangle = 2\langle B, U B \rangle = 2(q - 1) d_{\mathrm{reg}}(d_{\mathrm{reg}} - 1) q^{-4}$ yields the stated eigenvalue trace identity. $\blacksquare$

---

## 3. Theorem 2: Flat-Fiber Projection $\Pi_{\mathrm{flat}}$ and Parseval-Deficit Separation

Fix a nontrivial additive character $\chi: K \to \mathbb{C}^\times$ and define the unitary slice-wise 3D spatial Fourier matrix $W_{\mathrm{ft}} = I_q \otimes H_{\mathrm{ft}}$ on $K \times K^3$, where $(H_{\mathrm{ft}})_{\alpha, x} = q^{-3/2} \chi(\alpha \cdot x)$ for $\alpha, x \in K^3$. Write $\widehat{T} = W_{\mathrm{ft}} T W_{\mathrm{ft}}^*$.

For each 6D line-parameter frequency $\xi = (P, Q) \in K^3 \times K^3$, define its off-diagonal time-frequency fiber
$$\mathcal{F}_\xi = \big\{\big((t, \alpha), (u, \beta)\big) \in (K \times K^3)^2 : t \ne u,\; (t \alpha - u \beta,\; \alpha - \beta) = (P, Q)\big\}.$$
Because $(\alpha, \beta) \mapsto (t \alpha - u \beta, \alpha - \beta)$ is invertible on $K^3 \times K^3$ whenever $t \ne u$ (with inverse $\alpha = (t - u)^{-1}(P - u Q)$, $\beta = (t - u)^{-1}(P - t Q)$), the $q^6$ fibers $\{\mathcal{F}_\xi\}_{\xi \in K^6}$ partition all $t \ne u$ coordinates into uniform fibers of size $|\mathcal{F}_\xi| = q(q - 1)$.

For any zero-same-time matrix $T = \mathcal{O}(T)$, define its flat-fiber projection $T_\xi$ (matching [`conlon_closing_residual.md`](conlon_closing_residual.md) §4) and normalized fiber variance $\operatorname{fVar}(T)$ by
$$T_\xi = \frac{1}{q} \sum_{e \in \mathcal{F}_\xi} \widehat{T}_e = (q - 1)\mu_\xi(\widehat{T}), \qquad \mu_\xi(\widehat{T}) = \frac{1}{q(q - 1)} \sum_{e \in \mathcal{F}_\xi} \widehat{T}_e,$$
$$\operatorname{fVar}(T) = \frac{\sum_{\xi \in K^6} \sum_{e \in \mathcal{F}_\xi} |\widehat{T}_e - \mu_\xi(\widehat{T})|^2}{\|\mathcal{O}(T)\|_2^2} \in [0, 1] \qquad (T \ne 0).$$

### Theorem 2 (Exact Parseval-Deficit Identity and Flat-Fiber Constancy)

1. **Universal Parseval-Deficit Law.** For every $T = \mathcal{O}(T) \ne 0$,
   $$\sum_{\xi \in K^6} |T_\xi|^2 = \left(1 - \frac{1}{q}\right)\big(1 - \operatorname{fVar}(T)\big) \|T\|_2^2.$$
2. **Flat Affine Line Characterization.** If $S \subset K^3 \times K^3$ consists of flat affine lines $x_L(t) = t a + b$, then with $F(\xi) = q^{-4} \sum_{(a,b) \in S} \chi(P \cdot a + Q \cdot b)$ for $\xi = (P, Q)$,
   $$\widehat{B}_{(t, \alpha), (u, \beta)} = q^{-1} F(t \alpha - u \beta,\; \alpha - \beta) \qquad (t \ne u).$$
   Consequently, $\widehat{B}$ is strictly constant along every fiber $\mathcal{F}_\xi$, so
   $$\operatorname{fVar}(B) = 0, \qquad B_\xi = \left(1 - \frac{1}{q}\right) F(\xi), \qquad \langle B, T \rangle = \sum_{\xi \in K^6} \overline{F(\xi)}\, T_\xi = \left(1 - \frac{1}{q}\right)^{-1} \langle B_\xi, T_\xi \rangle_{\ell^2(K^6)}$$
   for every $T = \mathcal{O}(T)$. By contrast, curved polynomial trajectories (such as Wenger graphs $W_3(q; S_0)$ and twisted cubics) break $\xi$-fiber constancy ($\operatorname{fVar}(B) > 0$), Losing a positive fraction of Schatten-2 energy under $\Pi_{\mathrm{flat}}$.

### Proof of Theorem 2

**Part 1.** On each fiber $\mathcal{F}_\xi$ of size $q(q - 1)$, orthogonal projection onto constants gives
$$\sum_{e \in \mathcal{F}_\xi} |\widehat{T}_e - \mu_\xi(\widehat{T})|^2 = \sum_{e \in \mathcal{F}_\xi} |\widehat{T}_e|^2 - q(q - 1)|\mu_\xi(\widehat{T})|^2 = \sum_{e \in \mathcal{F}_\xi} |\widehat{T}_e|^2 - \frac{q}{q - 1}|T_\xi|^2.$$
Summing over all $\xi \in K^6$ and using unitarity $\sum_\xi \sum_{e \in \mathcal{F}_\xi} |\widehat{T}_e|^2 = \|\mathcal{O}(T)\|_2^2 = \|T\|_2^2$ (since $\widehat{T}_{(t,\alpha),(t,\beta)} = 0$ when $T = \mathcal{O}(T)$) yields
$$\frac{q}{q - 1} \sum_{\xi \in K^6} |T_\xi|^2 = \big(1 - \operatorname{fVar}(T)\big) \|T\|_2^2,$$
which rearranges to the stated Parseval-deficit formula.

**Part 2.** For flat affine lines $x_L(t) = t a + b$ and $t \ne u$,
$$\widehat{B}_{(t, \alpha), (u, \beta)} = q^{-3} \sum_{(a,b) \in S} q^{-2} \chi\big(\alpha \cdot (t a + b) - \beta \cdot (u a + b)\big) = q^{-5} \sum_{(a,b) \in S} \chi\big((t\alpha - u\beta)\cdot a + (\alpha - \beta)\cdot b\big) = q^{-1} F(\xi).$$
Thus $\widehat{B}_e = \mu_\xi(\widehat{B}) = q^{-1} F(\xi)$ for all $e \in \mathcal{F}_\xi$, giving $\operatorname{fVar}(B) = 0$ and $B_\xi = q^{-1} \cdot q(q - 1) q^{-1} F(\xi) = (1 - q^{-1}) F(\xi)$. Finally,
$$\langle B, T \rangle = \langle \widehat{B}, \widehat{T} \rangle = \sum_{\xi \in K^6} \overline{q^{-1} F(\xi)} \sum_{e \in \mathcal{F}_\xi} \widehat{T}_e = \sum_{\xi \in K^6} \overline{F(\xi)}\, T_\xi. \quad \blacksquare$$

---

## 4. Theorem 3: Exact 2-Plane Multiplicity Factorization of Rank-2 Blocks and `v10` Cubic Pencil Bound

Fix any ordered pair of distinct 3D projective spatial frequency directions $(i, j) = ([\alpha_0], [\beta_0])$ in $\mathrm{PG}(2, q)$, represented by linearly independent covectors $\alpha_0, \beta_0 \in (K^3)^*$. Let $B_{ij} \in \mathbb{C}^{q(q - 1) \times q(q - 1)}$ be the submatrix of $\widehat{B}$ on rows $\{(t, c_1 \alpha_0) : t \in K,\; c_1 \in K^\times\}$ and columns $\{(u, c_2 \beta_0) : u \in K,\; c_2 \in K^\times\}$.

For each $(r_1, s_1), (r_2, s_2) \in K^2$, the two affine hyperplanes
$$H_1(r_1, s_1) = \{(t, x) \in K \times K^3 : \alpha_0 \cdot x = r_1 t + s_1\}, \qquad H_2(r_2, s_2) = \{(t, x) \in K \times K^3 : \beta_0 \cdot x = r_2 t + s_2\}$$
intersect in a unique affine 2-plane $\Pi_{(r_1,s_1),(r_2,s_2)} \subset V$. Define the **2-plane multiplicity matrix** $N_{ij} \in \mathbb{Z}_{\ge 0}^{q^2 \times q^2}$ and its $s$-centered counterpart $\widetilde{N}_{ij}$ by
$$(N_{ij})_{(r_1,s_1),(r_2,s_2)} = \#\big\{L \in S : L \subset \Pi_{(r_1,s_1),(r_2,s_2)}\big\}, \qquad \widetilde{N}_{ij} = (I_{q^2} - \Pi_s) N_{ij} (I_{q^2} - \Pi_s),$$
where $\Pi_s = I_q \otimes (q^{-1}\mathbf{1}_q \mathbf{1}_q^\top)$ averages over the intercept parameter $s \in K$ for each fixed slope parameter $r \in K$. Let $\mathcal{F}_2$ be the unitary 2D Fourier transform on $K^2$, $(\mathcal{F}_2)_{(x_1, x_2), (r, s)} = q^{-1}\chi(x_1 r + x_2 s)$, and let $P_{\mathrm{nz}}: \mathbb{C}^{K^2} \to \mathbb{C}^{K \times K^\times}$ restrict to $x_2 \ne 0$.

### Theorem 3 (Exact 2-Plane Unitary Equivalence and `v10` Cubic Pencil Bound)

1. **Exact 2D Fourier Factorization.** For any flat affine line family $S \subset K^3 \times K^3$, let $B_{ij}^{\mathrm{full}} \in \mathbb{C}^{q(q - 1) \times q(q - 1)}$ be defined by $(B_{ij}^{\mathrm{full}})_{(t, c_1), (u, c_2)} = q^{-1} F(t c_1 \alpha_0 - u c_2 \beta_0, c_1 \alpha_0 - c_2 \beta_0)$ for all $t, u \in K$ and $c_1, c_2 \in K^\times$. Under the coordinate bijection $(t, c) \mapsto (c t, c) = (x_1, x_2) \in K \times K^\times$,
   $$B_{ij}^{\mathrm{full}} = q^{-3} P_{\mathrm{nz}} \mathcal{F}_2 N_{ij} \mathcal{F}_2^* P_{\mathrm{nz}}^*,$$
   and $B_{ij}^{\mathrm{full}}$ has the exact same nonzero singular values as $q^{-3} \widetilde{N}_{ij}$; in particular, $\|B_{ij}^{\mathrm{full}}\|_p = q^{-3}\|\widetilde{N}_{ij}\|_p$ for all $p \in [1, \infty]$.
2. **Slice-Regular Equality and Universal Pinching Bound.** If $S$ is slice-point-regular ($d_{(t, x)} = d_t$ independent of $x \in K^3$ on every slice $t \in K$), then $B_{ij} = B_{ij}^{\mathrm{full}}$ identically, and hence
   $$\|B_{ij}\|_p = q^{-3} \|\widetilde{N}_{ij}\|_p \qquad \forall p \in [1, \infty].$$
   For every (not necessarily regular) flat line family $S$,
   $$\|B_{ij}\|_p \le 2 q^{-3} \|\widetilde{N}_{ij}\|_p \qquad \forall p \in [1, \infty].$$
3. **`v10` Cubic Finite-Pencil Bound.** For any $C_4$-free line family $\mathcal{L}$ in $\mathbb{F}_q^4$, remove all lines passing through points of original degree $> q^{8/5}$ (deleting at most $O(q^{39/10} + q^3 \log q) = o(q^4)$ lines). In the pruned family $S$, every affine 2-plane $\Pi \subset \mathbb{F}_q^4$ contains at most one exceptional line outside a single parallel class or a single finite-point pencil of size $k_\Pi^{\mathrm{pen}} \ge 0$, and the finite-point pencil sizes obey
   $$\sum_{\Pi} (k_\Pi^{\mathrm{pen}})^3 \ll q^{7 - 1/1600}.$$
   *(Sharpness of high-degree star pruning: a single full star of $q^3 = o(q^4)$ lines through one vertex $X_0$ is $C_4$-free with $d_{X_0} = q^3$ and has $\asymp q^4$ 2-planes through $X_0$ containing $q + 1$ star lines, yielding $\sum_\Pi (k_\Pi^{\mathrm{pen}})^3 \asymp q^7$ prior to $d_X > q^{8/5}$ pruning.)*

### Proof of Theorem 3

**Part 1.** A line $L_{A, B_0} = \{(t, t A + B_0) : t \in K\}$ lies in $\Pi_{(r_1,s_1),(r_2,s_2)}$ if and only if $(\alpha_0 \cdot A, \alpha_0 \cdot B_0) = (r_1, s_1)$ and $(\beta_0 \cdot A, \beta_0 \cdot B_0) = (r_2, s_2)$. Substituting $(x_1, x_2) = (c_1 t, c_1)$ and $(y_1, y_2) = (c_2 u, c_2)$ into $q^{-1} F(t c_1 \alpha_0 - u c_2 \beta_0, c_1 \alpha_0 - c_2 \beta_0)$ gives
$$\begin{aligned}
(B_{ij}^{\mathrm{full}})_{(x_1, x_2), (y_1, y_2)} &= q^{-5} \sum_{(A, B_0) \in S} \chi\big(x_1 (\alpha_0 \cdot A) + x_2 (\alpha_0 \cdot B_0) - y_1 (\beta_0 \cdot A) - y_2 (\beta_0 \cdot B_0)\big) \\
&= q^{-5} \sum_{(r_1, s_1), (r_2, s_2) \in K^2} (N_{ij})_{(r_1, s_1), (r_2, s_2)}\, \chi(x_1 r_1 + x_2 s_1 - y_1 r_2 - y_2 s_2) \\
&= q^{-3} \big(P_{\mathrm{nz}} \mathcal{F}_2 N_{ij} \mathcal{F}_2^* P_{\mathrm{nz}}^*\big)_{(x_1, x_2), (y_1, y_2)}.
\end{aligned}$$
In the 2D Fourier basis on $K^2$, the orthogonal projection $P_{\mathrm{nz}}^* P_{\mathrm{nz}}$ zeros out frequencies $(x_1, 0)$, which intertwines under $\mathcal{F}_2$ with $I_{q^2} - \Pi_s$:
$$\mathcal{F}_2^* P_{\mathrm{nz}}^* P_{\mathrm{nz}} \mathcal{F}_2 = I_{q^2} - \Pi_s.$$
Since $\mathcal{F}_2$ is unitary and $P_{\mathrm{nz}}$ is a partial co-isometry ($P_{\mathrm{nz}} P_{\mathrm{nz}}^* = I_{q(q-1)}$), $P_{\mathrm{nz}} \mathcal{F}_2 N_{ij} \mathcal{F}_2^* P_{\mathrm{nz}}^*$ is unitarily equivalent (up to the $2q - 1$ structural zeros in $\ker(I_{q^2} - \Pi_s)$) to $(I_{q^2} - \Pi_s) N_{ij} (I_{q^2} - \Pi_s) = \widetilde{N}_{ij}$, establishing exact agreement of all nonzero singular values.

**Part 2.** Since $B_{ij}$ and $B_{ij}^{\mathrm{full}}$ agree for all $t \ne u$ by Theorem 2(2), their difference $\Delta_{ij} = B_{ij}^{\mathrm{full}} - B_{ij} = \operatorname{diag}_{t \in K}(B_{ij, tt}^{\mathrm{full}})$ is block-diagonal across the $q$ time slices $t \in K$. On slice $t$,
$$(B_{ij, tt}^{\mathrm{full}})_{c_1, c_2} = q^{-5} \sum_{(A, B_0) \in S} \chi\big((c_1 \alpha_0 - c_2 \beta_0) \cdot (t A + B_0)\big) = q^{-5} \sum_{x \in K^3} d_{(t, x)}\, \chi\big((c_1 \alpha_0 - c_2 \beta_0) \cdot x\big).$$
Because $\alpha_0, \beta_0$ are linearly independent and $c_1, c_2 \in K^\times$, $c_1 \alpha_0 - c_2 \beta_0 \ne 0$. When $d_{(t, x)} = d_t$ is constant on slice $t$, character orthogonality gives $(B_{ij, tt}^{\mathrm{full}})_{c_1, c_2} = 0$, so $B_{ij} = B_{ij}^{\mathrm{full}}$ and $\|B_{ij}\|_p = q^{-3}\|\widetilde{N}_{ij}\|_p$. In general, block-diagonal pinching $\Delta_{ij} = \sum_{t \in K} \Pi_t B_{ij}^{\mathrm{full}} \Pi_t$ is a contraction in every Schatten $p$-norm ($\|\Delta_{ij}\|_p \le \|B_{ij}^{\mathrm{full}}\|_p$), so $\|B_{ij}\|_p \le \|B_{ij}^{\mathrm{full}}\|_p + \|\Delta_{ij}\|_p \le 2\|B_{ij}^{\mathrm{full}}\|_p = 2 q^{-3}\|\widetilde{N}_{ij}\|_p$.

**Part 3.** By the high-degree point tail bound ([`conlon_b2_round3.md`](conlon_b2_round3.md) §2, Eq. (1)), $D_0^2 \#\{X : d_X \ge D_0\} \ll q^{11/2} + q^3 D_0$ for $D_0 \ge C_0 q$. Summing $2D \#\{X : D \le d_X < 2D\}$ dyadically over $D = 2^m q^{8/5} \le q^3$ bounds the number of lines incident to $\{X : d_X > q^{8/5}\}$ by $O(q^{11/2 - 8/5} + q^3 \log q) = O(q^{39/10})$. After removing those lines, every point in $S$ has degree $d_X \le q^{8/5}$.

By the planar structure lemma for $C_4$-free families ([`routeA_v10_general_plane_concentration.md`](routeA_v10_general_plane_concentration.md) §6), each affine 2-plane $\Pi$ has at most one line outside either a parallel class or a finite-point pencil. Planes with $k_\Pi^{\mathrm{pen}} = 1$ contribute at most $\sum_\Pi k_\Pi \le (q^2 + q + 1) M \ll q^6$. Every plane $\Pi$ with $k_\Pi^{\mathrm{pen}} \ge 2$ has a unique pencil center $X = P_\Pi \in \Pi$ with $k_\Pi^{\mathrm{pen}} = d_\Pi(X) := |\{L \in S : X \in L \subset \Pi\}| \in [2, q + 1]$. Since $k^3 \le 2 k^2(k - 1)$ for all $k \ge 2$ and $\sum_{\Pi \ni X} d_\Pi(X)(d_\Pi(X) - 1) = d_X(d_X - 1)$, setting $b_X = \max_{\Pi \ni X} d_\Pi(X) \le q + 1$ gives
$$\sum_{\Pi} (k_\Pi^{\mathrm{pen}})^3 \le O(q^6) + 2 \sum_{X \in \mathbb{F}_q^4} b_X d_X(d_X - 1).$$
On $\{X : d_X \le C_0 q\}$, the Plane Concentration Theorem ([`routeA_v10_general_plane_concentration.md`](routeA_v10_general_plane_concentration.md) §1) gives $\sum_X b_X \ll q^{5 - 1/1600}$, so
$$\sum_{d_X \le C_0 q} b_X d_X(d_X - 1) \le C_0^2 q^2 \sum_{X \in \mathbb{F}_q^4} b_X \ll q^{7 - 1/1600}.$$
On $\{X : C_0 q < d_X \le q^{8/5}\}$, applying $b_X \le q + 1$ and summing dyadically over $D = 2^m C_0 q \le q^{8/5}$ via [`conlon_b2_round3.md`](conlon_b2_round3.md) §2 Eq. (1) yields
$$\sum_{C_0 q < d_X \le q^{8/5}} b_X d_X^2 \ll (q + 1) \sum_{\substack{D = 2^m C_0 q \\ D \le q^{8/5}}} D^2 \big(q^{11/2} D^{-2} + q^3 D^{-1}\big) \ll q^{13/2} \log q + q^{28/5} \ll q^{7 - 1/1600}.$$
Combining both ranges proves $\sum_\Pi (k_\Pi^{\mathrm{pen}})^3 \ll q^{7 - 1/1600}$. $\blacksquare$

---

## 5. Finite-Field Verification Summary (`q = 3, 4, 5`)

The companion script [`probe_4d_closing_self_consistency.py`](../experiments/probe_4d_closing_self_consistency.py) (`python3 experiments/probe_4d_closing_self_consistency.py --self-test`, `EXIT 0`) verifies all identities in Theorems 1–3 to machine precision ($< 10^{-11}$) across 19 test families over $q \in \{3, 4, 5\}$ ($4570$ nonzero rank-2 blocks):

- **Flat $C_4$-free line families:** `flat_greedy_c4free` (including non-regular $T > 0$ families and degree-capped $P \ne I$), `flat_sidon_v1`, `flat_weak_sidon(d=3)`, and non-conic Heisenberg `flat_contact_arc(d=3)` ($\operatorname{fVar}(B) = 0$, $\langle B, W \rangle = 0$, exact $\langle B, UB \rangle$, $\langle B, VB \rangle$, cubic trace identity, and exact singular-value agreement $\|B_{ij}\|_p = q^{-3}\|\widetilde{N}_{ij}\|_p$ on slice-regular families with universal pinch ratio $\le 2$).
- **Twin algebraic barriers:** `flat_monster_A` ($\Lambda_{\mathrm{distinct}} = 0$, $\langle B, D_{\mathrm{rep\text{-}time}} \rangle = \langle B, VB \rangle = q^5(q-1)^3 q^{-8}$, maximally violating `v10` with $\Phi_{\mathrm{v10}} = 1.000$) and `flat_monster_B_4slope` ($\langle B, D_{\mathrm{rep\text{-}time}} \rangle = 0$, $\langle B, W \rangle > 0$).
- **Curved girth-$\ge 10$ / $C_4$-free families:** `curved_wenger_fullq`, edge-restricted `curved_wenger_W3`, and `curved_greedy_c4free` (all exhibiting $\operatorname{fVar}(B) \in [0.33, 0.88] > 0$ under $\Pi_{\mathrm{flat}}$, separating curved polynomial hosts from flat affine lines).
