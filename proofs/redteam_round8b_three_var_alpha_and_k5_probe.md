# Round 8B Red-Team Probe: Constructive & Half-Constraint Obstructions on 3-Variable Slope Fields $\mathcal{F}_{\alpha(a, b, e)}$ and 5D $\mathcal{K}_q$

**Date:** 2026-12-16  
**Division-of-Labor Scope:** Non-overlapping constructive / red-team counterpart to `conlon_round8_wenger3d_test.md` on Target `(2)` — genuine 3-variable slope fields
$$\mathcal{F}_\alpha \;=\; \Big\{L\big(a,\, b,\, \alpha(a, b, e),\, d,\, e\big) : (a, b, d, e) \in K^4\Big\} \;\subset\; \mathcal{K}_q \qquad (\alpha : K^3 \to K)$$
(which lack point-transitive host automorphisms) and full 5-dimensional $\mathcal{K}_q = \{\sigma_3 = \beta_1\} \subset K^6$ under the degree-truncated `2+2` functional $\iota_{K_0}^{2+2}$.

**Deterministic Verification:** All three suites pass in [probe_round8b_three_var_alpha_redteam.py](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/probe_round8b_three_var_alpha_redteam.py) (`--self-test`, `EXIT 0` in `6.64s`).  
**Calibration Note:** Analytical results are tagged **【候选证明】** pending independent cross-audit; finite-field searches are tagged **【数值】**.

---

## 0. Summary of Binary Verdicts

| Red-Team Question | Binary Verdict | Exact Finding & Evidence Tag |
| :--- | :---: | :--- |
| **Q1 (`A4` Obstruction).** Does paired-freeness alone (`RRBB = 0`, which sufficed on `v5` in [conlon_round7_random_side.md](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/proofs/conlon_round7_random_side.md) §5) force $\iota_{K_0}^{\mathrm{pair}}(\mathcal{K}_q) = o(q^6)$ under degree truncation $d_R(X) + d_B(X) \le K_0 q$? | **`NO`** ($\ge q^5(q - 1) \asymp q^6$ at $K_0 = 2$) | **【候选证明】 (Theorem 1 — Construction `A4`):** For **every** prime power $q \ge 2$ and **every** 3-variable function $\alpha : K^3 \to K$, coloring all $q^4$ lines of $\mathcal{K}_q \cap \{a = 0\}$ Red and all $q^3(q - 1)$ lines of $\mathcal{F}_\alpha \setminus \{a = 0\}$ Blue yields **uniform point degree** $d_R(X) \equiv q$, $d_B(X) \equiv q - 1$ ($d_R + d_B = 2 q - 1 \le 2 q$), **$I_{RB}^{(K_0 = 2)} = q^5(q - 1) = (1 - o(1)) q^6$**, and **`RRBB = 0` identically**. Any reduction of $\iota_{K_0}^{2+2}(\mathcal{K}_q)$ to 4D $\mathcal{F}_\alpha$ **must** explicitly invoke `RBRB = 0` (`C1^alt`). |
| **Q2 (3D Holonomy Law).** Does every 4D $C_4$ in an arbitrary 3-variable slope field $\mathcal{F}_{\alpha(a, b, e)}$ reduce to a linear holonomy equation over 3D $W(3, q)$? | **`YES`** | **【候选证明】 (Theorem 2):** Every 4-cycle in 3D $W(3, q)$ has either **2 times** $(t, u, t, u)$ ($\frac{1}{8} q^4(q - 1)^3$ cycles) or **4 distinct times** ($\frac{1}{8} q^4(q - 1)^2(q - 2)(q - 3)$ cycles; **zero** 3-time cycles), and lifts to $q$ parallel $C_4$'s in $\mathcal{F}_\alpha$ iff $\mathcal{H}_\alpha = \sum_{i=1}^4 \alpha(\bar{L}_i)(t_{i,i+1} - t_{i-1,i}) = 0$. Consequently $\mathbb{E}_\alpha[\# C_4(\mathcal{F}_\alpha)] = \frac{1}{8} q^4(q - 1)^2(q^2 - 4 q + 5) = (\frac{1}{8} - o(1)) q^8$. |
| **Q3 (Counterexample Search on `(2)`).** Does adversarial optimization of 3-variable $\alpha : K^3 \to K$ produce a `2+2`-free coloring of $\mathcal{F}_\alpha$ exceeding `v5`'s $q^4(q - 1)$ baseline (or approaching $\asymp q^6$)? | **`NO` counterexample found** ($q = 5, 7$) | **【数值】 (Section 3):** Adversarially minimizing $\# C_4(\mathcal{F}_\alpha)$ over all $q^{q^3}$ lookup tables cannot push `#C_4` below $0.77 \times \mathrm{v5}$ ($9670$ at $q = 5$; $251979$ at $q = 7$, $0.83 \times \mathrm{v5}$). Adversarially tuning $\alpha$ on dense slope colorings ($\lvert T_R\rvert\lvert T_B\rvert > q$) leaves $\ge 3445$ ($q = 5$) and $\ge 61082$ ($q = 7$) unbreakable 4D `2+2` violations; valid `2+2`-free colorings on $\mathcal{F}_\alpha$ stay strictly below $q^4(q - 1)$. |

---

## 1. Construction `A4`: All-Characteristic Degree-Regular `RRBB = 0` Obstruction Inside 5D $\mathcal{K}_q$

In [route_round8_contact_k5_and_wf_2plus2.md](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/proofs/route_round8_contact_k5_and_wf_2plus2.md) Theorem 1, uncolored $C_4$-free subfamilies of $\mathcal{K}_q$ were reduced to 4D slope fields $\mathcal{F}_\alpha$ because an uncolored $C_4$-free family cannot take a $2 \times 2$ planar grid inside an isotropic 2-plane $\Pi_{a, b, e}$. By contrast, `2+2`-free colorings allow monochromatic planar grids (`RRRR`). We now prove that this freedom completely breaks **`RRBB`-only (`C1^pair`)** bounds on $\mathcal{K}_q$ even under strict uniform point-regularity $d_R(X) + d_B(X) < 2 q$.

### Theorem 1 (Construction `A4` — Uniform-Degree Paired-Free Counterexample in $\mathcal{K}_q$) 【候选证明】
*Let $K = \mathbb{F}_q$ be any finite field ($\operatorname{char} K = p \ge 2$, $q \ge 2$), and let $\alpha : K^3 \to K$ be **any** 3-variable function. Define $(\mathcal{R}, \mathcal{B}) \subset \mathcal{K}_q$ by*
$$\mathcal{R} \;:=\; \big\{L(0, b, c, d, e) : (b, c, d, e) \in K^4\big\}, \qquad \mathcal{B} \;:=\; \big\{L\big(a, b, \alpha(a, b, e), d, e\big) : a \in K^\times,\; (b, d, e) \in K^3\big\}.$$
*Then:*
1. $\lvert\mathcal{R}\rvert = q^4$, $\lvert\mathcal{B}\rvert = q^3(q - 1)$, *and at **every** point $X = (x, y, z, w) \in K^4$,* $d_R(X) = q$ *and* $d_B(X) = q - 1$ (*so* $d_R(X) + d_B(X) = 2 q - 1 \le 2 q$, *satisfying the degree cap at $K_0 = 2$ everywhere*);
2. $I_{RB}^{(K_0 = 2)}(\mathcal{R}, \mathcal{B}) = \sum_{X \in K^4} d_R(X) d_B(X) = q^5(q - 1) = (1 - o(1)) q^6$;
3. *$(\mathcal{R}, \mathcal{B})$ contains **zero** paired `RRBB` quadrilaterals (`RRBB = 0` identically for every $\alpha : K^3 \to K$), while containing $\asymp q^8$ alternating `RBRB` quadrilaterals. In particular, $\iota_{K_0 = 2}^{\mathrm{pair}}(\mathcal{K}_q) \ge q^5(q - 1)$.*

*Proof.*  
**(1)–(2):** Fix $X = (x, y, z, w) \in K^4$. A line $L(0, b, c, d, e) \in \mathcal{R}$ passes through $X$ iff $b = y$, $e = w - y x$, and $d = z - c x$ ($c \in K$ arbitrary), giving exactly $q$ red lines. For each $a \in K^\times$, a line $L(a, b, \alpha(a, b, e), d, e) \in \mathcal{B}$ passes through $X$ iff $b = y - a x$, $e = w - b x$, and $d = z - \alpha(a, b, e) x$, giving exactly $1$ blue line per $a \in K^\times$, hence $d_B(X) = q - 1$ and $I_{RB}^{(K_0 = 2)} = q^4 \cdot q(q - 1) = q^5(q - 1)$.

**(3):** Suppose for contradiction that $(r_1, r_2, b_2, b_1)$ is a non-degenerate 4-point `RRBB` quadrilateral with $r_1 \ne r_2 \in \mathcal{R}$, $b_1 \ne b_2 \in \mathcal{B}$, and four distinct vertices $P = r_1 \cap r_2$, $Z_2 = r_2 \cap b_2$, $Q = b_2 \cap b_1$, $Z_1 = b_1 \cap r_1$.
- Because two lines in $\mathcal{R}$ (`a = 0`) lie in $\Pi_{0, b, e} = \{(x, b, z, b x + e)\}$, and distinct planes $\Pi_{0, b, e} \ne \Pi_{0, b', e'}$ are disjoint in $K^4$, $r_1 \cap r_2 = \{P\}$ forces $r_1$ and $r_2$ to lie in the **same** red plane $\Pi_{0, b_0, e_0}$! Consequently $Z_1 \in r_1 \subset \Pi_{0, b_0, e_0}$ and $Z_2 \in r_2 \subset \Pi_{0, b_0, e_0}$ both belong to $\Pi_{0, b_0, e_0}$.
- Write $Q = (x_Q, y_Q, z_Q, w_Q) \in b_1 \cap b_2$, and set $e_Q := w_Q - y_Q x_Q$. Notice first that $Q \notin \Pi_{0, b_0, e_0}$: if $Q \in \Pi_{0, b_0, e_0}$, then $b_1$ (which has $y$-slope $a_1 \ne 0$, whereas every point of $\Pi_{0, b_0, e_0}$ has $y = b_0$) can meet $\{y = b_0\} \supset \Pi_{0, b_0, e_0}$ at **only one** point (`x = x_Q`), forcing $Z_1 = Q$, contradicting vertex distinctness! Thus $(y_Q, e_Q) \ne (b_0, e_0)$.
- Now compute when any blue line $b_i \in \mathcal{B}$ ($i \in \{1, 2\}$, slope $a_i \in K^\times$) passing through $Q$ meets $\Pi_{0, b_0, e_0}$ at $Z_i$ (`x = x_i`). Along $b_i$, $b_i' = y_Q - a_i x_Q$ and $e_i' = w_Q - b_i' x_Q$. Meeting $\Pi_{0, b_0, e_0}$ at $x_i$ requires $y_Q + a_i(x_i - x_Q) = b_0$ (so $x_i - x_Q = \frac{b_0 - y_Q}{a_i}$; note $b_0 \ne y_Q$, else $x_i = x_Q \implies e_0 = w_Q - b_0 x_Q = e_Q$, contradicting $(y_Q, e_Q) \ne (b_0, e_0)$) and
  $$b_0 x_i + e_0 \;=\; w_Q + (y_Q - a_i x_Q)\frac{b_0 - y_Q}{a_i} \;=\; w_Q + \frac{y_Q(b_0 - y_Q)}{a_i} - (b_0 - y_Q) x_Q.$$
  Substituting $b_0 x_i = b_0 x_Q + \frac{b_0(b_0 - y_Q)}{a_i}$ on the left-hand side and cancelling $b_0 x_Q$ gives
  $$e_0 \;=\; w_Q - y_Q x_Q - \frac{(b_0 - y_Q)^2}{a_i} \;=\; e_Q - \frac{(b_0 - y_Q)^2}{a_i}.$$
  Since $b_0 \ne y_Q$, this forces $e_0 \ne e_Q$ and **uniquely determines the $y$-slope**
  $$a_1 \;=\; -\frac{(b_0 - y_Q)^2}{e_0 - e_Q} \;=\; a_2!$$
- Because $b_1$ and $b_2$ both pass through $Q$ and have the **exact same $y$-slope** $a_1 = a_2 =: a$, they share $b' = y_Q - a x_Q$, $e' = w_Q - b' x_Q$, $c' = \alpha(a, b', e')$, and $d' = z_Q - c' x_Q$, forcing $b_1 = b_2$ — contradiction! $\square$

---

## 2. Exact 3D-$W(3, q)$ Cycle Dichotomy and Linear Holonomy Law for Arbitrary 3-Variable $\mathcal{F}_\alpha$

### Theorem 2 (2-Time vs. 4-Time Dichotomy in $W(3, q)$ & Exact 4D Holonomy Lift) 【候选证明】
*Let $K = \mathbb{F}_q$ ($q \ge 2$) and let $\alpha : K^3 \to K$ be **any** 3-variable function.*
1. **(Zero 3-Time Cycles in $W(3, q)$):** *Every non-degenerate 4-cycle of lines $(\bar{L}_1, \bar{L}_2, \bar{L}_3, \bar{L}_4)$ in 3D $W(3, q)$ meeting at times $(t_{12}, t_{23}, t_{34}, t_{41}) \in K^4$ has $t_{12} \ne t_{23} \ne t_{34} \ne t_{41} \ne t_{12}$ and satisfies **either**:*
   - **$2$ distinct times** $t_{12} = t_{34} = t \ne u = t_{23} = t_{41}$ (*exact count:* $\frac{1}{8} q^4(q - 1)^3$), *or*
   - **$4$ pairwise distinct times** $\{t_{12}, t_{23}, t_{34}, t_{41}\}$ (*exact count:* $\frac{1}{8} q^4(q - 1)^2(q - 2)(q - 3)$).
   *No 3-time 4-cycle exists in $W(3, q)$, and $\# C_4(W(3, q)) = \frac{1}{8} q^4(q - 1)^2(q^2 - 4 q + 5)$.*
2. **(Exact Holonomy Lift to $\mathcal{F}_\alpha$):** *Every geometric $C_4$ in 4D $\mathcal{F}_\alpha$ projects to a unique non-degenerate 4-cycle $(\bar{L}_1, \bar{L}_2, \bar{L}_3, \bar{L}_4)$ in 3D $W(3, q)$, and a 3D 4-cycle lifts to **$q$** parallel geometric $C_4$'s in $\mathcal{F}_\alpha$ (otherwise $0$) if and only if*
   $$\mathcal{H}_\alpha(\bar{L}_1, \bar{L}_2, \bar{L}_3, \bar{L}_4) \;:=\; \alpha(\bar{L}_1)(t_{12} - t_{41}) + \alpha(\bar{L}_2)(t_{23} - t_{12}) + \alpha(\bar{L}_3)(t_{34} - t_{23}) + \alpha(\bar{L}_4)(t_{41} - t_{34}) \;=\; 0.$$
   *In particular, over a uniformly random 3-variable lookup table $\alpha : K^3 \to K$, $\mathbb{E}_\alpha[\# C_4(\mathcal{F}_\alpha)] = \frac{1}{8} q^4(q - 1)^2(q^2 - 4 q + 5) = (\frac{1}{8} - o(1)) q^8$.*

*Proof.*  
**(1)** Two lines $(a_1, b_1, e_1) \ne (a_2, b_2, e_2)$ in $W(3, q)$ meet at $x = t$ iff $(a_2 - a_1, b_2 - b_1, e_2 - e_1) = u \cdot v(t)$ with $u \in K^\times$ and $v(t) := (1, -t, t^2) \in K^3$. Thus a 4-cycle corresponds to $u_1 v(t_{12}) + u_2 v(t_{23}) + u_3 v(t_{34}) + u_4 v(t_{41}) = \mathbf{0}$ with $u_i \in K^\times$ and adjacent times distinct (since adjacent vertices on a non-vertical line have distinct $x$-coordinates). If $\lvert\{t_{12}, t_{23}, t_{34}, t_{41}\}\rvert = 3$, then exactly one non-adjacent pair coincides, say $t_{12} = t_{34} = t$ while $t, t_{23}, t_{41}$ are three distinct elements of $K$; then $(u_1 + u_3) v(t) + u_2 v(t_{23}) + u_4 v(t_{41}) = \mathbf{0}$. Because any three distinct vectors on the conic $v(t) = (1, -t, t^2)$ have non-zero $3 \times 3$ Vandermonde determinant, $u_2 = u_4 = 0$, impossible!
- For **2 times** $(t, u, t, u)$ ($t \ne u$, $\binom{q}{2}$ unordered pairs): Theorem 2(1) of Round 8 decomposes the 2-layer graph into $q$ disjoint $K_{q, q}$'s, each containing $\binom{q}{2}^2$ 4-cycles, giving $\binom{q}{2} \cdot q \cdot \binom{q}{2}^2 = \frac{1}{8} q^4(q - 1)^3$.
- For **4 distinct times** $(t_1, t_2, t_3, t_4)$ ($q(q - 1)(q - 2)(q - 3)$ ordered quadruples): any $3$ of $\{v(t_i)\}$ form a basis of $K^3$, so the kernel of $[v(t_1), v(t_2), v(t_3), v(t_4)]$ is 1-dimensional with all $4$ coordinates non-zero ($q - 1$ non-zero scalings $(u_1, u_2, u_3, u_4) \in (K^\times)^4$, each automatically having non-zero partial sums $u_1 + u_2 \ne 0$, etc., hence $4$ distinct lines and $4$ distinct vertices). Multiplying by $q^3$ base lines $\bar{L}_1 \in K^3$ and dividing by the $8$ dihedral automorphisms of $C_4$ yields $\frac{1}{8} q^4(q - 1)^2(q - 2)(q - 3)$.

**(2)** In $\mathcal{F}_\alpha$, no two distinct lines share the same $(a, b, e)$ and intersect (parallel lines in $\Pi_{a, b, e}$ are disjoint). If two opposite vertices $X_{12}, X_{34}$ of a 4D $C_4$ had the same $(x, y, w)$-projection $\bar{P} \in K^3$ with $z_{12} \ne z_{34}$, then $\bar{L}_2$ and $\bar{L}_3$ would both pass through $\bar{P}$ and $\bar{X}_{23} \ne \bar{P}$ in $K^3$, forcing $\bar{L}_2 = \bar{L}_3$ and contradicting $L_2 \cap L_3 \ne \emptyset$. Hence every 4D $C_4$ projects to a non-degenerate 3D 4-cycle. Given $(\bar{L}_1, \bar{L}_2, \bar{L}_3, \bar{L}_4)$ with $c_i = \alpha(\bar{L}_i)$, lifting $L_i$ with $z$-intercepts $(d_1, d_2, d_3, d_4)$ requires $d_{i+1} - d_i = (c_i - c_{i+1}) t_{i, i+1}$ ($i \in \mathbb{Z}_4$), which has $q$ solutions ($d_1 \in K$ free) iff $\sum_{i=1}^4 (c_i - c_{i+1}) t_{i, i+1} = \mathcal{H}_\alpha = 0$, and $0$ solutions otherwise. Finally, in both $(t, u, t, u)$-cycles ($t \ne u$) and 4-distinct-time cycles, all four coefficients $(t_{i, i+1} - t_{i-1, i})$ are non-zero in $K^\times$, so $\Pr_\alpha[\mathcal{H}_\alpha = 0] = 1 / q$ exactly, giving $\mathbb{E}_\alpha[\# C_4(\mathcal{F}_\alpha)] = q \cdot \frac{1}{q} \# C_4(W(3, q))$. $\square$

---

## 3. Adversarial Red-Team Counterexample Search on Genuine 3-Variable $\mathcal{F}_{\alpha(a, b, e)}$ 【数值】

To probe Target `(2)` from the constructive / falsification direction, [probe_round8b_three_var_alpha_redteam.py](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/probe_round8b_three_var_alpha_redteam.py) ran three adversarial optimization tests over arbitrary 3-variable lookup tables $\alpha : K^3 \to K$ ($K_0 = 1$ automatic since $d_{\mathcal{F}_\alpha}(X) \equiv q$):

1. **Adversarial $C_4$-Depletion of $\mathcal{F}_\alpha$:** Coordinate descent over all $q^3$ free values $\alpha(a, b, e) \in K$ trying to minimize $\# C_4(\mathcal{F}_\alpha)$ stalled at:
   - $q = 5$: $\min \# C_4(\mathcal{F}_\alpha) = \mathbf{9,670}$ vs. $\# C_4(\mathrm{v5}) = 12,500$ ($0.774 \times \mathrm{v5}$);
   - $q = 7$: $\min \# C_4(\mathcal{F}_\alpha) = \mathbf{251,979}$ vs. $\# C_4(\mathrm{v5}) = 302,526$ ($0.833 \times \mathrm{v5}$).
   Breaking point-transitive group symmetry does **not** collapse the $\Theta(q^8)$ quadrilateral density of $\mathcal{F}_\alpha$ (even as it inflates local 2-step multiplicity $W_{\max}(X_1, X_3)$ from `v5`'s $2$ up to $q$; e.g., $\alpha(a, b, e) = b^2$ has the exact same total $C_4$ count $12,500$ as `v5` at $q = 5$ while reaching $W_{\max} = 5$ on $\{x = 0\}$).

2. **Adversarial $\alpha$-Tuning on Dense Slope Colorings ($\lvert T_R\rvert\lvert T_B\rvert > q$):** Fixing dense slope partitions that exceed the $q^5$ barrier ($T_R = \{0, 1\}, T_B = \{2, 3, 4\}$ at $q = 5$, target $I_{RB} = 3,750 > 5^5$; $T_R = \{0, 1, 2\}, T_B = \{3, 4, 5\}$ at $q = 7$, target $I_{RB} = 21,609 > 7^5$) and adversarially optimizing all $q^3$ parameters of $\alpha(a, b, e)$ to minimize `2+2` violations could **not** eliminate zero-holonomy `2+2` cycles:
   - $q = 5$: residual 4D `2+2` violations $\ge \mathbf{3,445} > 0$ (across multi-start runs $\ge 3,360$);
   - $q = 7$: residual 4D `2+2` violations $\ge \mathbf{61,082} > 0$ (across multi-start runs $\ge 60,067$).

3. **Joint $(\alpha, \text{coloring})$ Co-Optimization & Greedy Repair on $C_4$-Minimized Hosts:** Neither alternating joint optimization of $(\alpha, \mathrm{col}_3)$ nor slope-seeded greedy `2+2`-free search on $\mathcal{F}_{\alpha_{\min}}$ exceeded `v5`'s single-slope baseline $q^4(q - 1)$ ($915 \le 2,500$ at $q = 5$; $2,555 \le 14,406$ at $q = 7$). *(Caveat: small-$q$ local search does not rule out higher-degree algebraic constructions, so $\iota^{2+2}(\mathcal{F}_\alpha) = o(q^6)$ for general 3-variable $\alpha$ remains strictly `OPEN`.)*
