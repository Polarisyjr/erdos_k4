# Channel B Cross-Slice Core: Zero-Deletion Continuum Dual Certificate, Universal Slice Negative Inertia, & Exact Linear-Operator Barriers

**Date:** 2026-12-16  
**Verification Scripts:**  
- [probe_channelB_cross_slice.py](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/probe_channelB_cross_slice.py) (`--self-test`, `EXIT 0`)  
- [probe_channelB_cross_slice.cpp](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/probe_channelB_cross_slice.cpp) ($\mathbb{F}_q^4$ dispersed ILS & weak-Sidon benchmark across $q \in \{2, 3, 4, 5, 7\}$)

---

## 1. Exact 4D-to-3D Tomographic $C_4$ Multiplicity & Point-Degree Variance Transfer Law

### Theorem 1.1 (Tomographic $C_4$ Decomposition & Slice-to-4D Variance Identity)
Let $\mathcal{L} \subseteq \mathrm{Lines}(\mathbb{F}_q^4)$ ($M = |\mathcal{L}|$) and let $\mathcal{H}$ be the $N = q(q^3 + q^2 + q + 1)$ affine 3-hyperplanes $H \subset \mathbb{F}_q^4$.
1. **Tomographic $C_4$ Multiplicity:** Every non-degenerate $C_4$ of lines $(L_1, L_2, L_3, L_4)$ meeting cyclically at four distinct finite points $X_1, X_2, X_3, X_4 \in \mathbb{F}_q^4$ lies inside $\operatorname{aff}(X_1, X_2, X_3, X_4)$, which has affine dimension $2$ (planar $C_4$, contained in $q + 1$ slices $H \in \mathcal{H}$) or $3$ (spatial skew $C_4$, contained in a unique slice $H \in \mathcal{H}$), never $4$:
   $$\sum_{H \in \mathcal{H}} C_4(\mathcal{L}_H) \;=\; C_4^{\mathrm{spatial}}(\mathcal{L}) + (q + 1)\, C_4^{\mathrm{planar}}(\mathcal{L}). \tag{1.1}$$
   In particular, $\mathcal{L}$ is $C_4$-free in $\mathbb{F}_q^4$ if and only if $\mathcal{L}_H$ is $C_4$-free in every 3-slice $H \in \mathcal{H}$.
2. **Exact Point-Degree Dispersion Identity:** On every slice $H \in \mathcal{H}$ with $m_H = |\mathcal{L}_H|$ and mean point degree $\mu_H := m_H / q^2 = \frac{1}{q^3}\sum_{X \in H} d_H(X)$,
   $$\Delta_H(\mathbf{1}) := \frac{m_H^2}{q^2} - \frac{2 I_H}{q} \;=\; q^2 \Big(\mu_H - \operatorname{Var}_{X \in H}\big(d_H(X)\big)\Big), \tag{1.2}$$
   and summing over all $H \in \mathcal{H}$ cancels $\frac{2 I(\mathcal{L})}{q}$ identically to yield
   $$\sum_{H \in \mathcal{H}} \Delta_H(\mathbf{1}) \;=\; -q^4 \operatorname{Var}_{X \in \mathbb{F}_q^4}\big(d_{\mathcal{L}}(X)\big) + \frac{2 P(\mathcal{L})}{q} + \left(q + 1 + \frac{1}{q}\right) M. \tag{1.3}$$

*Proof.* (1.1) $L_i = \operatorname{aff}(X_{i-1}, X_i) \subseteq \operatorname{aff}(X_1, X_2, X_3, X_4)$, and 4 points span an affine subspace of dimension $\le 3$. (1.2) $2 I_H = \sum_{X \in H} d_H(X)^2 - q m_H = q^3(\mu_H^2 + \operatorname{Var}(d_H)) - q m_H$; dividing by $q$ and subtracting from $m_H^2 / q^2 = q^2 \mu_H^2$ gives $q^2(\mu_H - \operatorname{Var}(d_H))$. (1.3) Combine $\sum_H m_H^2 = (q^2 + q + 1)M + M(M - 1) + 2 q(I + P)$, $\sum_H 2 I_H = 2(q + 1)I$, and $2 I = \frac{M^2}{q^2} + q^4 \operatorname{Var}(d_{\mathcal{L}}) - q M$. $\square$

---

## 2. Zero-Edge-Deletion Continuum Dual Certificate Down to the Exact Ramanujan Wall $\alpha = 0$

In [conlon_shared_labels.md](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/proofs/conlon_shared_labels.md) §2 Steps 3–4, deleting up to $\epsilon q^2$ heavy-plane edges per line introduced an $O(\epsilon)$ PSD shift $\xi = \rho(1 + \epsilon q) \ge \epsilon = \Theta(1)$ into $C_*$ and $D_H$, blinding $D_H$ to sublinear negative eigenvalues $\lambda_i(A_H) \in [-\epsilon q, 0)$. Eliminating edge deletion altogether pushes the dual certificate continuously down to the exact $\Theta(\sqrt{q})$ Ramanujan/Fourier wall:

### Theorem 2.1 (Quadratic Parallel-Pencil Variance Lemma, Sublinear Continuum Rank Bound, & Exact $\alpha = 0$ Rank-1 Tightness)
1. **Quadratic Parallel-Pencil $\mathrm{PG}(2, q)$ Variance Bound (Zero Edge Deletion):** For any $C_4$-free $\mathcal{A} \subseteq \mathrm{Lines}(\mathbb{F}_q^4)$ and $f \in \mathbb{R}^{\mathcal{A}}$, let $w_{L, \Pi} = \sum_{M \subset \Pi,\, M \sim L} f_M$. In any affine 2-plane $\Pi$ whose main pencil is a parallel class $L_1, \dots, L_t$ ($t \ge 2$) plus at most one exceptional line $E_\Pi$ ([conlon_path_bounds.md](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/proofs/conlon_path_bounds.md) §1), parallel lines do not intersect in $A$, so $w_{L_i, \Pi} = f_{E_\Pi}$ and $w_{E_\Pi, \Pi} = \sum_{i=1}^t f_{L_i}$, yielding
   $$\sum_{L \subset \Pi} |w_{L, \Pi}|^2 \;\le\; t |f_{E_\Pi}|^2 + t \sum_{i=1}^t |f_{L_i}|^2 \;\le\; (m_\Pi - 1) \sum_{M \subset \Pi} |f_M|^2 \qquad \big(O(m_\Pi^2), \text{ not } O(m_\Pi^3)\big). \tag{2.1}$$
   In Branch **B2** ($m_a \ge \eta q^2$, zero dependence on Route A v10), finite-star 2-planes satisfy $\sum_{\Pi \text{ star}} m_\Pi^3 \le q^2 \sum_{\ell \subset \mathrm{PG}(3,q)}(r_\ell + 1)^3 \ll_\eta q^6$ ([conlon_b2_round3.md](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/proofs/conlon_b2_round3.md)), while parallel-pencil 2-planes contribute $\le \sum_{\Pi : m_\Pi \ge 2} m_\Pi^2 \le 2(I + P) = O(q^6)$. Whole-line Markov pruning deletes $\le \epsilon q^4$ lines with **zero edge deletion** among remaining lines $\mathcal{A}'$, reducing the PSD shift to the geometric floor $\xi = \rho = \frac{q+1}{q^2+q+1} = \frac{1}{q} + O(q^{-2})$ while maintaining $\sum_{H \in \mathcal{H}} \|E_H f\|_2^2 \ll_{\eta, \epsilon} q \|f\|_2^2$. *(In Branch **B1**, substituting Route A v10's quantitative saving $\sum_X b_X \ll q^{5-\beta}$ drops $\xi$ to $O(q^{-\beta/2}) = o(1)$ with $T = O(\sqrt{q})$.)*
2. **Sublinear Continuum Dual Certificate ($\forall \alpha \in (0, 1/2]$):** On the pruned B2 core $\mathcal{A}'$, for **every** $\alpha \in (0, 1/2]$, if bounded slice labels $|Z_{H, L}| \le 1$ ($L \subset H$) satisfy
   $$\sum_{H \in \mathcal{H}} \big(\Delta_H(z_H)\big)_+ \;\ge\; \delta\, q^{11/2 + \alpha} \tag{2.2}$$
   (detecting any super-$\sqrt{q}$ negative correlation $\Delta_H(z_H) \gg q^{3/2 + \alpha}$, i.e., $\lambda \ll -q^{1/2 + \alpha}$), then taking $\tau = c_0(\delta) q^{-1/2 + \alpha} \gg \rho \approx q^{-1}$ yields $\|B_{\mathrm{cert}}\|_{\mathrm{op}} \ll_\eta q^{3/4 - \alpha/2}$ and $\langle B_{\mathrm{cert}}, Z \rangle_F \gg_\delta q^{19/4 + \alpha/2}$, forcing for every completion with $\|Z\|_F = O(q^4)$:
   $$\|Z\|_* \;\gg_{\delta, \eta}\; q^{4 + \alpha} \qquad \text{and} \qquad \operatorname{rank}_{\mathbb{R}}(Z) \;\gg_{\delta, \eta}\; q^{2 \alpha}. \tag{2.3}$$
3. **Sharp Rank-1 Barrier at $\alpha = 0$ ($\Delta_H \asymp q^{3/2}$):** At $\alpha = 0$ ($\sum_H (\Delta_H(z_H))_+ \asymp M q^{3/2} \asymp \delta q^{11/2}$), no super-constant rank bound can hold: a **real-rank-1** matrix $Z_{H, L} = u_H v_L$ ($u_H \in \{0, 1\}$, $v_L \in \{\pm 1\}$ aligned with a single global Fourier character / near-null vector of $\mathcal{M}^\top \mathcal{M}$) achieves $\sum_H (\Delta_H(z_H))_+ \approx 0.6\, M q^{3/2}$ across $q = 3, 4, 5$. $\square$

---

## 3. Universal Slice Negative Inertia & Exact Linear 2-Step / Point-Lifted / Kikuchi Operator Barriers

### Theorem 3.1 (Universal Slice Negative Inertia & Exact 2-Step / Point-Lifted / Kikuchi Laws)
1. **Universal $L^1$ Negative Spectrum & $\Theta(q^2)$ Negative Inertia on Every Channel B Slice (Including Expanders):** For every $C_4$-free 3D slice $\mathcal{F}_H$, combining $\operatorname{Tr}(A_H) = 0$ and $\operatorname{Tr}(A_H^2) = 2 I_H$ with Hölder's inequality $(\sum |\lambda_i|^2)^3 \le (\sum |\lambda_i|)^2(\sum \lambda_i^4)$ and Cauchy–Schwarz on $\{\lambda_i < 0\}$ gives
   $$\sum_{\lambda_i(A_H) < 0} |\lambda_i(A_H)| \;\ge\; \frac{(2 I_H)^{3/2}}{2\sqrt{\operatorname{Tr}(A_H^4)}}, \qquad n_-(A_H) \;\ge\; \frac{(2 I_H)^2}{4\operatorname{Tr}(A_H^4)}. \tag{3.1}$$
   When $I_H \asymp q^3$, $\max_L \deg_H(L) \le C q$, and $\max_{X \in H} d_H(X) \le C\sqrt{q}$, $\operatorname{Tr}(A_H^4) = O(q^4)$ ([route1_3d_counterexample_4d_rescue_and_separable_bounds.md](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/proofs/route1_3d_counterexample_4d_rescue_and_separable_bounds.md) Theorem 1.7), forcing $\sum_{\lambda_i < 0} |\lambda_i(A_H)| \gg q^{5/2}$ and $n_-(A_H) \gg q^2$.
2. **Zero-Error 2-Step Non-Backtracking Restriction & Skew-Disjointness Barrier:** Let $B$ be the global 4D distinct-point 2-walk matrix ($B_{L, N} = \#\{M \in \mathcal{A}\setminus\{L, N\} : L \cap M = \{X\},\, M \cap N = \{Y\},\, X \ne Y\}$) and $B_H$ the slice operator.
   - Since $X \ne Y \in H \implies M = \operatorname{aff}(X, Y) \subset H$, **$B_H = R_H B R_H^\top$ holds identically with zero error**, and $B = A^2 - \mathcal{M}^\top(D_{\mathrm{pt}} - 2 I_{\mathrm{pt}})\mathcal{M} - q I \succeq -\big(\frac{(C+2)^2}{4} q^2 - q(q - 1)\big) I$ whenever $\max_X d_{\mathcal{A}}(X) \le C q$, so $\frac{1}{Q}\sum_H R_H^\top B_H^{\mathrm{skew}} R_H \succeq -O(1) I$ on $\mathbf{1}^\perp$ despite $B_H^{\mathrm{skew}}$ having $\Theta(q^2)$ eigenvalues of scale $-\Theta(q)$ in slices.
   - **Exact Skew-Disjointness Identity:**
     $$\sum_{H \in \mathcal{H}} \left\| B_H^{\mathrm{skew}} R_H f - \frac{1}{Q} R_H B^{\mathrm{skew}} f \right\|_2^2 \;=\; \sum_{H \in \mathcal{H}} \left\| B_H^{\mathrm{skew}} R_H f \right\|_2^2 - \frac{1}{Q} \left\| B^{\mathrm{skew}} f \right\|_2^2. \tag{3.2}$$
     Because each skew pair $(L, N)$ spans a **unique** 3-slice $H = \operatorname{aff}(L, N)$ (multiplicity $1$, losing the $q + 1$ coplanar $\mathrm{PG}(2, q)$ overlap), the $Q$ skew 2-step neighborhoods of $L$ are pairwise disjoint, saturating (3.2) at $\Theta(q^4)\|f\|_2^2$ on expander slices.
3. **Point-Lifted Commutation Isomorphism:** For $F_H := \mathcal{M}_H A_H \mathcal{M}_H^\top \in \mathbb{R}^{q^3 \times q^3}$, $\operatorname{spec}_{\ne 0}(F_H) = \{\lambda_i(A_H)(\lambda_i(A_H) + q)\}_{i=1}^{m_H}$ and $\frac{1}{N_1}\sum_H \widetilde{R}_{\mathrm{pt}, H}^\top F_H \widetilde{R}_{\mathrm{pt}, H} = \frac{1}{q^2 + 1}\mathcal{M} A \mathcal{M}^\top > -\frac{1}{4} I_{\mathrm{pt}}$ unconditionally; however, $\widetilde{R}_{\mathrm{pt}, H}^\top \mathcal{M}_H = \mathcal{M} R_H^\top$ holds with zero error, so $W_{\mathrm{pt}} = \mathcal{M} W_{\mathrm{line}} \mathcal{M}^\top$ conjugates 1-step line intertwining without changing the $\alpha = 0$ threshold.
4. **Kikuchi / Girth-10 Moore-Bound Saturation:** In 4D ($|V_L| = q^4$ points, $|V_R| = \delta q^4$ lines), non-backtracking bipartite 4-paths have average multiplicity $\asymp \delta^2 < 1$ across $q^8$ point pairs (and line 2-paths have average multiplicity $\asymp \delta < 1$ across $\delta^2 q^8$ line pairs), sitting at/below the exact bipartite girth-10 Moore threshold: no purely graph-theoretic Kikuchi operator on $G_{\mathrm{inc}}$ ignoring flat $\mathbb{F}_q^4$ vector-space / pencil holonomy can beat $\Theta(q^4)$ without simultaneously refuting Erdős's Girth Conjecture at $k = 4$. $\square$

---

## 4. All-Characteristic Weak-Sidon $q^{7/2}$ Constructions & $\mathbb{F}_q^4$ ($q = 2, 3, 4, 5, 7$) Benchmark

### Theorem 4.1 (All-Characteristic Point-Regular Weak-Sidon $q^{7/2}$ $C_4$-Free Families)
1. **Odd Characteristic:** On $\{(x, b + m x, z_0 + m^2 x, w_0 + b x) : m \in A,\, b, z_0, w_0 \in \mathbb{F}_q\}$, any additive weak-Sidon set $A \subseteq \mathbb{F}_q$ (no 4 pairwise distinct elements with $m_1 + m_3 = m_2 + m_4$; 3-APs permitted) yields a point-regular ($d(X) \equiv |A|$) $C_4$-free family of size $|A| q^3 \ge (1 - o(1)) q^{7/2}$.
2. **Characteristic 2 ($q = 2^k$):** On $\{(x, b + m x, z_0 + m^2 x, w_0 + m b x) : m \in A,\, b, z_0, w_0 \in \mathbb{F}_q\}$, any multiplicative weak-Sidon set $A \subseteq \mathbb{F}_{2^k}^\times$ (no 4 pairwise distinct elements with $m_1 m_3 = m_2 m_4$) yields a point-regular $C_4$-free family of size $|A| q^3 \ge (1 - o(1)) q^{7/2}$ (achieving $M = 192 = 1.500 q^{3.5}$ at $q = 4$, and $M = 237 = 1.852 q^{3.5}$ after greedy completion). $\square$

| Field $\mathbb{F}_q^4$ | Best Weak-Sidon $+$ Greedy $M$ ($M / q^4$, $M / q^{3.5}$) | Best Dispersed (B1-like) ILS $M$ ($M / q^4$, $M / q^{3.5}$) |
| :---: | :---: | :---: |
| $\mathbb{F}_3^4$ | $102$ ($1.259,\; 2.181$) | $96$ ($1.185,\; 2.053$) |
| $\mathbb{F}_4^4$ | $237$ ($0.926,\; 1.852$) | $197$ ($0.770,\; 1.539$) |
| $\mathbb{F}_5^4$ | $423$ ($0.677,\; 1.513$) | $344$ ($0.550,\; 1.231$) |
| $\mathbb{F}_7^4$ | $1458$ ($0.607,\; 1.607$) | $804$ ($0.335,\; \mathbf{0.886}$) |

Notice that dispersed B1-like families drop **strictly below $q^{3.5}$** by $q = 7$ ($0.886 q^{3.5}$), and breaking the $\alpha = 0$ expander slice regime analytically requires **non-linear cross-slice pencil coupling** (comparing the unique-transversal incidence maps across slices $H_1, H_2, H_3$ rotating around a 2-plane $\Pi$ or line $L$ via flat $\mathbb{F}_q^4$ affine holonomy, rather than linear slice-restriction variance).
