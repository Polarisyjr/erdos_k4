# Algebraic & Group-Orbit Red-Team: 4D Nilpotent Group Barriers, Record $\approx 1.61\, q^{7/2}$ Contact-Arc Lines in $\mathbb{F}_q^4$, & Edge-Restricted Wenger Girth-10 Bounds

**Date:** 2026-12-16  
**Verification Scripts:**  
- [probe_redteam_algebraic_constructions.py](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/probe_redteam_algebraic_constructions.py) (`EXIT 0`)  
- [probe_redteam_algebraic_constructions.cpp](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/experiments/probe_redteam_algebraic_constructions.cpp) (`-Wall -Wextra -Werror`, `EXIT 0`)

---

## 1. Complete Girth-10 Classification of 4D Unipotent / Nilpotent Group Coset Graphs ($|G| = q^4$)

At $k = 3$ (generalized quadrangle $W(q)$, girth $8$, $q^3$ points, $q^4$ edges) and $k = 5$ (generalized hexagon $G_2(q)$, girth $12$, $q^5$ points, $q^6$ edges), the open Schubert cell is governed by 1-parameter root subgroups $H_t$ ($|H_t| = q$) inside a unipotent group of order $q^3$ (class 2 Heisenberg) and $q^5$ (class 5 $G_2$ unipotent), respectively. By the Lazard correspondence ($p \ge 5$), every group of order $p^4$ and exponent $p$ is $(\mathfrak{g}, *_{\mathrm{BCH}})$ for one of three 4D nilpotent Lie algebras: abelian $\mathbb{F}_p^4$ (class 1), $\mathfrak{h}_3 \oplus \mathbb{F}_p$ (class 2), or the unique class-3 filiform Lie algebra $\mathfrak{f}_4 \cong \mathfrak{u}(\mathrm{Sp}_4(\mathbb{F}_p))$ ($[e_1, e_2] = e_3,\ [e_1, e_3] = e_4$).

### Theorem 1.1 (Exact BCH Degree-5 $\mathbb{P}^1$ Holonomy & $\Theta(q^{1/2})$ Collapse in $\mathfrak{f}_4 \cong \mathfrak{u}(\mathrm{Sp}_4(\mathbb{F}_q))$)
Let $G = (\mathfrak{f}_4, *_{\mathrm{BCH}})$ over $\mathbb{F}_q$ ($\operatorname{char}(\mathbb{F}_q) \ge 5$), and consider 1-parameter subgroups $H(t) = \{\exp(s X(t)) : s \in \mathbb{F}_q\}$ along any polynomial curve $X(t) = e_1 + t e_2 + f(t) e_3 + g(t) e_4 \in \mathfrak{f}_4$ ($t \in T \subseteq \mathbb{F}_q$, $|T| = d$). In the bipartite coset incidence graph between $G$ ($q^4$ points) and $\bigsqcup_{t \in T} G / H(t)$ ($d q^3$ lines, $d q^4$ edges):
1. **Exact BCH 4-Cycle Criterion:** Non-backtracking 8-cycles $h_1 h_2 h_3 h_4 = 1$ ($\iff \mathrm{BCH}(s_1 X(t_1), s_2 X(t_2)) = \mathrm{BCH}(-s_4 X(t_4), -s_3 X(t_3))$) projectivize to a single homogeneous **degree-5 polynomial equation on $\mathbb{P}^1$**:
   $$P_{t_1, t_2, t_3, t_4}(u) := L_g(u)\, Q_t(u)^2 - L_f(u)\, Q_f(u)\, Q_t(u) + \frac{1}{3} L_f(u)^2\, C_t(u) = 0. \tag{1.1}$$
2. **Flat vs Curved Dichotomy:**
   - If $\deg f, \deg g \le 1$, then $L_f = L_g \equiv 0$, $C_6 = 0$ identically, and $C_8$ occurs iff $t_1 + t_3 = t_2 + t_4$; appending $\exp(\mathbb{F}_q e_3)$ introduces a $C_8$ iff $2 t_2 = t_1 + t_3$. Thus $T = \{e_1 + t e_2 : t \in A_{\mathrm{Sidon}}\} \cup \{e_3\}$ achieves girth $\ge 10$ with $d(q) = (1 + o(1)) q^{1/2}$ ($e = \Theta(N^{9/8})$), and this is tight on all flat curves.
   - If $\max(\deg f, \deg g) \ge 2$, inhomogeneity fixes scale $\lambda = -2 L_f(u) / Q_t(u)$ and produces $\mathbb{F}_q$-rational roots on a positive fraction of $(t_1, t_2, t_3, t_4) \in \mathbb{F}_q^4$ (even on the unique automorphism-orbit twisted cubic $X(t) = e_1 + t e_2 + \frac{t^2}{2} e_3 + \frac{t^3}{6} e_4$, where $d_{\max}(p) = 3$ for all $p \in \{7, \dots, 23\}$).

### Theorem 1.2 (Universal Coplanarity & Planar-Arc Cap in $\mathfrak{h}_3 \oplus \mathbb{F}_q$)
For **every** $C_8$-free subset $T \subseteq \mathbb{P}(\mathfrak{h}_3 \oplus \mathbb{F}_q)$ of size $d \ge 4$, anti-symmetry under $3 \leftrightarrow 4$ ($Q_{(1,2,3,4)} + Q_{(1,2,4,3)} = 2 u_1 u_2 \omega_{12} \ne 0$) forces all of $T$ into a single 3D hyperplane ($z = 0$ up to $\mathrm{Aut}(\mathfrak{h}_3 \oplus \mathbb{F}_q)$), where $T$ projects to a **planar arc** in $\mathrm{PG}(2, q)$ (no 3 collinear) whose $\binom{d}{2}$ pairs induce pairwise disjoint weighted orbits in $((\mathbb{F}_q^3 \setminus \{0\}) \times \mathbb{F}_q^\times)/\mathbb{F}_q^\times$, capping $d(q) = O(q^{1/2})$ ($d_{\max}(p) = (1.62 \pm 0.08)\sqrt{p}$ across all primes $5 \le p \le 47$). $\square$

---

## 2. New Record Constant ($\approx 1.61\, q^{7/2}$) for Girth-$\ge 10$ Affine Lines in $\mathbb{F}_q^4$ & 4D $\mathcal{T}_q$ Householder Barrier

### Theorem 2.1 (Non-Conic Contact-Arc Affine Line Families in $\mathbb{F}_q^4$ Beating the Weak-Sidon $\sqrt{2}\, q^{7/2}$ Parabola Ceiling)
Let $q$ be an odd prime power. The class-2 group $U = H_3(\mathbb{F}_q) \times \mathbb{F}_q$ acts simply transitively on $\mathbb{F}_q^4$ via affine transformations in $\mathrm{AGL}_4(\mathbb{F}_q)$ with $N^2 = 0$ generators, so every 1-parameter coset $g H_P$ ($P = [u_1 : u_2 : u_4] \in \mathrm{PG}(2, q) \setminus \{[0 : 0 : 1]\}$) is an **exact straight affine line** lying inside the single 5D Plücker contact hyperplane $p_{03} + \frac{1}{2} p_{12} = 0$:
$$L(x_0, y_0, w_0, z_0;\; u_1, u_2, u_4) = \Big\{\big(x_0 + s u_1,\; y_0 + s u_2,\; w_0 + \tfrac{1}{2} s(x_0 u_2 - y_0 u_1),\; z_0 + s u_4\big) : s \in \mathbb{F}_q\Big\}. \tag{2.1}$$
1. **Breaking the Parabola Ceiling:** Restricting $P$ to the conic parabola $[1 : m : m^2]$ recovers the v1 Standard Host ([routeA_v1_standard_host.md](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/proofs/routeA_v1_standard_host.md), lying in **two** Plücker hyperplanes $\mathrm{Gr}(2, 5) \cap H_1 \cap H_2$, capped at $(1 + o(1))q^{7/2}$ by [routeA_v7_plucker_and_projective_hosts.md](file:///mnt/raid0/Jirong/icml/erdos-girth-k4/proofs/routeA_v7_plucker_and_projective_hosts.md) Theorem 1), where even weak-Sidon slope sets obey the strict pigeonhole ceiling $\binom{d}{2} \le q \implies d \le \sqrt{2 q} + \frac{1}{2} \approx 1.414\sqrt{q}$.
2. **Non-Conic Contact-Arc Construction:** Choosing a **non-conic** orbit-disjoint planar arc $\mathcal{A} \subset \mathrm{PG}(2, q) \setminus \{[0:0:1]\}$ (Veronese rank $6$) yields a point-regular ($d(X) \equiv |\mathcal{A}|$), **bipartite-girth-$\ge 10$ ($C_3 = C_4 = 0$)** family of $|\mathcal{A}|\, q^3$ affine lines in $\mathbb{F}_q^4$ that strictly exceeds the $\sqrt{2}\, q^{7/2}$ parabola ceiling for every prime $11 \le p \le 47$:
   - At $p = 11$: $\mathcal{A}_{11} = \{[1:0:0], [1:10:8], [1:1:0], [1:4:4], [0:1:9], [1:5:8]\}$ ($|\mathcal{A}_{11}| = 6$, $\binom{6}{2} = 15 > 11$) gives **$7{,}986 \approx 1.809\, p^{7/2}$** affine lines with $C_3 = C_4 = 0$ (vs $6{,}655$ weak-Sidon ceiling and $3{,}993$ standard Sidon);
   - At $p = 47$: $|\mathcal{A}_{47}| = 11$ ($\binom{11}{2} = 55 > 47$) gives **$1{,}142{,}053 \approx 1.605\, p^{7/2}$** affine lines with $C_3 = C_4 = 0$.

### Theorem 2.2 (Exact 4D Lift Barriers for $\mathcal{T}_q$ & Quadratic Plücker Congruences)
1. **2-Plane Fiber Cap:** Any 4D line family $\mathcal{L} \subseteq \mathrm{Lines}(\mathbb{F}_q^4)$ projecting onto $\mathcal{T}_q \subseteq \mathrm{Lines}(\mathbb{F}_q^3)$ places each fiber inside an affine 2-plane $\pi^{-1}(L_{a, b}) \cong \mathbb{F}_q^2$, forcing $|\mathcal{L}| \le q^2(q + 2) = q^3 + 2 q^2 \ll q^{7/2}$.
2. **2D Householder Rotation Holonomy:** On any 4-parameter quadratic osculating lift $L_{a,d;b,c} = \{(x, a x + b, f(a, d)x + \nabla f(a, d)\cdot(b, c) + \gamma(a, d), d x + c)\}$ with nondegenerate Hessian $\nabla^2 f$ (both elliptic and hyperbolic), each step transition $M_{v_1, v_2} \in \mathrm{O}_2(\mathbb{F}_q, \nabla^2 f)$ is a 2D Householder reflection ($\det M = -1,\ M^2 = I_2$). Unlike 1D scalar reflections $(-1)^4 = +1$ in 3D $\mathcal{T}_q$, the 4-fold 2D rotation $R = M_4 M_3 M_2 M_1 \in \mathrm{SO}_2(\mathbb{F}_q, \nabla^2 f)$ satisfies $\det(I_2 - R) \ne 0$ generically, producing $\Theta(q^8)$ $C_4$'s for all $\gamma(a, d)$. $\square$

---

## 3. Curved Polynomial Bipartite Systems on $\mathbb{F}_q^4 \sqcup \mathbb{F}_q^4$: Super-Sidon $\Omega(N^{8/7})$ Wenger Lower Bound & $O(N^{19/16})$ Cap

### Theorem 3.1 (Exact Sidon-Intersection Equivalence, $\Omega(q^{4/7})$ Lower Bound, & $O(q^{3/4})$ Upper Bound for $W_3(q; S)$)
Consider the edge-restricted 4D Wenger bipartite graph $W_3(q; S)$ on $\mathbb{F}_q^4 \sqcup \mathbb{F}_q^4$ ($N = 2 q^4$ vertices, $|S|\, q^4$ edges) with incidence $x_k + a_k = a_1 x_1^{k-1}$ ($k = 2, 3, 4$) and $x_1 + a_1 \in S \subseteq \mathbb{F}_q$:
1. **Exact Girth-$\ge 10$ Equivalence:** By $4 \times 4$ Vandermonde nonsingularity, $W_3(q; S)$ contains zero $C_4$, zero $C_6$, and zero 3- or 4-distinct-$x_1$ $C_8$'s; **it has girth $\ge 10$ (no $C_8$) if and only if $S_\Delta := S \cap (S - \Delta)$ is a Sidon set for every $\Delta \in \mathbb{F}_q^\times$**.
2. **Upper Bound ($e \le O(N^{19/16}) \ll N^{5/4}$):** Since $S_\Delta$ is Sidon, $r_S(\Delta)(r_S(\Delta) - 1) \le q - 1$ for all $\Delta \in \mathbb{F}_q^\times$; applying Jensen/Cauchy–Schwarz to $\sum_{\Delta \ne 0} r_S(\Delta) = |S|(|S| - 1)$ yields $|S| \le q^{3/4} + 1$ ($e = O(N^{19/16})$).
3. **Super-Sidon Lower Bound ($e = \Omega(N^{8/7}) \gg N^{9/8}$):** Counting all overlap types $|U \cup (U + \Delta)| \in \{4, 5, 6, 7, 8\}$ of witness pairs and applying probabilistic deletion yields **$|S|_{\max}(q) = \Omega(q^{4/7})$** ($e = \Omega(N^{8/7})$, empirically $|S|_{\max}(p) \approx 1.55\, p^{4/7}$ across 16 primes $5 \le p \le 79$), strictly exceeding both flat affine lines ($O(q^{1/2})$ in Theorem 2.1) and Lazebnik–Ustimenko $D(4, q)$ under $x_1 + a_1 \in S$ (which collapses via an exact Vieta quadratic conjugate root $\beta' = \beta + \delta(1 - \frac{2u}{X})$ to weak-Sidon $|S| \le \sqrt{2 q} + O(1)$, Theorem C.2). $\square$
