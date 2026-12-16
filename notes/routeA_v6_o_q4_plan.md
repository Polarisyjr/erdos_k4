# Route A v6 Blueprint: Main Attack on Conlon's Conjecture 1 ($M_4(q) = o(q^4)$)

Date: 2026-12-15. Strategic synthesis after Route A v1–v5 and Small Targets ($\mathbb{F}_q^3$ $O(q^{9/4})$ theorem + $\mathbb{F}_q^4$ diagnostics).

---

## 1. Exact Starting Point (Post-v3 & Post-v5)

By Route A v3, Conlon's Conjecture 1 ($M_4(q) = o(q^4)$) is **strictly equivalent** to $N(q) = o(q^4)$ for partial Latin squares $S \subset (\mathbb{F}_q^2)^3 = \mathbb{F}_q^6$ ($|S| = \delta q^4$, arbitrary fixed $\delta > 0$) avoiding:
$$E_{t_i}(P_i) = E_{t_i}(P_{i+1}) \pmod 4, \qquad P_1, P_2, P_3, P_4 \in S \text{ distinct},\quad t_i \ne t_{i+1}.$$

### Exact Zero-Degeneracy Operator Formulation
For each $t \in \mathbb{F}_q$, let $A_t$ be the $M \times M$ symmetric matrix indexed by $S$ with
$$(A_t)_{P, Q} = \mathbf{1}_{P \ne Q,\; E_t(P) = E_t(Q)},$$
and let $\mathcal{A}_t^\circ = \mathcal{A}_t - q^{-3} I$ be the hollow averaging operator along $R_t = \ker E_t$ on $L^2(\mathbb{F}_q^6)$, so that in Fourier space:
$$\widehat{\mathcal{A}_t^\circ f}(\xi) = \big(\mathbf{1}_{\xi \in R_t^\perp} - q^{-3}\big) \widehat{f}(\xi), \qquad R_t^\perp = \{(t\eta, \eta) : \eta \in \mathbb{F}_q^3\}.$$

**Exact Identity (Zero Degenerate Terms for 4 Distinct Times):**
For **every** 4-tuple of pairwise distinct times $(t_1, t_2, t_3, t_4) \in \mathbb{F}_q^4$, if $S$ is $C_4$-of-lines-free, then
$$\operatorname{Tr}(A_{t_1} A_{t_2} A_{t_3} A_{t_4}) = q^{12} \operatorname{Tr}\big(M_S \mathcal{A}_{t_1}^\circ M_S \mathcal{A}_{t_2}^\circ M_S \mathcal{A}_{t_3}^\circ M_S \mathcal{A}_{t_4}^\circ\big) = 0.$$
*Why zero degeneracy:* Because $P_i \ne P_{i+1}$ (hollow) and $t_1, t_2, t_3, t_4$ are pairwise distinct:
- $P_1 = P_3 \implies P_2 - P_1 \in R_{t_1} \cap R_{t_2} = \{0\}$, contradiction;
- $P_2 = P_4 \implies P_2 - P_1 \in R_{t_1} \cap R_{t_4} = \{0\}$, contradiction;
- All four intersection points $(t_i, E_{t_i}(P_i))$ have distinct first coordinates $t_1, t_2, t_3, t_4$.

### The v5 Litmus Test
In the v5 barrier example ($S \subset$ v1 host with $|A| \ge q/3$, size $\ge q^4/3$):
- $\operatorname{Tr}(A_{t_1} A_{t_2} A_{t_3} A_{t_4}) = 0$ whenever $t_1 + t_3 \ne t_2 + t_4$,
- $\operatorname{Tr}(A_{t_1} A_{t_2} A_{t_3} A_{t_4}) = \Theta(q^5)$ on the codimension-1 hyperplane $t_1 + t_3 = t_2 + t_4$,
- Summed over all distinct $(t_1, t_2, t_3, t_4)$, the total count is $\Theta(q^8)$ (matching the random expectation $\delta^4 q^8$!).

**Lesson:** Any winning argument MUST either:
1. Analyze the **averaged** 4-cycle count $\Lambda(S) = \sum_{t_1, t_2, t_3, t_4 \text{ distinct}} \operatorname{Tr}(A_{t_1} A_{t_2} A_{t_3} A_{t_4}) = 0$ (not a fixed 4-tuple of times!), AND
2. Use the **affine geometry of $R_t^\perp = \{(t\eta, \eta)\}$** (so that an abstract generalized pentagon does not satisfy the same hypothesis).

---

## 2. Candidate Pathways for Route A v6 ($o(q^4)$)

### Path 1: Fourier / Gowers Structure–Pseudorandomness Dichotomy on $\Lambda(S) = 0$
Expand $\Lambda(S)$ in Fourier space on $\mathbb{F}_q^6$:
- For a fixed $t$, $\mathcal{A}_t$ projects onto the 3-space $R_t^\perp = \{(t\eta, \eta) : \eta \in \mathbb{F}_q^3\}$.
- Notice that $R_t^\perp$ sweeps out a **4-dimensional determinantal variety** in $\widehat{\mathbb{F}_q^6}$:
  $$\mathcal{V} = \bigcup_{t \in \mathbb{F}_q} R_t^\perp = \left\{ (\xi, \eta) \in \mathbb{F}_q^3 \times \mathbb{F}_q^3 : \operatorname{rank}\begin{pmatrix} \xi_1 & \xi_2 & \xi_3 \\ \eta_1 & \eta_2 & \eta_3 \end{pmatrix} \le 1 \right\}!$$
  *(Every $\xi \in \mathcal{V} \setminus \{0\}$ lies in a UNIQUE $R_t^\perp$, except $\eta = 0$ which is $R_\infty^\perp$!)*
- **Key observation:** In the operator $\sum_{t \in \mathbb{F}_q} \mathcal{A}_t^\circ$, the Fourier multiplier is supported on the **rank-1 matrix variety** $\mathcal{V} \subset \mathbb{F}_q^{2 \times 3}$!
- Compute the Fourier expansion of $\operatorname{Tr}(M_S \mathcal{A}_{t_1}^\circ M_S \mathcal{A}_{t_2}^\circ M_S \mathcal{A}_{t_3}^\circ M_S \mathcal{A}_{t_4}^\circ)$:
  It is a 4-linear sum over $\xi^{(1)} \in R_{t_1}^\perp, \dots, \xi^{(4)} \in R_{t_4}^\perp$ of
  $$\widehat{1_S}(\xi^{(1)} - \xi^{(2)})\,\widehat{1_S}(\xi^{(2)} - \xi^{(3)})\,\widehat{1_S}(\xi^{(3)} - \xi^{(4)})\,\widehat{1_S}(\xi^{(4)} - \xi^{(1)})$$
  (with hollow subtraction terms).
- **Target lemma for v6:**
  1. Check what **Fourier uniformity norm** on $\widehat{1_S}$ (e.g., $\max_{\zeta \ne 0} |\widehat{1_S}(\zeta)|$, or $L^4$ norm on rank-2 matrices, or Gowers $U^3$-type norm on $S$) forces $\Lambda(S) = (\delta^4 - o(1)) q^8 > 0$!
  2. Test that uniformity condition IMMEDIATELY on the **v5 example** (v1 host with $|A| \ge q/3$) and **v4 example** ($P(a,b,ab+de,d,b,e)$) to verify whether it correctly detects their structure!

### Path 2: Algebraic / Polynomial Rigidity (Degree-2 & Bilinear Structure Detection)
- Notice that in the v1/v2 hosts, $\widehat{1_S}$ is concentrated on a quadratic / bilinear phase (giving $\Lambda(S) = \Theta(q^8)$ concentrated on $t_1 + t_3 = t_2 + t_4$, and in v2 on a cross-ratio equation).
- In Path 1, if $\Lambda(S) = 0$ forces $S$ to correlate with a low-rank quadratic phase or a 4-dimensional low-degree algebraic hypersurface in $\mathbb{F}_q^6$, we can feed that directly into a **generalized v1/v2 spectral theorem** (covering arbitrary quadratic/bilinear hosts in $\mathbb{F}_q^6$).

### Path 3: Line-to-2-Plane Incidence & Grassmannian Geometry
- Since our $\mathbb{F}_q^3$ proof showed the power of the **Plane Lemma** + **strictly-bad triangle filtering**, check whether a **higher-order Plane Lemma** (e.g., classifying $C_4$-free line configurations inside a **3-space** or across **pencils of 2-planes sharing a line** in $\mathbb{F}_q^4$) yields a non-abstract geometric obstruction (something false for a generalized pentagon!).
