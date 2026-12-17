# Round 11a (I3): trace identity  N_C4(F_alpha) = N_W + (1/8) sum_{psi != 1} (tr A_psi^4 - D),
# A_psi(P,P') = psi(alpha(L)(x_P - x_P')) for distinct collinear Wenger points P, P' on Wenger line L,
# D = q^3 [q^2(q-1)^2 + q(q-1)(q-2)^2 + q(q-1)^3],  N_W = q^4 (q-1)^2 (q^2-4q+5)/8.
# Also the moment bound: (1/n) tr A^4 >= m2^2 + m3^2/m2 with m2 = q(q-1), m3 = q(q-1)(q-2) (alpha-free).
# q prime only (psi_k(x) = exp(2 pi i k x / q)).  Usage: python round11a_trace.py q kind[,kind]
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round11a_core import alpha_table  # noqa: E402

q = int(sys.argv[1])
n = q ** 3
D = n * (q * q * (q - 1) ** 2 + q * (q - 1) * (q - 2) ** 2 + q * (q - 1) ** 3)
NW = q ** 4 * (q - 1) ** 2 * (q * q - 4 * q + 5) // 8
known = {("rand", 5): 12765, ("a2", 5): 12500, ("Q", 5): 7500, ("alpha0", 5): 11760,
         ("rand", 7): 281575, ("a2", 7): 302526, ("Q", 7): 216090, ("alpha0", 7): 273483}
for kind in sys.argv[2].split(","):
    T = alpha_table(q, kind)
    tot = 0.0
    m4min = None
    for k in range(1, q):
        Aps = np.zeros((n, n), dtype=complex)
        for a in range(q):
            for b in range(q):
                for e in range(q):
                    pts = [(x * q + (a * x + b) % q) * q + (b * x + e) % q for x in range(q)]
                    c = T[a, b, e]
                    for x in range(q):
                        for x2 in range(q):
                            if x != x2:
                                Aps[pts[x], pts[x2]] = np.exp(2j * np.pi * k * (c * (x - x2) % q) / q)
        A2 = Aps @ Aps
        t4 = np.real(np.trace(A2 @ A2))
        t3 = np.real(np.trace(A2 @ Aps))
        t2 = np.real(np.trace(A2))
        tot += t4 - D
        m4 = t4 / n
        m4min = m4 if m4min is None else min(m4min, m4)
    N = NW + tot / 8
    m2, m3 = q * (q - 1), q * (q - 1) * (q - 2)
    print(f"  q={q} {kind:7s}: trace formula N_C4 = {N:.1f}, direct count = {known.get((kind, q))}; "
          f"last psi: tr A^2/n = {t2 / n:.1f} (m2={m2}), tr A^3/n = {t3 / n:.1f} (m3={m3}); "
          f"min_psi tr A^4/n = {m4min:.1f} vs moment bound m2^2+m3^2/m2 = {m2 * m2 + m3 * m3 / m2:.1f}", flush=True)
