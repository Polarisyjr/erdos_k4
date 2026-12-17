# Round 11a, task 3 (local exact stability): which labellings make the local graph at the origin EMPTY?
# Label model of round 10a (Lemma 1.1/1.2): vertices (u,r,s), u,r in K^*, s in K;
#   clique (u,r): edge kept iff lambda equal  -> empty  <=>  lambda(u,r,.) injective (a permutation of K)
#   four-time edge (u,r,s) ~ (u',r',s+delta): kept iff lambda_v - lambda_v' = gamma (b0(s') - b0(s)),
#     delta = r'/u' - r/u + (r-r')^2/(r u - r' u'),  gamma = (u/r' - u'/r)/(u' - u),  u!=u', r!=r', ru!=r'u'.
# Questions (CP-SAT, q prime):
#   (E1) is there an empty labelling with b0 NOT affine?  (normalise b0(0)=b0(1)=0, require some b0(s)!=0)
#   (E3) with b0 = 0: is every empty labelling of the form lambda(u,r,s) = k s + t_{u,r} (global k)?
#   (E2) with b0 = 0: is there an empty labelling where the star at a point P=(s,u) is not flat, i.e.
#        r -> B(u,r,s) = b0(s) - r*lambda(u,r,s) is not affine in r?
# Usage: python round11a_empty.py q [timelimit] [E1,E2,E3]
import sys
import time

from ortools.sat.python import cp_model


def edges(q):
    inv = [0] + [pow(x, q - 2, q) for x in range(1, q)]
    E = []
    for u in range(1, q):
        for r in range(1, q):
            for u2 in range(1, q):
                for r2 in range(1, q):
                    if u2 == u or r2 == r or (r * u - r2 * u2) % q == 0:
                        continue
                    if (u, r) >= (u2, r2):
                        continue
                    den = (r * u - r2 * u2) % q
                    delta = (r2 * inv[u2] - r * inv[u] + (r - r2) ** 2 * inv[den]) % q
                    if delta == 0:
                        continue
                    gamma = ((u * inv[r2] - u2 * inv[r]) * inv[(u2 - u) % q]) % q
                    E.append((u, r, u2, r2, delta, gamma))
    return E


def model(q, mode, P=None):
    m = cp_model.CpModel()
    lam = {(u, r, s): m.NewIntVar(0, q - 1, "") for u in range(1, q) for r in range(1, q) for s in range(q)}
    b0 = [m.NewIntVar(0, q - 1, "") for s in range(q)]
    for u in range(1, q):
        for r in range(1, q):
            m.AddAllDifferent([lam[u, r, s] for s in range(q)])
    # symmetry: lambda -> lambda + t is free (translation); fix lam(1,1,0) = 0
    m.Add(lam[1, 1, 0] == 0)
    for (u, r, u2, r2, delta, gamma) in edges(q):
        for s in range(q):
            s2 = (s + delta) % q
            # t = lam_v - lam_v' - gamma (b0(s2) - b0(s))  mod q  != 0
            expr = lam[u, r, s] - lam[u2, r2, s2] - gamma * b0[s2] + gamma * b0[s]
            t = m.NewIntVar(0, q - 1, "")
            k = m.NewIntVar(-4 * q * q, 4 * q * q, "")
            m.Add(expr == q * k + t)
            m.Add(t != 0)
    if mode == "E1":
        m.Add(b0[0] == 0)
        m.Add(b0[1] == 0)
        nz = [m.NewBoolVar("") for s in range(2, q)]
        for s, z in zip(range(2, q), nz):
            m.Add(b0[s] != 0).OnlyEnforceIf(z)
        m.AddBoolOr(nz)
    elif mode == "E3":
        # b0 = 0 and NOT all cliques of the form lambda(u,r,s) = k s + t_{u,r} with one global k:
        # k := lambda(1,1,1) - lambda(1,1,0); violation: some clique, some s with
        # lambda(u,r,s) - lambda(u,r,0) - k s != 0 mod q
        for x in range(q):
            m.Add(b0[x] == 0)
        k = m.NewIntVar(0, q - 1, "")
        kk = m.NewIntVar(-q, q, "")
        m.Add(lam[1, 1, 1] - lam[1, 1, 0] == q * kk + k)
        viol = []
        for u in range(1, q):
            for r in range(1, q):
                for x in range(2, q) if (u, r) == (1, 1) else range(1, q):
                    t = m.NewIntVar(0, q - 1, "")
                    kx = m.NewIntVar(-q * q - 2 * q, q * q + 2 * q, "")
                    m.Add(lam[u, r, x] - lam[u, r, 0] - x * k == q * kx + t)
                    z = m.NewBoolVar("")
                    m.Add(t != 0).OnlyEnforceIf(z)
                    viol.append(z)
        m.AddBoolOr(viol)
    else:
        for s in range(q):
            m.Add(b0[s] == 0)
        s, u = P
        # B(u,r,s) = -r lam (b0 = 0); not affine in r on r in K^* extended by B(u,0,s) := ? -> use second
        # differences on r = 1,2,...,q-1: affine on K^* means B(r) = c0 + c1 r for all r != 0.
        Bv = []
        for r in range(1, q):
            b = m.NewIntVar(0, q - 1, "")
            k = m.NewIntVar(-q * q, q * q, "")
            m.Add((q - r) * lam[u, r, s] == q * k + b)       # b = -r*lam mod q
            Bv.append(b)
        # affine on K^*: exists c0,c1 with B(r) = c0 + c1 r; require NOT: some triple violates
        # B(r) - B(1) - (r-1)(B(2)-B(1)) != 0 mod q for some r >= 3
        viol = []
        for r in range(3, q):
            t = m.NewIntVar(0, q - 1, "")
            k = m.NewIntVar(-4 * q * q, 4 * q * q, "")
            m.Add(Bv[r - 1] - Bv[0] - (r - 1) * Bv[1] + (r - 1) * Bv[0] == q * k + t)
            z = m.NewBoolVar("")
            m.Add(t != 0).OnlyEnforceIf(z)
            viol.append(z)
        m.AddBoolOr(viol)
    return m


if __name__ == "__main__":
    q = int(sys.argv[1])
    tl = float(sys.argv[2]) if len(sys.argv) > 2 else 600
    modes = sys.argv[3].split(",") if len(sys.argv) > 3 else ["E1", "E2"]
    todo = []
    for md in modes:
        todo += [("E1", None)] if md == "E1" else [("E3", None)] if md == "E3" else \
            [("E2", (0, 1)), ("E2", (1, 1)), ("E2", (2, 3 % q))]
    for mode, P in todo:
        t0 = time.time()
        m = model(q, mode, P)
        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = tl
        s.parameters.num_workers = 32
        st = s.Solve(m)
        print(f"  q={q} {mode} P={P}: {s.StatusName(st)} [{time.time() - t0:.0f}s]", flush=True)
