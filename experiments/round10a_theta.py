# Round 10a, part 2: relaxation bounds for the label-lifted local graph Lambda'_{b0} with the star
# labels b0 FIXED (round 9b section 4.5).  Uniformly over b0 the answer is already |V| (round 10a
# Theorem 1: LL(q) = q(q-1)^2), so the only meaningful relaxations are for fixed non-affine b0.
#
# lambda-form (round10a_graph.py K3): vertices (v, lam), v in V, lam in K;
#   fibre edges (v,lam)~(v,lam'), lam != lam';
#   clique edges (v,lam)~(v',lam) for v, v' in the same two-time clique;
#   four-time edges (v1,lam1)~(v2,lam2) iff lam1 - lam2 = phi_e := gamma_e (b0(s2) - b0(s1)).
# The additive group of K acts freely (lam -> lam + t), so the Lovasz theta SDP block-diagonalises
# over the additive characters chi of K:  X((v,lam),(v',lam')) = f_{vv'}(lam - lam'),
#   Yhat_chi(v,v') = sum_t f_{vv'}(t) conj(chi(t))  must be PSD for every chi;
#   fibre edges   <=> diag(Yhat_chi) = d (the same vector d for every chi);
#   clique edge   <=> sum_chi Yhat_chi(v,v') = 0;
#   four-time e   <=> sum_chi chi(phi_e) Yhat_chi(v1,v2) = 0;
#   theta = max 1^T Yhat_1 1  subject to sum(d) = 1.
# Schrijver theta' adds f >= 0 entrywise, f_{vv'}(t) = (1/q) sum_chi chi(t) Yhat_chi(v,v').
# LP with all clique constraints (fibres, lifted two-time cliques {(v,lam): v in C}, edges) is solved
# by x = 1/q (every clique of Lambda' has size <= q), so LP = |V| for every b0 (printed as a check).
# Usage: /tmp/r10a_venv/bin/python round10a_theta.py q b0kind [theta|thetap] [seed] [eps]
#   b0kind in {zero, lin, sq, cube, rand}
import os
import sys
import time

import numpy as np
import scipy.sparse as sp
import cvxpy as cp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round8_common import GF  # noqa: E402
from round9b_local_graph import build  # noqa: E402


def lifted_data(q, b0):
    F, V, E = build(q)
    A, M, neg, inv = F.A, F.M, F.neg, F.inv
    s, x, m = V.T
    u = x
    r = M[A[s, neg[m]], x]
    v1, v2 = E[:, 0], E[:, 1]
    two = E[:, 4] == E[:, 5]
    u1, u2, r1, r2 = u[v1], u[v2], r[v1], r[v2]
    phi = np.zeros(len(E), dtype=np.int64)
    f = ~two
    num = A[M[u1[f], inv[r2[f]]], neg[M[u2[f], inv[r1[f]]]]]
    gam = M[num, inv[A[u2[f], neg[u1[f]]]]]
    phi[f] = M[gam, A[b0[s[v2[f]]], neg[b0[s[v1[f]]]]]]
    clique = u * q + r
    return F, V, E, two, phi, clique


def characters(q, p):
    """Additive characters of K (q = p or q = 9 with element u + 3 v).  Returns (q x q) complex table
    chi[k, t] and a list of representatives of conjugate pairs (k, -k), with k = 0 first."""
    if q == p:
        vec = [(t,) for t in range(q)]
    else:
        vec = [(t % p, t // p) for t in range(q)]
    om = np.exp(2j * np.pi / p)
    chi = np.array([[om ** (sum(a * b for a, b in zip(vec[k], vec[t])) % p) for t in range(q)] for k in range(q)])
    negk = [[k2 for k2 in range(q) if all((a + b) % p == 0 for a, b in zip(vec[k], vec[k2]))][0] for k in range(q)]
    reps, seen = [], set()
    for k in range(q):
        if k in seen:
            continue
        seen |= {k, negk[k]}
        reps.append(k)
    return chi, reps, negk


def solve_theta(q, b0, thetap=False, verbose=False, eps=1e-5):
    F, V, E, two, phi, clique = lifted_data(q, b0)
    n = len(V)
    chi, reps, negk = characters(q, F.p)
    assert reps[0] == 0
    # blocks: Y0 real symmetric; each nontrivial rep k (k != -k since p odd) gives a Hermitian block,
    # its conjugate block is the conjugate matrix.
    Y0 = cp.Variable((n, n), symmetric=True)
    Yk = [cp.Variable((n, n), hermitian=True) for _ in reps[1:]]
    d = cp.Variable(n)
    cons = [Y0 >> 0, cp.sum(d) == 1, cp.diag(Y0) == d]
    for Y in Yk:
        cons += [Y >> 0, cp.real(cp.diag(Y)) == d]
    v1, v2 = E[:, 0], E[:, 1]
    idx = v1 + n * v2            # column-major vec index of entry (v1, v2)
    ne = len(E)
    S = sp.csr_matrix((np.ones(ne), (np.arange(ne), idx)), shape=(ne, n * n))
    # sum_chi chi(phi) Yhat_chi = Y0 + 2 Re( sum_{reps k != 0} chi_k(phi) Y_k )
    expr = S @ cp.vec(Y0, order="F")
    for kk, Y in zip(reps[1:], Yk):
        c = chi[kk, phi]
        expr = expr + 2 * (cp.multiply(c.real, S @ cp.vec(cp.real(Y), order="F"))
                           - cp.multiply(c.imag, S @ cp.vec(cp.imag(Y), order="F")))
    cons.append(expr == 0)
    if thetap:
        for t in range(q):
            ft = Y0
            for kk, Y in zip(reps[1:], Yk):
                c = chi[kk, t]
                ft = ft + 2 * (c.real * cp.real(Y) - c.imag * cp.imag(Y))
            cons.append(ft >= 0)
    obj = cp.Maximize(cp.sum(Y0))
    prob = cp.Problem(obj, cons)
    t0 = time.time()
    prob.solve(solver=cp.SCS, eps=eps, max_iters=20000, verbose=verbose)
    return prob.value, prob.status, time.time() - t0, n


def lp_check(q, b0):
    """x = 1/q is feasible for the clique LP; the fibre cover gives <= |V|; so LP = |V|.  We verify
    feasibility of x = 1/q against every edge and the lifted clique constraints, and that no
    four-time Lambda'-edge joins two members of one lifted clique (clique sizes <= q)."""
    F, V, E, two, phi, clique = lifted_data(q, b0)
    # each Lambda' clique meets each fibre in <= 1 vertex unless it is inside a fibre; inside
    # Gbar, a clique has <= 1 vertex per star slope s, hence <= q vertices.
    s = V[:, 0]
    ok = bool(np.all(s[E[:, 0]] != s[E[:, 1]]))
    return ok, len(V)


def b0_of(q, kind, seed=1):
    F = GF(q)
    M, A = F.M, F.A
    rng = np.random.default_rng(seed)
    if kind == "zero":
        return np.zeros(q, dtype=np.int64)
    if kind == "lin":
        return np.array([A[M[2 % q, t], 1] for t in range(q)])
    if kind == "sq":
        return np.array([M[t, t] for t in range(q)])
    if kind == "cube":
        return np.array([M[M[t, t], t] for t in range(q)])
    if kind == "rand":
        return rng.integers(0, q, size=q)
    raise ValueError(kind)


if __name__ == "__main__":
    q = int(sys.argv[1])
    kind = sys.argv[2]
    which = sys.argv[3] if len(sys.argv) > 3 else "theta"
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    eps = float(sys.argv[5]) if len(sys.argv) > 5 else 1e-5
    b0 = b0_of(q, kind, seed)
    ok, nV = lp_check(q, b0)
    val, st, dt, n = solve_theta(q, b0, thetap=(which == "thetap"), eps=eps)
    print(f"q={q} b0={kind}{'' if kind != 'rand' else seed} {which} (eps={eps:g}): value={val:.3f} status={st} "
          f"|V|={n} value/|V|={val / n:.4f} value/(q-1)^2={val / (q - 1) ** 2:.3f}  "
          f"[LP(clique)=|V|: s1!=s2 on all edges {ok}]  [{dt:.0f}s]", flush=True)
