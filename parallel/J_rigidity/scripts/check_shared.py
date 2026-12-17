# J_rigidity check 1: shared-table criterion for Problem Q'.
# Claim: W = Y x F_p^*, t(x,R)=phi(R). Independent  <=>
#   (M(Y)\{0}) and (-V_phi\{0}) disjoint, AND (Y cap -Y empty OR phi has no collision R != +-R').
# M(Y)={(y+y')(y'-y)^2 : y!=y' in Y},  V_phi={(phi(R')-phi(R))(R'-R): R!=R'}.
import sys, os, itertools, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'I_prime', 'scripts'))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'G_ls2', 'scripts'))
import importlib.util
spec = importlib.util.spec_from_file_location('cr', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'I_prime', 'scripts', 'check_reformulations_funcs.py'))

def inv_table(q):
    return [0] + [pow(a, q - 2, q) for a in range(1, q)]

def problemQ_pairs(q, tcl, T):  # copied verbatim in logic from I_prime/scripts/check_reformulations.py
    inv = inv_table(q)
    bad = set()
    for h in range(1, q):
        hi = inv[h]
        buckets = {}
        for (x, R) in T:
            rho0 = (R - h * x) % q
            if rho0 == 0:
                continue
            key = (rho0, (tcl[(x, R)] + x * x * hi) % q)
            buckets.setdefault(key, []).append((x, R))
        for vs in buckets.values():
            for a, b in itertools.combinations(vs, 2):
                bad.add(frozenset([a, b]))
    return bad

def regulus_pairs(q, tcl, T):
    # lift z=(x,x^2,R,t); conflict iff z'-z in K_h={(a,-h d, h a, d)} for some h!=0, minus exempt R=hx line
    bad = set()
    for a, b in itertools.combinations(T, 2):
        (x, R), (x2, R2) = a, b
        dx, dw, dR, dt = (x2 - x) % q, (x2 * x2 - x * x) % q, (R2 - R) % q, (tcl[b] - tcl[a]) % q
        if dx == 0: continue
        h = dR * pow(dx, q - 2, q) % q
        if h == 0: continue
        if (dw + h * dt) % q == 0 and (R - h * x) % q != 0:
            bad.add(frozenset([a, b]))
    return bad

def criterion(q, Y, phi):
    Fs = range(1, q)
    M = {((y + y2) * (y2 - y) ** 2) % q for y in Y for y2 in Y if y != y2}
    V = {((phi[R2] - phi[R]) * (R2 - R)) % q for R in Fs for R2 in Fs if R != R2}
    c1 = len((M - {0}) & ({(-v) % q for v in V} - {0})) == 0
    YnegY = any((-y) % q in Y for y in Y)
    coll = any(phi[R] == phi[R2] for R in Fs for R2 in Fs if R != R2 and (R + R2) % q != 0)
    return c1 and (not YnegY or not coll)

random.seed(1)
out = []
for q in (7, 11, 13):
    agree = 0; tot = 0; indep = 0
    for trial in range(400):
        k = random.randint(2, q // 2 + 1)
        Y = set(random.sample(range(1, q), k))
        mode = trial % 4
        if mode == 0:
            phi = {R: random.randrange(q) for R in range(1, q)}
        elif mode == 1:
            c = random.randrange(q); phi = {R: c for R in range(1, q)}
            if random.random() < 0.5: phi[random.randrange(1, q)] = random.randrange(q)
        elif mode == 2:
            kap = random.randrange(q); mu = random.randrange(q); phi = {R: (kap * R + mu) % q for R in range(1, q)}
        else:
            c = random.randrange(1, q); phi = {R: c * pow(R, q - 2, q) % q for R in range(1, q)}
        # make Y avoid -Y sometimes
        if random.random() < 0.5:
            Y = {y for y in Y if (-y) % q not in Y or y < q - y}
        T = [(y, R) for y in Y for R in range(1, q)]
        tcl = {(y, R): phi[R] for (y, R) in T}
        b1 = problemQ_pairs(q, tcl, T); b2 = regulus_pairs(q, tcl, T)
        ind = len(b1) == 0
        cr = criterion(q, Y, phi)
        tot += 1; agree += (ind == cr) and (b1 == b2); indep += ind
    out.append(f"q={q}: trials={tot} agree(criterion & regulus form)={agree} independent_instances={indep}")
print("\n".join(out))
