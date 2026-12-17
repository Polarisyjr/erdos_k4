"""Helpers for line families in AG(4,p), p prime. Lines stored as (P, D) with D normalized; families written in route-D format."""
import itertools, random, sys

def pid(p, v):
    r = 0
    for c in reversed(v): r = r * p + c
    return r

def unpid(p, x):
    return [(x // p**i) % p for i in range(4)]

def norm_dir(p, D):
    for c in D:
        if c % p:
            inv = pow(c, p - 2, p)
            return tuple((x * inv) % p for x in D)
    raise ValueError

def line_pts(p, P, D):
    return tuple(sorted(pid(p, [(P[i] + s * D[i]) % p for i in range(4)]) for s in range(p)))

def all_lines(p):
    dirs = set()
    for D in itertools.product(range(p), repeat=4):
        if any(D): dirs.add(norm_dir(p, D))
    seen = set(); out = []
    for D in sorted(dirs):
        for P in itertools.product(range(p), repeat=4):
            L = line_pts(p, P, D)
            if L not in seen:
                seen.add(L); out.append(L)
    return out

def read_family(path):
    with open(path) as f:
        np_, n, q = map(int, f.readline().split())
        lines = [tuple(sorted(map(int, f.readline().split()))) for _ in range(n)]
    return q, lines

def write_family(path, p, lines):
    with open(path, 'w') as f:
        f.write(f"{p**4} {len(lines)} {p}\n")
        for L in lines: f.write(' '.join(map(str, L)) + '\n')

def plucker(p, L):
    P = unpid(p, L[0]); Q = unpid(p, L[1])
    u = [1] + P; v = [0] + [(Q[i] - P[i]) % p for i in range(4)]
    return [(u[a] * v[b] - u[b] * v[a]) % p for a in range(5) for b in range(a + 1, 5)]

def omega_matrix(p, w):
    M = [[0] * 5 for _ in range(5)]
    k = 0
    for a in range(5):
        for b in range(a + 1, 5):
            M[a][b] = w[k] % p; M[b][a] = (-w[k]) % p; k += 1
    return M

def rank_mod(p, M):
    M = [row[:] for row in M]; r = 0; rows = len(M); cols = len(M[0])
    for c in range(cols):
        piv = next((i for i in range(r, rows) if M[i][c] % p), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c] % p:
                f = M[i][c]; M[i] = [(M[i][j] - f * M[r][j]) % p for j in range(cols)]
        r += 1
    return r

def kernel(p, M):
    """basis of right kernel of M (list of rows) over F_p"""
    rows = len(M); cols = len(M[0])
    A = [row[:] for row in M]; pivcols = []; r = 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if A[i][c] % p), None)
        if piv is None: continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], p - 2, p)
        A[r] = [(x * inv) % p for x in A[r]]
        for i in range(rows):
            if i != r and A[i][c] % p:
                f = A[i][c]; A[i] = [(A[i][j] - f * A[r][j]) % p for j in range(cols)]
        pivcols.append(c); r += 1
    free = [c for c in range(cols) if c not in pivcols]
    basis = []
    for fc in free:
        v = [0] * cols; v[fc] = 1
        for i, pc in enumerate(pivcols): v[pc] = (-A[i][fc]) % p
        basis.append(v)
    return basis

def complex_type(p, w):
    """A: rank4 affine centre; B: rank4 centre at infinity (contact, K_q type);
    C: rank2, plane pi inside H_inf (parallel stack); D: rank2, pi affine (lines meeting affine plane)."""
    M = omega_matrix(p, w)
    r = rank_mod(p, M)
    ker = kernel(p, M)
    if r == 4:
        c = ker[0]
        return ('B' if c[0] % p == 0 else 'A'), r, ker
    if r == 2:
        allinf = all(v[0] % p == 0 for v in ker)
        return ('C' if allinf else 'D'), r, ker
    return '?', r, ker

if __name__ == '__main__':
    p = int(sys.argv[1]); w = list(map(int, sys.argv[2:12]))
    print(complex_type(p, w))
