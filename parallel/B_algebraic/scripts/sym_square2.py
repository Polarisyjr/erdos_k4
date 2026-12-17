import sympy as sp
exec(open('sym_square.py').read().split("print('check T1")[0])
rest = sorted({sp.factor(e.subs({D:0, F:0, H:0})) for e in eqs} - {0}, key=lambda e: len(str(e)))
print('raw equations after D=F=H=0 (simplest 6):', rest[:6])
ints = set()
for e in eqs:
    for c in sp.Poly(sp.expand(e), A, B, C, D, E, F, H).coeffs():
        ints |= set(sp.factorint(abs(int(c))).keys())
print('primes dividing integer coefficients of the raw equations:', sorted(ints))
