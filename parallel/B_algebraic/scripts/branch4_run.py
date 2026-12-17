import sys
from branch4 import *
import sympy as sp
cases = {
    'P1 (c=3): b2-ae+3a2':        (3, 0, 1, -1, 0, 0, 0),
    'a2+e':                       (1, 0, 0, 0, 0, 0, 1),
    'e2-5a2 at x0=1 (local)':     (-4, -4, 4, 2, -4, 1, 0),
    'random quadratic':           (2, -3, 5, 7, -1, 4, 6),
    'b2-ae+(1/2)a2':              (sp.Rational(1, 2), 0, 1, -1, 0, 0, 0),
}
for name, coef in cases.items():
    print('==', name, flush=True)
    run(coef, 3, N=1)
