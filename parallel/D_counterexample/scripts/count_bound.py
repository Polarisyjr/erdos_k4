"""Counting upper bound for C4-free line families in AG(4,q) (see report §4):
 (q-1)^2/2 * S <= C(q^4,2) + (q-2)*3T,  3T <= (q-1)/2 * S,  S = sum_x d_x(d_x-1);  triangle-free: T=0.
 Then maximise sum d_x = q|L| subject to sum d_x(d_x-1) <= Smax (degrees as equal as possible)."""
from math import comb
def maxlines(q,Smax):
    n=q**4; D=0
    while n*(D+1)*D<=Smax: D+=1
    base=n*D*(D-1); extra=(Smax-base)//(2*D)  # raising a degree D -> D+1 costs 2D
    return (n*D+min(extra,n))//q
for q in [2,3,4,5]:
    P=comb(q**4,2)
    coef=(q-1)**2/2 - (q-2)*(q-1)/2
    S_gen=int(P/coef); S_tf=int(P/((q-1)**2/2))
    print(f"q={q}: general M_4(q) <= {maxlines(q,S_gen)};  triangle-free <= {maxlines(q,S_tf)}")
