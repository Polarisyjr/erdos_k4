"""Write pools: all lines of AG(4,p); lines of representative complexes of types A,B,C,D; random subsets."""
import sys, random, fam
p = int(sys.argv[1]); out = sys.argv[2]
L = fam.all_lines(p)
fam.write_family(f"{out}/all_q{p}.txt", p, L)
reps = {  # omega in order (01)(02)(03)(04)(12)(13)(14)(23)(24)(34)
 'B': [0,0,0,1,1,0,0,0,0,0],   # e0^e4 + e1^e2 : K_q (radical e3 = z-dir at infinity)
 'A': [0,0,0,0,1,0,0,0,0,1],   # e1^e2 + e3^e4 : symplectic, centre = origin
 'C': [1,0,0,0,0,0,0,0,0,0],   # e0^e1 : lines inside hyperplanes x=const (parallel stack)
 'D': [0,0,0,1,0,0,0,0,0,1],   # (e0+e3)^e4
}
tot = len(L)
print("p", p, "total lines", tot)
pl = [fam.plucker(p, l) for l in L]
for name, w in reps.items():
    t = fam.complex_type(p, w)[0]
    sub = [l for l, x in zip(L, pl) if sum(a*b for a, b in zip(w, x)) % p == 0]
    fam.write_family(f"{out}/host{t}_{name}_q{p}.txt", p, sub)
    print(name, "type", t, "lines", len(sub), "frac", round(len(sub)/tot, 4))
