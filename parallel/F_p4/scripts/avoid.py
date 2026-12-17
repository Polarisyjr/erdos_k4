"""Complex-avoiding repair: keep fraction f of record lines inside its best complex C1, plus record lines outside C1;
write base and pool (= all lines outside C1) for greedy padding."""
import sys, random, fam
rec, p, f, seed, out = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
w = list(map(int, sys.argv[6:16]))
q, R = fam.read_family(rec)
inC = lambda l: sum(a*b for a, b in zip(w, fam.plucker(p, l))) % p == 0
Rin = [l for l in R if inC(l)]; Rout = [l for l in R if not inC(l)]
random.seed(seed)
base = Rout + random.sample(Rin, int(f * len(Rin)))
fam.write_family(out + "_base.txt", p, base)
qq, A = fam.read_family(f"../checks/fams/all_q{p}.txt")
fam.write_family(out + "_pool.txt", p, [l for l in A if not inC(l)])
print("in", len(Rin), "out", len(Rout), "base", len(base))
