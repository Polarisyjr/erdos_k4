import sys, random, fam
p=int(sys.argv[1]); n=int(sys.argv[2]); seed=int(sys.argv[3]); out=sys.argv[4]
q,L=fam.read_family(f"../checks/fams/all_q{p}.txt"); random.seed(seed)
fam.write_family(out,p,random.sample(L,n))
