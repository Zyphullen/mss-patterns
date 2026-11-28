load('gram_lib.sage')
curves,new,G=load('gram3.sobj')
Qcls,classes,res,Widx=load('fam1.sobj')
nodes=load('Bnodes.sobj')
out=load('fam3.sobj')
n0=len(curves)
I_of=lambda i: X.ideal([X(f) for f in new[i-n0][1].gens()])
auts=K.automorphisms()
def norm(v):
    v=vector(K,v); return v/[c for c in v if c!=0][0]
pts=[norm(v) for v,s in nodes]
idx={tuple(p):i for i,p in enumerate(pts)}
gal=[[idx[tuple(norm([a(c) for c in p]))] for p in pts] for a in auts]
print("Galois acts on 24 nodes; orbits:",sorted(set(tuple(sorted(set(g[i] for g in gal))) for i in range(24))))
from collections import defaultdict
summary=[]
for ci,(k,src,prof,lin,lam,base) in enumerate(out):
    l1,l2=lin
    fib=defaultdict(list)
    for i,p in enumerate(pts):
        a,b=l1(*p),l2(*p)
        fib[(a/b) if b!=0 else 'inf'].append(i)
    rows=[]
    for L,ns in fib.items():
        if len(ns)<2: continue
        stable=all(set(g[i] for i in ns)==set(ns) for g in gal)
        rows.append((str(L)[:12],len(ns),"Q-fibre" if stable else "not Q"))
    print(ci,prof,rows,flush=True)
    summary.append((ci,prof,rows))
save(summary,'fam5.sobj')
