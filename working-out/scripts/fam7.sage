import sys
load('gram_lib.sage')
curves,new,G=load('gram3.sobj')
nodes=load('Bnodes.sobj'); out=load('fam3.sobj')
n0=len(curves)
I_of=lambda i: X.ideal([X(f) for f in new[i-n0][1].gens()])
IY=X.ideal(Qs); B=x[0]^2+x[1]^2
auts=K.automorphisms()
def norm(v):
    v=vector(K,v); return v/[c for c in v if c!=0][0]
pts=[norm(v) for v,s in nodes]; idx={tuple(p):i for i,p in enumerate(pts)}
gal=[[idx[tuple(norm([a(c) for c in p]))] for p in pts] for a in auts]
ci=int(sys.argv[1])
k,src,prof,lin,lamd,base=out[ci]; l1,l2=lin; E=I_of(src[0])
from collections import defaultdict
fib=defaultdict(list)
for i,p in enumerate(pts):
    a,b=l1(*p),l2(*p); fib[(a/b) if b!=0 else 'inf'].append(i)
for L,ns in fib.items():
    if len(ns)<2 or not all(set(g[i] for i in ns)==set(ns) for g in gal): continue
    hyp=(l1-L*l2) if L!='inf' else l2
    J=(IY+X.ideal([hyp])).saturation(E)[0].saturation(X.ideal(list(x)))[0]
    info=[]
    for P in J.minimal_associated_primes():
        hp=P.hilbert_polynomial()
        lin2=[f for f in P.groebner_basis() if f.degree()==1]
        # which trivial line? compute Y1,Y2,W relation: check if Y1, Y2 or Y1+Y2 vanish on P
        Y1=(x[1]^2-x[0]^2)/2; Y2=(x[3]^2-x[2]^2)/2
        triv=[nm for nm,f in [("Y1=0",Y1),("Y2=0",Y2),("Y1+Y2=0",Y1+Y2)] if f in P]
        info.append((str(hp),"on trivial line" if triv else "NOT trivial",triv))
    print("class",ci,"Q-fibre lam",str(L)[:30],"nodes",len(ns),"components",info,flush=True)
