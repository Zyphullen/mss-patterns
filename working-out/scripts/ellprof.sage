surv,known,H,GL,names=load('surv.sobj')
mats=load('galmats.sobj')
ip=lambda a,b:a*GL*b
Wc=[k for i,k in enumerate(known) if names[i].startswith("(0, 0, 1)")]
ell={}
for i,k in enumerate(known):
    if ip(k,k)==0: ell.setdefault(tuple(k),[]).append(names[i])
from collections import Counter
c=Counter()
for k,nm in ell.items():
    v=vector(ZZ,k); prof=tuple(ip(v,w) for w in Wc)
    fixed=all(tuple(v*M)==k for a,M in mats)
    c[(tuple(sorted(prof)),fixed)]+=1
    print(sorted(set(n.split('#')[0] for n in nm)), "W-profile",prof,"Q-fixed",fixed)
print(c)
