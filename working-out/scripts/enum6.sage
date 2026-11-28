import sys
surv,known,H,GL,names=load('surv.sobj'); mats=load('galmats.sobj')
EMAX=int(sys.argv[1])
h=GL*H; Q=(h.column()*h.row()-4*GL).change_ring(ZZ)
res=pari(Q).qfminim(EMAX^2+8,5*10^7,2)
print("vectors",res[0],flush=True)
from collections import defaultdict, Counter
bydeg=defaultdict(list)
for col in res[2]:
    w=vector(ZZ,[ZZ(a) for a in col])
    for ww in (w,-w):
        e=ww*h; dd=ww*GL*ww
        if 0<e<=EMAX and dd>=-2 and dd<=e^2/8: bydeg[e].append((dd,ww))
curvesM2=[]   # irreducible (-2)-curves found so far
summary=Counter(); qdef=[]
Mlist=[M for a,M in mats]
for e in range(1,EMAX+1):
    new=[]
    for dd,w in bydeg[e]:
        if dd==-2:
            if all(w*GL*c>=0 for c in curvesM2):
                new.append(w)
        else:
            # D^2>=0 classes: count (pencils/linear systems), Galois fixed
            fixed=all(w*M==w for M in Mlist)
            summary[(e,dd,'Qfixed' if fixed else 'notQ')]+=1
    for w in new:
        fixed=all(w*M==w for M in Mlist)
        summary[(e,-2,'irreducible',"Q" if fixed else "notQ")]+=1
        if fixed: qdef.append((e,w))
    curvesM2+=new
for k in sorted(summary,key=str): print(k,summary[k])
print("Q-defined smooth rational curves (deg<=%d):"%EMAX,[(e,list(w)) for e,w in qdef])
save((curvesM2,qdef,dict(summary)),'enum%d.sobj'%EMAX)
