import sys
surv,known,H,GL,names=load('surv.sobj'); mats=load('galmats.sobj')
c4,_,_=None,None,None
EMAX=int(sys.argv[1])
Mlist=[M for a,M in mats]
# invariant sublattice: v*M=v for all M
A=block_matrix(ZZ,[[M-identity_matrix(ZZ,20) for M in Mlist]],nrows=1)
Kb=A.left_kernel().basis_matrix()   # rows = basis of invariant lattice (saturated)
print("rank of Galois-invariant NS:",Kb.nrows())
Gi=Kb*GL*Kb.transpose(); print("invariant Gram det",Gi.det(), "signature +",sum(1 for x in Gi.change_ring(RDF).eigenvalues() if x>0))
Hi=Kb.transpose().solve_right(H) if False else Kb.solve_left(H)
h=Gi*Hi; Q=(h.column()*h.row()-4*Gi).change_ring(ZZ)
res=pari(Q).qfminim(EMAX^2+8,10^7,2); print("vectors",res[0])
# all (-2)-curves of degree<=4 (from enumeration with full lattice): rebuild
exec(open('enum6.sage').read().split("curvesM2=[]")[0].replace("EMAX=int(sys.argv[1])","EMAX=4")) if False else None
from collections import Counter
# load deg<=4 (-2)-curves: lines, conics (known) + 608 quartics
rat=[k for k in known if k*GL*k==-2]
rat+= [w for e,dd,w in surv]
print("(-2)-curves of degree<=4 known:",len(rat))
summ=Counter(); out=[]
for col in res[2]:
    w0=vector(ZZ,[ZZ(a) for a in col])
    for ww in (w0,-w0):
        w=ww*Kb; e=w*GL*H; dd=w*GL*w
        if 0<e<=EMAX and dd in (-2,0):
            if dd==-2:
                ok=all(w*GL*c>=0 for c in rat if c!=w)
                tag="irr-candidate" if ok else "reducible"
            else: tag="pencil-class"
            summ[(e,dd,tag)]+=1; out.append((e,dd,tag,w))
for k in sorted(summ): print(k,summ[k])
save(out,'enumG%d.sobj'%EMAX)
