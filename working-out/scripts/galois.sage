load('gram_lib.sage')
curves,new,G=load('gram3.sobj')
GL,Hc,Bs,piv,names,C=load('lat.sobj'); GL=GL.change_ring(ZZ)
coords=[vector(ZZ,Bs.transpose().solve_right(c)) for c in C]
H=coords[-1]; known=coords[:-1]
K=X.base_ring()
IDS=[ideal_of(p) for _,p,_ in curves]+[X.ideal(I.gens()) for l,I in new]
GB=[tuple(I.groebner_basis()) for I in IDS]
idx={g:i for i,g in enumerate(GB)}
auts=[a for a in K.automorphisms()]
keep=load('keep.sobj')
mats=[]
for a in auts:
    perm=[]
    for I in IDS:
        J=X.ideal([X({e:a(c) for e,c in f.dict().items()}) for f in I.gens()])
        perm.append(idx[tuple(J.groebner_basis())])
    # matrix on L': sigma(known[i]) = known[perm[i]]; solve via 20 pivot-independent known classes
    Kmat=matrix(ZZ,known); 
    rows=Kmat.pivot_rows()
    A=Kmat.matrix_from_rows(rows); Bm=matrix(ZZ,[known[perm[i]] for i in rows])
    M=A.solve_right(Bm) if False else A.inverse()*Bm   # row-vector action: v -> v*M
    assert all(known[i]*M==known[perm[i]] for i in range(len(known)))
    assert M.transpose()*GL*M==GL if False else M*GL*M.transpose()==GL
    mats.append((a,M))
print("Galois elements",len(mats))
# which candidates are Galois-fixed (curve defined over Q)?
from collections import Counter
cnt=Counter(); orbsz=Counter()
for w,odd,prof in keep:
    orb={tuple(w*M) for a,M in mats}
    orbsz[(odd,len(orb))]+=1
print("(odd contacts, Galois orbit size over Q(zeta24)) counts:",dict(orbsz))
# also: fixed elliptic classes and known curves
print("Q-rational known curve classes:",sum(1 for k in known if all(tuple(k*M)==tuple(k) for a,M in mats)))
ellc={tuple(k) for k in known if k*GL*k==0}
print("elliptic classes fixed:",sum(1 for k in ellc if all(tuple(vector(ZZ,k)*M)==k for a,M in mats)),"of",len(ellc))
save(mats,'galmats.sobj')
