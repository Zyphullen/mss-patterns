load('gram_lib.sage')
curves,new,G=load('gram3.sobj')
GL,Hc,Bs,piv,names,C=load('lat.sobj')
sols=load('resid2.sobj')
S=sols[0]; print([names[j] for j in S])
n0=len(curves)
def ideal_j(j):
    return ideal_of(curves[j][1]) if j<n0 else X.ideal([X(f) for f in new[j-n0][1].gens()])
Is=[ideal_j(j) for j in S]
IU=Is[0]
for I in Is[1:]: IU=IU.intersection(I)
IY=X.ideal(Qs)
mons2=[x[i]*x[j] for i in range(6) for j in range(i,6)]
# degree-2 part of IU: linear algebra via normal forms
GB=IU.groebner_basis()
q2=[f for f in GB if f.degree()<=2]
print("low-degree gens of union ideal:",len(q2),[f.degree() for f in q2])
# space of quadrics in IU: reduce each monomial... simpler: quadrics q with q in IU <=> NF(q)=0 ; solve linear system
M=matrix(K,[[c for c in vector_nf] for vector_nf in []]) if False else None
nfs=[IU.reduce(m) for m in mons2]
monsall=sorted(set(sum([list(f.monomials()) for f in nfs],[])))
A=matrix(K,[[f.monomial_coefficient(m) for m in monsall] for f in nfs])
ker=A.left_kernel().basis()
quads=[sum(c*m for c,m in zip(v,mons2)) for v in ker]
print("dim quadrics through union:",len(quads))
# remove Y6 quadrics
qs=[q for q in quads if IY.reduce(q)!=0]
Vy=matrix(K,[[q.monomial_coefficient(m) for m in mons2] for q in Qs])
Vq=matrix(K,[[q.monomial_coefficient(m) for m in mons2] for q in quads])
print("rank with Y6 quadrics:",Vq.stack(Vy).rank())
q=[q for q in quads if Vy.stack(matrix(K,[[q.monomial_coefficient(m) for m in mons2]])).rank()==4][0]
J=IY+X.ideal([q])
Dres=J.saturation(IU)[0]
Dres=Dres.saturation(X.ideal(list(x)))[0]
print("residual hilbert poly:",Dres.hilbert_polynomial())
save(Dres,'D23.sobj')
print([f for f in Dres.groebner_basis()][:12])
