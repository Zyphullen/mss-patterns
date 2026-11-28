import itertools
curves,G0=load('gram.sobj')
K=curves[0][1][0].parent().base_ring(); r3=K.gen()
R=curves[0][1][0].parent(); s,t=R.gens()
X=PolynomialRing(K,'x',6,order='degrevlex'); x=X.gens()
Qs=[x[0]^2+x[1]^2-x[2]^2-x[3]^2, x[0]^2+x[1]^2-x[4]^2-x[5]^2, x[5]^2-x[4]^2-x[1]^2+x[0]^2-x[3]^2+x[2]^2]
LJ=lambda Y:[Y[2]-Y[0],Y[2]+Y[0],Y[2]-Y[1],Y[2]+Y[1],Y[2]-Y[0]-Y[1],Y[2]+Y[0]+Y[1]]
def ideal_of(par):
    d=par[0].degree(); mons=[s^(d-k)*t^k for k in range(d+1)]
    M=matrix(K,[[m(*par).monomial_coefficient(mm) for mm in mons] for m in x])
    gens=[sum(c*xx for c,xx in zip(v,x)) for v in M.left_kernel().basis()]
    if d==2:
        mons2=[x[i]*x[j] for i in range(6) for j in range(i,6)]; m4=[s^(4-k)*t^k for k in range(5)]
        M2=matrix(K,[[m(*par).monomial_coefficient(mm) for mm in m4] for m in mons2])
        gens+= [sum(c*m for c,m in zip(v,mons2)) for v in M2.left_kernel().basis()]
    return X.ideal(gens)
def length(I):
    J=I.saturation(X.ideal(list(x)))[0]
    hp=J.hilbert_polynomial()
    assert hp.degree()<=0, hp
    return ZZ(hp)
