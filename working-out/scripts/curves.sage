# Low-genus curves on the hourglass surface S ((Z/2)^6 cover of P^2 branched over 7 lines).
# For a rational plane curve with parametrisation phi: P^1 -> P^2, each component of its preimage in S is a
# (Z/2)^r cover of P^1 branched at nb points: g = 1 - 2^r + nb*2^r/4.
import itertools, sys
R3.<X0,X1,X2>=QQ[]   # X0=Y1, X1=Y2, X2=W
LIN=[X2-X0,X2+X0,X2-X1,X2+X1,X2-X0-X1,X2+X0+X1,X2]   # L1..L6, L0=W last
def branch(par):
    # par: 3 binary forms in (s,t) over a field Kf (QQbar or number field). returns (r,nb,g)
    Ls=[L(*par) for L in LIN]
    if any(f==0 for f in Ls): return None
    S=Ls[0].parent()
    pts=[]
    def add(key,j,mu):
        for P in pts:
            if P[0]==key: P[1][j]=mu; return
        pts.append([key,{j:mu}])
    for j,f in enumerate(Ls):
        fq=f.change_ring(QQbar)
        s_,t_=fq.parent().gens()
        d=f.degree(); g1=fq.subs({t_:1}).univariate_polynomial()
        if g1.degree()<d: add('inf',j,d-g1.degree())
        for rt,mu in g1.roots(QQbar): add(rt,j,mu)
    cols=[]
    for P,mm in pts:
        v0=mm.get(6,0); cols.append([ (mm.get(j,0)-v0)%2 for j in range(6)])
    M=matrix(GF(2),cols).transpose() if cols else matrix(GF(2),6,0)
    r=M.rank(); nb=sum(1 for c in cols if any(c))
    g=None if r==0 else 1-2^r+nb*2^r/4
    return r,nb,g

A.<s,t>=QQ[]
def line_par(P,Q): return [s*P[i]+t*Q[i] for i in range(3)]
if __name__=="__main__" or True:
    pass
