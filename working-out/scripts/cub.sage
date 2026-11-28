load("curves.sage")
import time
# Plane cubics through the 3 triple points T1,T2,T3 (they then cover all 7 lines with 3 points) and tangent to L1..L6 elsewhere.
C10=PolynomialRing(QQ,'k',10); K=C10.gens()
mons=[X0^3,X0^2*X1,X0*X1^2,X1^3,X0^2*X2,X0*X1*X2,X1^2*X2,X0*X2^2,X1*X2^2,X2^3]
def F(P): return sum(k*m(*P) for k,m in zip(K,mons))
U.<u,v>=C10[]
def disc_on(L):
    V=matrix(QQ,[[L.monomial_coefficient(x) for x in (X0,X1,X2)]]).right_kernel().basis(); A_,B_=V
    f=F([u*A_[i]+v*B_[i] for i in range(3)])
    return f
TP=[(0,1,0),(1,0,0),(1,-1,0)]
eqs=[F(P) for P in TP]
# cubic restricted to L_j vanishes at T_k (on L_j) -> divide out that linear factor, remaining binary quadratic must be a square: disc=0
for j,L in enumerate(LIN[:6]):
    f=disc_on(L)
    Tk=[P for P in TP if L(*P)==0][0]
    V=matrix(QQ,[[L.monomial_coefficient(x) for x in (X0,X1,X2)]]).right_kernel().basis(); A_,B_=V
    # coordinates (u0:v0) of Tk on the line
    M=matrix(QQ,[A_,B_]).transpose(); sol=M.solve_right(vector(QQ,Tk)); u0,v0=sol
    lin=v0*u-u0*v
    qq,rr=f.quo_rem(lin)
    eqs+= [c for c in rr.coefficients()] if rr!=0 else []
    al=qq.monomial_coefficient(u^2); be=qq.monomial_coefficient(u*v); ga=qq.monomial_coefficient(v^2)
    eqs.append(C10(be^2-4*al*ga))
I=C10.ideal(eqs)
t0=time.time()
# remove cubics containing W (reducible) : saturate by the coefficient ideal of F restricted to W? just compute and inspect
J=I
print("dim",J.dimension(),"%.0fs"%(time.time()-t0),flush=True)
for P in J.minimal_associated_primes():
    print("comp dim",P.dimension(),[str(g) for g in P.gens()][:10],flush=True)
print("---- analysis")
P2=ProjectiveSpace(QQ,2,names='X0,X1,X2')
for P in J.minimal_associated_primes():
    if P.dimension()!=1: continue
    sol=P.variety(QQbar) if False else None
    # linear ideal: solve for the point
    Mx=matrix(QQ,[[g.monomial_coefficient(k) for k in K] for g in P.gens() if g.degree()==1])
    kv=Mx.right_kernel().basis()
    if len(kv)!=1: print("nonlinear comp",P.gens()); continue
    kv=kv[0]; Fc=sum(c*m for c,m in zip(kv,mons))
    fac=Fc.factor()
    if len(fac)>1 or fac[0][1]>1: print("reducible",fac); continue
    C=Curve(Fc)
    g=C.genus()
    sing=C.singular_points()
    print("cubic",Fc,"geom genus",g,"singular pts",sing,flush=True)
    if g==0 and sing:
        Pn=[QQ(x) for x in sing[0]]
        Bq.<s,t>=QQ[]
        # lines through node: X = Pn + lambda*D, D=(s,t,0) (or other if node at infinity)
        D=[s,t,0*s] if Pn[2]!=0 else [0*s,s,t]
        Fl=Fc(*[Pn[i]*X0+D[i]*X1 for i in range(3)]) if False else None
        RR_.<lam>=Bq[]
        G=Fc.change_ring(Bq)(*[Pn[i]+lam*D[i] for i in range(3)])
        # G = lam^2*(a2 + a3*lam) -> other root lam=-a2/a3
        a2=G.monomial_coefficient(lam^2); a3=G.monomial_coefficient(lam^3)
        par=[a3*Pn[i]-a2*D[i] for i in range(3)]
        print("   branch (r,nb,g):",branch(par),flush=True)
print("---- small search on the cubics")
Ry.<yy>=QQ[]
def sqq(x): return x>=0 and QQ(x).is_square()
for P in J.minimal_associated_primes():
    if P.dimension()!=1: continue
    Mx=matrix(QQ,[[g.monomial_coefficient(k) for k in K] for g in P.gens() if g.degree()==1]); kv=Mx.right_kernel().basis()[0]
    Fc=sum(c*m for c,m in zip(kv,mons))
    if len(Fc.factor())>1: continue
    hits=0; tested=0; region=0
    for b in range(1,61):
        for a in range(-b,b+1):
            if gcd(a,b)!=1: continue
            y1=QQ(a)/b; f=Fc(y1,yy,1)
            for r_,_ in f.roots(QQ):
                tested+=1
                v=[1-y1,1+y1,1-r_,1+r_,1-y1-r_,1+y1+r_]
                if all(x>=0 for x in v): region+=1
                if all(sqq(x) for x in v) and y1*r_*(y1+r_)!=0: hits+=1
    print("cubic",str(Fc)[:60],"... rational pts tested",tested,"in real region",region,"hourglass hits",hits,flush=True)
