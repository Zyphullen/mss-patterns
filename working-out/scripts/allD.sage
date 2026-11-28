load('loc.sage') if False else None
R.<t>=QQ[]
S.<a,b>=ZZ[]
x=(t^2-2*t+2)/(t^2-2); xn=x.numerator(); xd=x.denominator()
def is_sq(F,p,k):
    if F%p^k==0: return None
    v=valuation(F,p)
    if v%2: return False
    u=F//p^v
    if p==2: return None if v>k-3 else u%8==1
    return kronecker(u,p)==1
def locsol(Q,p,k):
    Qh=S(sum(c*a^i*b^(Q.degree()-i) for i,c in enumerate(Q.list())))
    inc=False
    for A in range(p^k):
        for B in range(p^k):
            if A%p==0 and B%p==0: continue
            r=is_sq(ZZ(Qh(A,B)),p,k)
            if r: return True
            if r is None: inc=True
    return None if inc else False
def realsol(Q): return Q.leading_coefficient()>0 or any(Q(r)>0 for r in [-10,-1,0,1,10]) or len(Q.real_roots())>0
q=lambda X: 9*X^2-8*X+4
print("resultant q(-4) =",q(-4).factor())
for d in [s*m for s in (1,-1) for m in (1,2,3,5,6,10,15,30)]:
    Q=d*(xn^2+4*xd^2)
    ok=[(p,locsol(Q,p,{2:7,3:4,5:3}[p])) for p in (2,3,5)]
    real=Q(0)>0 or Q.leading_coefficient()>0 or len(Q.roots(RR))>0
    line="d=%d D_d: real %s, local %s"%(d,real,ok)
    if real and all(r is not False for p,r in ok):
        G=4*d*q((t^2+1)/2)   # y^2 = 4 d q((w^2+1)/2)  <=> q = d*(y/2d)^2*... 
        Ej=EllipticCurve(QQ,[QQ(c) for c in pari.ellfromeqn(pari('y^2-(%s)'%str(G)))]).minimal_model()
        rk=Ej.rank(proof=True); tor=Ej.torsion_order()
        pts=pari('hyperellratpoints(%s,10^3)'%str(G))
        line+=" | G_d: y^2=%s : Jac rank %d tors %d ; points %s ; inf rational: %s"%(G,rk,tor,pts,G.leading_coefficient().is_square())
    print(line,flush=True)
