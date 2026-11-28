def quartic_to_E(q, x0):
    P=q.parent(); x=P.gen()
    qs=q(x+x0); a=sqrt(qs[0]); b,c,d,e=[qs[i] for i in [1,2,3,4]]
    a1=b/a; a2=c-b^2/(4*a^2); a3=2*a*d; a4=-4*a^2*e; a6=a2*a4
    E=EllipticCurve([a1,a2,a3,a4,a6])
    def mp(X,Y):
        X=X-x0
        if X==0: return None
        return E((2*a*(Y+a)+b*X)/X^2,(4*a^2*(Y+a)+2*a*(b*X+c*X^2)-b^2*X^2/(2*a))/X^3)
    return E,mp
def span(E,pts):
    Em=E.minimal_model(); phi=E.isomorphism_to(Em); pts=[phi(p) for p in pts]
    if not pts: return 0
    M=Em.height_pairing_matrix(pts); return sum(1 for e in M.change_ring(RDF).eigenvalues() if abs(e)>1e-6)
P.<x>=QQ[]
for m in [2,3,QQ(1)/3,QQ(4)/9,QQ(-5)/2]:
    L2=-((1-8*m^2)*x^2-2*m*x+(m^2-2)); L3=L2(-x); H=L2*L3
    Hr=P([H[0],H[2],H[4]]); Wr=P([1,4*m^2])
    rhos=[((m+1)/(2*m+1))^2,((m-1)/(2*m-1))^2]
    # E1: y^2=Hr*Wr cubic
    f=Hr*Wr; c=f.leading_coefficient(); g=f(x/c)*c^2; E1=EllipticCurve([0,g[2],0,g[1],g[0]])
    p1=[E1(r*c, s*sqrt(f(r))*c) for r in rhos for s in [1,-1]]
    q=x*Hr*Wr; E2,mp=quartic_to_E(q,rhos[0])
    p2=[mp(r,s*sqrt(q(r))) for r in rhos for s in [1,-1]]; p2=[p for p in p2 if p is not None]
    p2.append(mp(0,0))
    print("mu",m,"E1 trivial span",span(E1,p1),"| E2 trivial span",span(E2,p2), "| E2(Q) rank",E2.rank(proof=False))
