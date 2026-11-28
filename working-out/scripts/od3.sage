def quartic_to_E(q, x0):
    # y^2=q(x), rational point x0 with q(x0) nonzero square. Washington Thm 2.17
    P=q.parent(); x=P.gen()
    qs=q(x+x0); a=sqrt(qs[0]); b,c,d,e=qs[1],qs[2],qs[3],qs[4]
    a1=b/a; a2=c-b^2/(4*a^2); a3=2*a*d; a4=-4*a^2*e; a6=a2*a4
    E=EllipticCurve([a1,a2,a3,a4,a6])
    def mp(X,Y):
        X=X-x0
        if X==0: return None
        XX=(2*a*(Y+a)+b*X)/X^2
        YY=(4*a^2*(Y+a)+2*a*(b*X+c*X^2)-b^2*X^2/(2*a))/X^3
        return E(XX,YY)
    return E,mp
P.<x>=QQ[]
res=[]
for m in [2,3,QQ(1)/3,QQ(-5)/2,7,QQ(4)/9,11]:
    L2=-((1-8*m^2)*x^2-2*m*x+(m^2-2)); L3=L2(-x); W=4*m^2*x^2+1
    tr=[(m+1)/(2*m+1),-(m+1)/(2*m+1),(m-1)/(2*m-1),-(m-1)/(2*m-1)]
    out=[]
    for nm,q in [("Ea=L2*W",L2*W),("Ec=L2*L3",L2*L3)]:
        x0=tr[0]; E,mp=quartic_to_E(q,x0)
        pts=[]
        for t in tr:
            v=q(t); 
            for sg in [1,-1]:
                Q=mp(t,sg*sqrt(v))
                if Q is not None: pts.append(Q)
        Em=E.minimal_model(); phi=E.isomorphism_to(Em); pts=[phi(p) for p in pts]
        M=Em.height_pairing_matrix(pts); 
        rk=M.change_ring(RealField(30)).rank() if False else None
        # numeric rank via eigenvalues
        ev=sorted([abs(e) for e in M.change_ring(RDF).eigenvalues()])
        nr=sum(1 for e in ev if e>1e-6)
        out.append((nm,"trivial-span rank",nr,"E(Q) rank",Em.rank(proof=False),"cond",Em.conductor().factor()))
    print("mu",m); [print("   ",o) for o in out]
