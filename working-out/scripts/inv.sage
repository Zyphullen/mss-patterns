# Fast invariants of the fixed-triangle hourglass curve C_T for primitive triples T=(p,q,h).
# C_T: m+z, m-z, M+z, M-z all squares, m=h^2-pq, M=h^2+pq; trivial points z=+-pq.
# Elliptic quotients (up to z->-z): EA: y^2=(x-m)(x+m)(x-M)  [x=-z],  EB: y^2=(x-m)(x+M)(x-M),  EQ: Jacobian of y^2=(z^2-m^2)(z^2-M^2).
# J(C) ~ EQ x EA^2 x EB^2.
import sys,json
pari.allocatemem(2*10^9,silent=True)
lo,hi=int(sys.argv[1]),int(sys.argv[2])
trip=[]
for u in range(2,60):
    for v in range(1,u):
        if (u-v)%2==1 and gcd(u,v)==1:
            p,q,h=u^2-v^2,2*u*v,u^2+v^2
            trip.append((h,min(p,q),max(p,q)))
trip.sort(); trip=trip[lo:hi]
out=[]
for h,p,q in trip:
    m=h^2-p*q; M=h^2+p*q; D=squarefree_part(m*M)
    EA=EllipticCurve(QQ,[0,-M,0,-m^2,m^2*M]); EB=EllipticCurve(QQ,[0,-m,0,-M^2,m*M^2])
    # EB: (x-m)(x^2-M^2) = x^3 - m x^2 - M^2 x + m M^2
    # EA: (x-M)(x^2-m^2) = x^3 - M x^2 - m^2 x + M m^2
    R.<z>=QQ[]
    EQ=EllipticCurve(QQ,[QQ(t) for t in pari.ellfromeqn(pari('y^2-((x^2-%d)*(x^2-%d))'%(m^2,M^2)))])
    rec={"tri":[int(p),int(q),int(h)],"m":int(m),"M":int(M),"D":int(D)}
    pts={"EA":[EA.lift_x(QQ(-p*q)),EA.lift_x(QQ(p*q))],"EB":[EB.lift_x(QQ(-p*q)),EB.lift_x(QQ(p*q))]}
    for nm,E in [("EQ",EQ),("EA",EA),("EB",EB)]:
        E=E.minimal_model()
        r=pari(E).ellrank(); rt=pari(E.quadratic_twist(D)).ellrank()
        d={"N":int(E.conductor()),"w":int(E.root_number()),"tors":[int(t) for t in E.torsion_subgroup().invariants()],
           "rk":[int(r[0]),int(r[1])],"rkD":[int(rt[0]),int(rt[1])],"wD":int(E.quadratic_twist(D).root_number())}
        if nm in pts:
            P=[E.base_extend(QQ)(0) for _ in range(0)]
            Eo={"EA":EA,"EB":EB}[nm]; iso=Eo.isomorphism_to(E)
            PP=[iso(P_) for P_ in pts[nm]]
            d["triv_reg"]=float(E.regulator_of_points(PP)); d["triv_ord"]=[0 if P_.has_infinite_order() else int(P_.order()) for P_ in PP]
        rec[nm]=d
    out.append(rec); print(json.dumps(rec,default=lambda o: int(o) if o in ZZ else float(o)),flush=True)
