R.<t>=QQ[]
# conic 2x^2-1=w^2 param through (1,1): x = (t^2-4t+2)/(... ) compute generically
# line through (1,1): x=1+m, w=1+t*m -> 2(1+m)^2-1-(1+tm)^2=0 -> m(4+2m - 2t - t^2 m)=0 -> m=(2t-4)/(2-t^2)
m=(2*t-4)/(2-t^2); x=1+m; w=1+t*m
assert 2*x^2-1==w^2
xn=x.numerator(); xd=x.denominator()
print("x(t) =",x)
for d in [1,5,6,30]:
    # x^2+4 = d s^2  ->  xn^2+4 xd^2 = d*(s*xd)^2  -> S^2 = d*(xn^2+4xd^2)
    Q=d*(xn^2+4*xd^2)
    try:
        E=EllipticCurve(QQ,[QQ(c) for c in pari.ellfromeqn(pari('y^2-(%s)'%str(Q)))]).minimal_model()
        r=E.rank(proof=True) if True else None
    except Exception as e:
        print(d,"err",e); continue
    # local solubility of y^2=Q(t) (genus one quartic): check via Sage's hyperelliptic? use pari to search small points
    pts=[tt for tt in [QQ(a)/b for a in range(-60,61) for b in range(1,40) if gcd(a,b)==1] if Q(tt).is_square()]
    print("d=",d,"Jacobian",E.ainvs(),"cond",E.conductor(),"rank",r,"tors",E.torsion_order(),"small t with point:",pts[:10],flush=True)
