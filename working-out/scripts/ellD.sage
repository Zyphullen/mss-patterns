P.<X>=QQ[]
g=(X+4)*(9*X^2-8*X+4)
cands={}
for nm,h in [("Ea: y^2=g",g),("Eb: y^2=X g",X*g),("Ec: y^2=(2X-1) g",(2*X-1)*g),("Ed: y^2=X(2X-1)g",X*(2*X-1)*g)]:
    if h.degree() in (3,4):
        E=EllipticCurve_from_plane_curve if False else None
        # quartic/cubic -> Weierstrass via pari ellfromeqn
        Ew=EllipticCurve(QQ,[QQ(t) for t in pari.ellfromeqn(pari('y^2-(%s)'%str(h).replace('X','x')))])
        Em=Ew.minimal_model()
        r=Em.rank(proof=True) if True else None
        print(nm,":",Em.ainvs(),"cond",Em.conductor(),"rank",r,"torsion",Em.torsion_order(), flush=True)
    else: print(nm,"degree",h.degree(),"(genus 2)")
