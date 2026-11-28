R.<x>=QQ[]
cands={"F1: 5r^2=9x^4-8x^2+4": 5*(9*x^4-8*x^2+4),
       "F2: 5r^2=q((w^2+1)/2)": 5*(9*((x^2+1)/2)^2-8*((x^2+1)/2)+4)*4,
       "F3: s^2 = 5(x^2+4)? (D5 in x only)": 5*(x^2+4)}
for nm,Q in cands.items():
    if Q.degree()<3: print(nm,"genus 0"); continue
    E=EllipticCurve(QQ,[QQ(c) for c in pari.ellfromeqn(pari('y^2-(%s)'%str(Q)))]).minimal_model()
    print(nm,E.ainvs(),"cond",E.conductor(),"rank",E.rank(proof=True),"tors",E.torsion_order(),flush=True)
