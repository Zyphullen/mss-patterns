load("curves.sage")
import sys
exec(open("qsys.sage").read().split("I=R.ideal(eqs)")[0].replace("case=sys.argv[1]","case=sys.argv[1]"))
I=R.ideal(eqs+[zz])
Jsat=I.saturation(R.ideal(minors))[0]
Mq=matrix(R,[[q.monomial_coefficient(s^2),q.monomial_coefficient(s*t),q.monomial_coefficient(t^2)] for q in qs[1:]])
m3=Mq.minors(3)
from collections import Counter
summary=Counter()
for P in Jsat.primary_decomposition():
    d=P.dimension()
    rank2=all(m in P for m in m3)
    if d>0:
        summary[("posdim",d,"rank<=2" if rank2 else "RANK3")]+=1; continue
    if rank2: summary[("point","rank<=2")]+=1; continue
    for sol in P.variety(QQbar):
        qv=[q.map_coefficients(lambda c: QQbar(R(c).subs({g:sol[g] for g in R.gens() if g in sol}) if c in R else c)) for q in qs[1:]]
        B2.<s2,t2>=QQbar[]
        qv=[B2(str(q).replace('s','s2').replace('t','t2')) if False else q.change_ring(QQbar).subs() for q in qv]
        summary[("point","rank3")]+=1
        print("RANK3 solution",[str(q) for q in qv],flush=True)
print(case,dict(summary),flush=True)
