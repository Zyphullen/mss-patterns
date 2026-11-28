load("curves.sage")
# validation
print("Y1=0:",branch(line_par((0,1,0),(0,0,1))),"  Y2=3:",branch(line_par((1,0,0),(0,3,1))),"  Y2=2:",branch(line_par((1,0,0),(0,2,1))),"  Y1=Y2:",branch(line_par((1,1,0),(0,0,1))))
# arrangement points
pts=set()
for a,b in itertools.combinations(LIN,2):
    I=R3.ideal([a,b]); V=matrix(QQ,[[a.monomial_coefficient(x) for x in (X0,X1,X2)],[b.monomial_coefficient(x) for x in (X0,X1,X2)]]).right_kernel().basis()[0]
    V=V/ [x for x in V if x!=0][-1]; pts.add(tuple(V))
pts=sorted(pts); print("arrangement points",len(pts))
seen=[]; out=[]
for P,Q in itertools.combinations(pts,2):
    l=matrix(QQ,[P,Q]).right_kernel().basis()[0]; l=tuple(l/[x for x in l if x!=0][0])
    if l in seen: continue
    seen.append(l)
    lf=l[0]*X0+l[1]*X1+l[2]*X2
    if any((lf-c*L).is_zero() for L in LIN for c in [lf.coefficients()[0]/L.coefficients()[0]] ) and any(matrix(QQ,[[lf.monomial_coefficient(x) for x in (X0,X1,X2)],[L.monomial_coefficient(x) for x in (X0,X1,X2)]]).rank()==1 for L in LIN):
        out.append((l,"branch line")); continue
    out.append((l,branch(line_par(P,Q))))
from collections import Counter
print("lines through >=2 arrangement points:",len(out))
for l,b in out: print(l,b)
