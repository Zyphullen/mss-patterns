DQ,F6=load('D23Q.sobj')
XQ=DQ.ring(); x=XQ.gens()
E=DQ.elimination_ideal([x[1],x[2]])
gens=[g for g in E.groebner_basis()]
print("twisted cubic ideal gens:",gens)
P3=PolynomialRing(QQ,'a,b,c,d'); a,b,c,d=P3.gens()
TC=[P3(g.subs({x[0]:a,x[3]:b,x[4]:c,x[5]:d})) for g in gens]
print(TC)
pts=[]
N=30
import itertools
for v in itertools.product(range(-N,N+1),repeat=3):
    # solve for d? brute force all 4 coords small
    pass
# smarter: quadrics; search a,b,c in range, solve for d from first gen linear in d?
for A in range(-N,N+1):
  for B in range(-N,N+1):
    for Cc in range(-N,N+1):
        Dd=polygen(QQ,'D')
        eqs=[q(A,B,Cc,Dd) for q in TC]
        g=gcd(eqs)
        if g.degree()>=1:
            for r,_ in g.roots(QQ):
                if (A,B,Cc,r)!=(0,0,0,0): pts.append((A,B,Cc,r))
print("points",len(pts),pts[:20])
save((TC,pts),'tc.sobj')
