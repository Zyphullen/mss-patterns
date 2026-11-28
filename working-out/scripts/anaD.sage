load('gram_lib.sage')
Dk=load('D23.sobj')
XQ=PolynomialRing(QQ,'x',6,order='degrevlex'); xq=XQ.gens()
gb=Dk.groebner_basis()
assert all(c in QQ for f in gb for c in f.coefficients())
DQ=XQ.ideal([XQ({e:QQ(c) for e,c in f.dict().items()}) for f in gb])
print("prime over Q?",DQ.is_prime(), " over Qbar: absolutely irreducible check via K:", Dk.is_prime())
print("Y6 eqs in ideal:", all(XQ(str(q)) in DQ for q in [xq[0]^2+xq[1]^2-xq[2]^2-xq[3]^2, xq[0]^2+xq[1]^2-xq[4]^2-xq[5]^2]))
# plane image: Y1=(x1^2-x0^2)/2, Y2=(x3^2-x2^2)/2, W=(x0^2+x1^2)/2
T=PolynomialRing(QQ,['x%d'%i for i in range(6)]+['Y1','Y2','W'],order='degrevlex')
tx=T.gens()[:6]; Y1,Y2,W=T.gens()[6:]
J=T.ideal([T(str(f)) for f in DQ.gens()]+[2*Y1-(tx[1]^2-tx[0]^2),2*Y2-(tx[3]^2-tx[2]^2),2*W-(tx[0]^2+tx[1]^2)])
E=J.elimination_ideal(list(tx))
P=PolynomialRing(QQ,['Y1','Y2','W']); F6=P(str(E.gens()[0])); print("plane image:",F6.factor(), "deg",F6.degree())
save((DQ,F6),'D23Q.sobj')
# rational points on the sextic in P^5: small search via plane image points
C=Curve(F6)
print("genus of plane image",C.genus())
try:
    par=C.parametrization(); print("param over Q:",par)
except Exception as e: print("param failed:",e)
