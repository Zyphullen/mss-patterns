load('od3.sage') if False else None
def cubic_E(f):
    c=f.leading_coefficient(); g=f(f.parent().gen()/c)*c^2
    return EllipticCurve([0,g[2],0,g[1],g[0]])
def quartic_E(q):
    # genus-1 y^2=q(x): use PARI ellfromeqn
    return EllipticCurve(pari.ellfromeqn(pari(f"y^2-({q})".replace('x','x'))).sage()) if False else EllipticCurve(QQ,[QQ(t) for t in pari(f"ellfromeqn(y^2-({q}))")])
P.<x>=QQ[]
for m in [2,3,QQ(1)/3,QQ(4)/9]:
    L2=-((1-8*m^2)*x^2-2*m*x+(m^2-2)); L3=L2(-x); W=4*m^2*x^2+1
    H=L2*L3; assert all(H[i]==0 for i in [1,3])
    Hr=P([H[0],H[2],H[4]]); Wr=P([1,4*m^2])
    E={'Ea':quartic_E(L2*W),'Ea2':quartic_E(L3*W),'Ec':quartic_E(L2*L3),'Ec2':cubic_E(x*Hr),'E1':cubic_E(Hr*Wr),'E2':quartic_E(x*Hr*Wr)}
    ks=list(E); cl=set(tuple(k2 for k2 in ks if E[k1].is_isogenous(E[k2])) for k1 in ks)
    print("mu",m,"isogeny classes:",cl, "ranks:",{k:E[k].rank(proof=False) for k in ['Ea','Ec','E1','E2']})
