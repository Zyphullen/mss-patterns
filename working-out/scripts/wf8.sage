for L0 in [2,5,QQ(3)/7,11,QQ(-4)/9]:
    A=3*L0^2-1; B=3-L0^2
    P.<rho>=QQ[]
    f=rho*2*(L0^2+1)*(1+rho)*2*(A+B*rho)
    c=f.leading_coefficient(); g=f(rho/c)*c^2
    E=EllipticCurve(QQ,[0,g[2],0,g[1],g[0]])
    pts=[]
    for r in [(1-L0)/(1+L0),(1+L0)/(1-L0)]:
        rh=r^2; y2=f(rh); assert y2.is_square()
        pts.append(E(rh*c, sqrt(y2)*c))
    M=E.height_pairing_matrix(pts)
    print(L0,"rank",E.rank(proof=False),"det height matrix of 2 trivial pts:",M.det().n(20))
