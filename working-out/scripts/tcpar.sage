TC,pts=load('tc.sobj')
P3=TC[0].parent(); a,b,c,d=P3.gens()
R.<u,v>=QQ[]
P0=vector(QQ,[3,3,2,2])
# projection from P0: choose basis of complement
Mx=matrix(QQ,[P0]).right_kernel().basis_matrix()   # 3x4 : linear forms vanishing at P0
A=PolynomialRing(QQ,'y0,y1,y2'); y=A.gens()
# image conic: eliminate
T=PolynomialRing(QQ,'a,b,c,d,y0,y1,y2'); tg=T.gens()
J=T.ideal([T(q) for q in TC]+[tg[4+i]-sum(Mx[i,j]*tg[j] for j in range(4)) for i in range(3)])
Ji=J.elimination_ideal(tg[:4])
conic=A(str(Ji.gens()[0]).replace('y0','y0')); print("conic",conic)
Cn=Conic(conic)
# image of another point to parametrize
P1=vector(QQ,[4,-4,3,-3]); q1=Mx*P1
par,_=Cn.parametrization(point=list(q1))
cp=[R(str(pp).replace('x','u').replace('y','v')) for pp in par.defining_polynomials()]
print("conic param",cp)
# lift: Q = preimage of conic point: solve Mx*Q = cp (choose Q with 4th coordinate via least-squares: Q in span of rows complement)
Mpinv=Mx.transpose()*(Mx*Mx.transpose()).inverse()
Q=[sum(Mpinv[i,j]*cp[j] for j in range(3)) for i in range(4)]
q0=TC[0]
B=lambda X,Y:(q0(*[X[i]+Y[i] for i in range(4)])-q0(*X)-q0(*Y))/2
lam_num=-2*B(list(P0),Q); lam_den=q0(*Q)
pt=[lam_den*P0[i]+lam_num*Q[i] for i in range(4)]
g=gcd(pt); pt=[R(p//g) for p in pt]; cont=gcd([cc for p in pt for cc in p.coefficients()]); pt=[p/cont for p in pt]
print("twisted cubic param",pt,[p.degree() for p in pt])
assert all(q(*pt)==0 for q in TC)
save(pt,'tcpar.sobj')
