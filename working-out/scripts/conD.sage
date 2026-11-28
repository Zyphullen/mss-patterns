par=load('parD.sobj'); R=par[0].parent(); s,t=R.gens()
Y1,Y2,W=par
L2=W+Y1; W_=W
def oddpart(F):
    fa=F.factor(); return [g for g,e in fa if e%2 and g.degree()>0]
f=oddpart(L2)[0]; gW=oddpart(W)
print("f",f); print("W odd parts degrees",[g.degree() for g in gW])
# constant: L2 = c * f * square, find c's squarefree class
fa=L2.factor(); c=QQ(fa.unit())
for g,e in fa:
    if g.degree()==0: c*=g^e
sq=L2/(f); # check c f square
print("L2/f square class const:", (L2//f).factor().unit())
cc=QQ((L2//f).factor().unit()); print("c",cc.squarefree_part() if cc in ZZ else cc)
# conic: w^2 = cc * f(s,t)
a,b,d=[f.monomial_coefficient(m) for m in (s^2,s*t,t^2)]
Cn=Conic(QQ,matrix(QQ,[[cc*a,cc*b/2,0],[cc*b/2,cc*d,0],[0,0,-1]]))
print("conic has rational point:",Cn.has_rational_point(), " bad primes:",Cn.local_obstruction_set() if hasattr(Cn,'local_obstruction_set') else None)
U.<z>=QQ[]
fu=f(z,1); g2=[g for g in gW if g.degree()==2][0](z,1); g4=[g for g in gW if g.degree()==4][0](z,1)
print("f disc sqfree", fu.discriminant().squarefree_part(), " g2 disc sqfree", g2.discriminant().squarefree_part(), " g4 factor", g4.factor())
print("coprime:", gcd(fu,g2*g4)==1, gcd(g2,g4)==1, (g2*g4).is_squarefree())
save((cc,fu,g2,g4,par),'D23forms.sobj')
