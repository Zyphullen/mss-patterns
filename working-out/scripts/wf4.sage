# class 2 fibration (x0-x2 : x1+x3). Quotient by flips of x4,x5: quadric Q4: x0^2+x1^2=x2^2+x3^2 in P^3.
R.<lam>=QQ[]
F=FractionField(R)
P.<x0,x1,x2,x3>=F[]
Q4=x0^2+x1^2-x2^2-x3^2
# plane x0-x2 = lam*(x1+x3). base line x2=x0, x3=-x1. Other line M_lam: parametrise plane by (a,b,c): x1=a, x3=b, x0=c, x2=c-lam*(a+b)
A.<a,b,c>=F[]
sub={x0:c,x1:a,x2:c-lam*(a+b),x3:b}
q=Q4.subs(sub); q=A(q)
print("plane section factors:",q.factor())
B.<a,b>=F[]
c=((lam^2-1)*a+(lam^2+1)*b)/(2*lam)
X0,X1,X2,X3=c,a,c-lam*(a+b),b
W=(X0^2+X1^2)/2; Y1=(X1^2-X0^2)/2; Y2=(X3^2-X2^2)/2
Q5=W-Y1-Y2; Q6=W+Y1+Y2; QW=2*W
for nm,Qf in [("L5",Q5),("L6",Q6),("2W",QW)]: print(nm,"=",Qf.factor())
G=Q5*Q6*QW
print("genus-2 quotient: y^2 =",G.factor())
# check at lam=2: trivial points u with all three squares
for L0 in [2,3]:
    pts=[]
    for aa in range(-40,41):
        for bb in range(0,41):
            if gcd(aa,bb)!=1: continue
            vals=[Qf.subs({a:aa,b:bb}) for Qf in (Q5,Q6,QW)]
            vals=[QQ(R(v.numerator())(L0)/R(v.denominator())(L0)) for v in vals]
            if all(v==0 or v.is_square() for v in vals) and all(v!=0 for v in vals): pts.append((aa,bb))
    print("lam",L0,"u=(a:b) with L5,L6,2W all squares, |a|,b<=40:",pts)
