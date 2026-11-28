R.<lam>=QQ[]; F=FractionField(R)
B.<s,t>=F[]
a=(s+t)/2; b=(s-t)/2
c=((lam^2-1)*a+(lam^2+1)*b)/(2*lam)
X0,X1,X2,X3=c,a,c-lam*(a+b),b
W=(X0^2+X1^2)/2; Y1=(X1^2-X0^2)/2; Y2=(X3^2-X2^2)/2
Qs={"L5":W-Y1-Y2,"L6":W+Y1+Y2,"W":W}
for k,v in Qs.items(): print(k,"=",v.factor())
for L0 in [2,3,5,QQ(3)/5,QQ(-7)/4]:
    pts=set()
    for ss in range(-60,61):
        for tt in range(0,61):
            if gcd(ss,tt)!=1: continue
            vals=[v.subs({s:ss,t:tt}) for v in Qs.values()]
            vals=[QQ(R(x.numerator())(L0)/R(x.denominator())(L0)) for x in vals]
            if vals[2]!=0 and all(x/vals[2] in [0] or (x/vals[2]).is_square() for x in vals):
                pts.add((ss,tt))
    print("lam",L0,"(s:t) with L5/W,L6/W squares (incl 0):",sorted(pts))
