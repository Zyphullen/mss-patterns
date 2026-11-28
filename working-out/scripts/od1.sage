K=CyclotomicField(24); z=K.gen()
c=(z^5+z^3-z)/2
print("c^2 =",c^2, " minpoly c:",c.minpoly())
R.<mu>=QQ[]; F=FractionField(R)
# ruling A of Q': 2x3^2+x4^2=2x0^2+x5^2 :  x5-x4 = 2mu(x3-x0), mu(x5+x4)=x3+x0
# param: choose x3-x0 = s, x5+x4 = t -> x3+x0 = mu t, x5-x4 = 2 mu s
for name,ruling in [("A",0),("B",1)]:
    B.<s,t>=F[]
    if ruling==0:
        d30=s; p54=t; s30=mu*t; d54=2*mu*s
    else: # x5-x4 = 2nu(x3+x0), nu(x5+x4) = x3-x0
        s30=s; p54=t; d30=mu*t; d54=2*mu*s
    x3=(s30+d30)/2; x0=(s30-d30)/2; x5=(p54+d54)/2; x4=(p54-d54)/2
    assert 2*x3^2+x4^2-2*x0^2-x5^2==0
    L2=x4^2+x5^2-x0^2; L3=x4^2+x5^2-x3^2; W=(x4^2+x5^2)/2
    print("ruling",name)
    for nm,q in [("L2",L2),("L3",L3),("W",W)]: print("  ",nm,q.factor(), " disc:",factor(q.coefficient({s:1,t:1})^2-4*q.coefficient({s:2})*q.coefficient({t:2})))
    # check which ruling contains class-0 lines: class-0 plane x0 + c x5 = lam (x3 - c x4)
