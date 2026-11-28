# ruling A; sigma = s/t. Up to square factors:
#  L2 ~ -( (1-8m^2) s^2 - 2m s t + (m^2-2) t^2 ),  L3 = L2(-s),  W ~ 4m^2 s^2 + t^2
def forms(m):
    P.<x>=QQ[]
    L2=-((1-8*m^2)*x^2-2*m*x+(m^2-2)); L3=L2(-x); W=4*m^2*x^2+1
    return P,L2,L3,W
def triv(m,N=60):
    P,L2,L3,W=forms(m); out=[]
    for a in range(-N,N+1):
        for b in range(1,N+1):
            if gcd(a,b)!=1: continue
            x=QQ(a)/b; v=[L2(x),L3(x),W(x)]
            if all(y==0 or y.is_square() for y in v): out.append(x)
    # point at infinity: leading coeffs
    lc=[L2.leading_coefficient(),L3.leading_coefficient(),W.leading_coefficient()]
    if all(y==0 or y.is_square() for y in lc): out.append(oo)
    return out
for m in [2,3,QQ(1)/3,QQ(-5)/2,7]:
    print("mu",m,"points sigma:",triv(m))
