R.<t>=QQ[]
x=(t^2-2*t+2)/(t^2-2); xn=x.numerator(); xd=x.denominator()
def is_padic_square_val(F,p,k):
    # F integer; return True/False/None
    if F%p^k==0: return None
    v=valuation(F,p); 
    if v%2: return False
    u=F//p^v
    if p==2:
        if v> k-3: return None
        return u%8==1
    return kronecker(u,p)==1
def locsol(Qh,p,k):
    # Qh homogeneous binary quartic integer coeffs in (a,b)
    inconcl=False
    for a in range(p^k):
        for b in range(p^k):
            if a%p==0 and b%p==0: continue
            r=is_padic_square_val(ZZ(Qh(a,b)),p,k)
            if r: return True
            if r is None: inconcl=True
    return None if inconcl else False
S.<a,b>=ZZ[]
for d in [1,6,30,5]:
    Q=d*(xn^2+4*xd^2)
    Qh=S(sum(c*a^i*b^(4-i) for i,c in enumerate(Q.list())))
    print("d=",d,"quartic",Q, "pari search:",pari('hyperellratpoints(%s,10^4)'%str(Q)), flush=True)
    bad=ZZ(2*Q.discriminant()*Q.leading_coefficient()).prime_factors()
    for p in bad:
        k={2:7,3:4,5:3}.get(p,2)
        print("   p=",p,"locally soluble?",locsol(Qh,p,k),flush=True)
