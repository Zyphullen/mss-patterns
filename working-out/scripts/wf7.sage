R.<lam>=QQ[]; K=FractionField(R)
S.<rho>=K[]
A=3*lam^2-1; B=3-lam^2
l=[rho, 2*(lam^2+1)*(1+rho), 2*(A+B*rho), 2*(B+A*rho)]
import itertools
curves={}
for sub in [(0,1,2),(0,1,3),(0,2,3),(1,2,3),(0,1,2,3)]:
    f=prod(l[i] for i in sub)
    if len(sub)==3:
        # cubic: y^2=f, make Weierstrass via leading coeff
        c=f.leading_coefficient(); g=f(rho/c)*c^2   # monic cubic in rho
        E=EllipticCurve(K,[0,g[2],0,g[1],g[0]])
    else:
        # quartic with rational root rho=0: y^2=f; substitute rho=1/x -> y^2*x^4 = x^4 f(1/x): cubic
        g=S((rho^4*f(1/rho)).numerator()) if False else None
        F4=f.reverse()  # rho^4 f(1/rho), degree 3 since f(0)=0
        c=F4.leading_coefficient(); g=F4(rho/c)*c^2
        E=EllipticCurve(K,[0,g[2],0,g[1],g[0]])
    curves[sub]=E
    print(sub,"j =",factor(E.j_invariant()))
for L0 in [2,5,QQ(3)/7,11]:
    Es={k:v.base_extend(lambda z: z.numerator()(L0)/z.denominator()(L0)) if False else EllipticCurve(QQ,[QQ(R(c.numerator())(L0)/R(c.denominator())(L0)) for c in v.a_invariants()]) for k,v in curves.items()}
    keys=list(Es)
    cls=[[k2 for k2 in keys if Es[k1].is_isogenous(Es[k2])] for k1 in keys]
    print("lam",L0,"isogeny classes:",set(tuple(c) for c in cls))
    for k in keys:
        try: r=Es[k].rank(proof=False)
        except Exception as e: r='?'
        print("   ",k,Es[k].conductor().factor(),"rank",r)
