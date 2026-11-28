cc,fu,g2u,g4u,par=load('D23forms.sobj')
R.<s,t>=QQ[]
hom=lambda p: R(sum(c*s^k*t^(p.degree()-k) for k,c in enumerate(p.list())))
f,g2,g4=hom(fu),hom(g2u),hom(g4u)
F=f*g2*g4
Fi=(F*F.denominator()); Fi=Fi/gcd(Fi.coefficients())
red,M=Fi.reduced_form(return_conjugation=True,prec=600)
print("M",M)
sub=lambda p: p(M[0,0]*s+M[0,1]*t, M[1,0]*s+M[1,1]*t)
fr,g2r,g4r=[sub(p) for p in (f,g2,g4)]
def prim(p): 
    c=gcd([QQ(x) for x in p.coefficients()]); return p/c, c
for nm,p in [("f",fr),("g2",g2r),("g4",g4r)]:
    pp,c=prim(p); print(nm,pp," content",c.factor() if c!=0 else c)
# also parametrisation transformed
parr=[sub(p) for p in par]
save((fr,g2r,g4r,parr,M),'D23red.sobj')
