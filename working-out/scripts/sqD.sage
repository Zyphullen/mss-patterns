DQ,F6=load('D23Q.sobj')
R.<s,t>=QQ[]
txt=open('paraD.txt').read()
import re
par=[R(re.search(r'PARA\[%d\]=(.*)'%i,txt).group(1)) for i in (1,2,3)]
par=[R(p) for p in par]
P=F6.parent(); assert F6(*par)==0
Y1,Y2,W=par
LJ=[W-Y1,W+Y1,W-Y2,W+Y2,W-Y1-Y2,W+Y1+Y2]
def sqclass(F):
    fa=F.factor(); u=fa.unit(); odd=[g for g,e in fa if e%2]
    c=QQ(u); 
    for g,e in fa:
        if g.degree()==0: c*=g^e
    return c.squarefree_part() if c in ZZ else (c.numerator()*c.denominator()).squarefree_part(), [g for g in odd if g.degree()>0]
for nm,F in list(zip(["L1","L2","L3","L4","L5","L6"],LJ))+[("W",W)]:
    c,odd=sqclass(F); print(nm,"const sqfree",c,"odd factors",[ (g.degree(), g if g.degree()<=2 else '') for g in odd])
save(par,'parD.sobj')
