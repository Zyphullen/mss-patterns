cc,fu,g2,g4,par=load('D23forms.sobj')
print("g2 real roots:",g2.real_roots() if hasattr(g2,'real_roots') else g2.roots(RR), "lead",g2.leading_coefficient().sign())
print("g4 real roots:",g4.roots(RR), "lead",g4.leading_coefficient().sign())
R=par[0].parent(); s,t=R.gens()
Y1,Y2,W=par
fa=W.factor(); print("W factorisation exponents/degrees:",[(g.degree(),e) for g,e in fa], "unit",fa.unit())
# sign of W on real line
import random
signs=set()
for k in range(2000):
    a=RR.random_element(-1e3,1e3); 
    for (u,v) in [(a,1),(1,a/1000)]:
        val=W(u,v); signs.add(sign(val))
print("signs of W(phi(s,t)) at random real (s,t):",signs)
print("signs of g2*g4:",set(sign(g2(RR.random_element(-1e4,1e4))*g4(RR.random_element(-1e4,1e4))) for _ in range(5)))
