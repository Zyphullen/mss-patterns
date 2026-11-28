G.<I>=QuadraticField(-1); O=G.ring_of_integers()
def twist(x0,x1):
    g=gcd(x0,x1); z=G(x0/g+I*x1/g)
    q=z/(1+I)
    for eps in [1,I,-1,-I]:
        a2=q/eps
        if a2.is_square() and a2.sqrt() in O: return g,eps
    return g,None
gs=set(); epsset=set(); bad=0; n=0
import itertools
for p in range(-40,41):
  for q in range(1,41):
    if gcd(p,q)!=1: continue
    t=QQ(p)/q
    a=(t^2-2*t-1)/(t^2+1); b=(t^2+2*t-1)/(t^2+1)
    for (A,B) in [(a,b),(b,a)]:
      xs=[A,B,1,1,A,B]; den=lcm([QQ(v).denominator() for v in xs]); X=[ZZ(v*den) for v in xs]; w=den
      c=gcd(X+[w]); X=[v//c for v in X]; w//=c
      assert X[0]^2+X[1]^2==2*w^2
      tw=[twist(X[2*k],X[2*k+1]) for k in range(3)]
      g=[t_[0] for t_ in tw]
      if None in [t_[1] for t_ in tw]: bad+=1
      assert gcd(g[0],g[1])==1 and gcd(g[0],g[2])==1 and gcd(g[1],g[2])==1
      for gg in g:
          for pr,_ in factor(gg): assert pr%4==1, (X,gg)
      gs.add(prod(g)); n+=1
      epsset.add(tuple(str(t_[1]) for t_ in tw))
print("trivial points tested",n,"lemma failures",bad)
print("distinct g1*g2*g3 values:",len(gs),"examples",sorted(gs)[:15])
print("eps patterns seen:",sorted(epsset))
