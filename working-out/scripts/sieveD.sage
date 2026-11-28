# E: Y^2=(x+36)(x^2-8x+36), X=x/9 ; need x in Q^2 (or inf), 2x-9 in Q^2
E=EllipticCurve(QQ,[0,28,0,-252+36*0,0]) if False else None
R.<x>=QQ[]
h=(x+36)*(x^2-8*x+36)
E=EllipticCurve(QQ,h.list()[::-1][1:] and [0,h[2],0,h[1],h[0]])
print(E.ainvs(), "rank",E.rank(proof=True),"torsion",E.torsion_points())
G=E.gens(proof=True); P=G[0]; T=[Q for Q in E.torsion_points() if Q!=E(0)][0]
print("P",P,"T",T)
def ok_mod(Q,p):
    if Q.is_zero(): return kronecker(2,p)==1
    xx=Q[0]; a=xx; b=2*xx-9
    c1 = (a==0) or a.is_square()
    c2 = (b==0) or b.is_square()
    return c1 and c2
M=1; allowed={(0,0),(0,1)}  # (n mod M, t)
allowed=[(n,t) for n in range(1) for t in (0,1)]
used=[]
for p in primes(3,4000):
    if p in (2,3,5) or E.discriminant()%p==0: continue
    Ep=E.change_ring(GF(p)); Pp=Ep(P); Tp=Ep(T); N=Pp.order()
    if max(N.factor())[0] > 200: continue
    good={(n,t) for n in range(N) for t in (0,1) if ok_mod(n*Pp+t*Tp,p)}
    newM=lcm(M,N)
    if newM>10^7: continue
    allowed=[(n,t) for (n0,t) in allowed for n in range(n0,newM,M) if (n%N,t) in good]
    M=newM; used.append(p)
    if len(allowed)==0: break
print("primes used",used[:30],"... M =",M,"allowed residue classes left:",len(allowed), allowed[:10])
# direct check of small multiples
sols=[]
for n in range(-40,41):
    for t in (0,1):
        Q=n*P+t*T
        if Q.is_zero(): continue
        xx=Q[0]
        if (xx==0 or xx.is_square()) and ((2*xx-9)==0 or (2*xx-9).is_square()): sols.append((n,t,xx))
print("global solutions with |n|<=40:",sols)
