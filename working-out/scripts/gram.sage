import itertools, pickle
K=CyclotomicField(24); r3=K(3).sqrt()
R.<s,t>=K[]
X=PolynomialRing(K,'x',6); x=X.gens()
Qs=[x[0]^2+x[1]^2-x[2]^2-x[3]^2, x[0]^2+x[1]^2-x[4]^2-x[5]^2, x[5]^2-x[4]^2-x[1]^2+x[0]^2-x[3]^2+x[2]^2]
curves=[]  # (name, param list of 6 binary forms, ideal gens)
base=[r3*s, s+2*t, r3*(s+t), s-t, 2*s+t, r3*t]
for eps in itertools.product([1,-1],repeat=5):
    e=(1,)+eps; par=[ei*b for ei,b in zip(e,base)]
    curves.append(("line"+str(e),par,1))
# conics over trivial lines.  param of u^2+v^2=2w^2 through (1,1,1):
cu=[s^2-2*s*t-t^2, -s^2-2*s*t+t^2, -(s^2+t^2)]
assert cu[0]^2+cu[1]^2==2*cu[2]^2
for e in itertools.product([1,-1],repeat=3):
    u,v,w=cu
    # Y2=0: x4=e1 x3, x5=e2 x1, x6=e3 x2, x1^2+x2^2=2x3^2
    curves.append(("Y2=0"+str(e),[u,v,w,e[0]*w,e[1]*u,e[2]*v],2))
    # Y1=0: x2=e1 x1, x5=e2 x3, x6=e3 x4, x3^2+x4^2=2x1^2
    curves.append(("Y1=0"+str(e),[w,e[0]*w,u,v,e[1]*u,e[2]*v],2))
    # Y3=0: x6=e1 x5, x3=e2 x2, x4=e3 x1, x1^2+x2^2=2x5^2
    curves.append(("Y3=0"+str(e),[u,v,e[1]*v,e[2]*u,w,e[0]*w],2))
for nm,par,d in curves:
    assert all(q(*par)==0 for q in Qs), nm
def ideal_of(par):
    # linear forms vanishing on image + quadrics
    mons1=list(x); 
    M=matrix(K,[[ (m(*par)).monomial_coefficient(mm) for mm in (s^2,s*t,t^2) ] if par[0].degree()==2 else [(m(*par)).monomial_coefficient(mm) for mm in (s,t)] for m in mons1])
    lin=[sum(c*xx for c,xx in zip(v,x)) for v in M.left_kernel().basis()]
    gens=lin
    if par[0].degree()==2:
        mons2=[x[i]*x[j] for i in range(6) for j in range(i,6)]
        M2=matrix(K,[[ (m(*par)).monomial_coefficient(mm) for mm in (s^4,s^3*t,s^2*t^2,s*t^3,t^4)] for m in mons2])
        gens=gens+[sum(c*m for c,m in zip(v,mons2)) for v in M2.left_kernel().basis()]
    return gens
IDS=[ideal_of(p) for _,p,_ in curves]
n=len(curves); print("curves",n)
G=matrix(QQ,n+1,n+1)
for i in range(n):
    G[i,i]=-2; G[i,n]=G[n,i]=curves[i][2]
G[n,n]=8
for i in range(n):
    for j in range(i+1,n):
        par=curves[i][1]
        g=0
        for f in IDS[j]: g=gcd(g,f(*par))
        G[i,j]=G[j,i]=(g.degree() if g!=0 else None)
print("rank",G.rank())
save((curves,G),'gram.sobj')
