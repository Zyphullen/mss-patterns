load("curves.sage")
import time
P6.<a,b,c,d,e,f>=QQ[]
Qf=lambda x0,x1,x2: a*x0^2+b*x0*x1+c*x1^2+d*x0*x2+e*x1*x2+f*x2^2
M=matrix(P6,[[2*a,b,d],[b,2*c,e],[d,e,2*f]]); DET=M.det()
def two_pts(L):
    V=matrix(QQ,[[L.monomial_coefficient(x) for x in (X0,X1,X2)]]).right_kernel().basis(); return V[0],V[1]
U.<u,v>=P6[]
def tang(L):
    A_,B_=two_pts(L); q=Qf(*[u*A_[i]+v*B_[i] for i in range(3)])
    al=q.monomial_coefficient(u^2); be=q.monomial_coefficient(u*v); ga=q.monomial_coefficient(v^2)
    return P6(be^2-4*al*ga)
TP=[(0,1,0),(1,0,0),(1,-1,0)]
APTS=[]
for L1_,L2_ in itertools.combinations(LIN,2):
    V=matrix(QQ,[[L1_.monomial_coefficient(x) for x in (X0,X1,X2)],[L2_.monomial_coefficient(x) for x in (X0,X1,X2)]]).right_kernel().basis()[0]
    V=tuple(V/[x for x in V if x!=0][-1])
    if V not in APTS: APTS.append(V)
conds=[("tan",j,tang(LIN[j])) for j in range(7)]+[("pt",APTS[k],P6(Qf(*APTS[k]))) for k in range(len(APTS))]
ch_,nch_=map(int,sys.argv[1].split("/"))
found=[]; posdim=[]
t0=time.time()
for idx,S in enumerate(itertools.combinations(range(len(conds)),5)):
    if idx%nch_!=ch_: continue
    I=P6.ideal([conds[i][2] for i in S])
    J=I.saturation(P6.ideal(DET))[0]
    dim=J.dimension()
    if dim<=0: continue
    if dim>=2: posdim.append(([conds[i][:2] for i in S],J)); continue
    for ch,var in enumerate([a,b,c,d,e,f]):
        Jc=J+P6.ideal([var-1]+[w for w in [a,b,c,d,e,f][:ch]])
        if Jc.dimension()<0: continue
        for sol in Jc.variety(QQbar):
            co=[sol[w] for w in [a,b,c,d,e,f]]
            if not any(all(co[i]*o[ch2]==o[i]*co[ch2] for i in range(6)) for o in found for ch2 in [ch]):
                found.append(co)
print("systems done %.0fs"%(time.time()-t0),"conics",len(found),"posdim systems",len(posdim),flush=True)
for S,J in posdim:
    # random member of the family: add random linear conditions until dim 1
    Jr=J
    while Jr.dimension()>1: Jr=Jr+P6.ideal([sum(ZZ.random_element(-9,10)*w for w in [a,b,c,d,e,f])])
    print("POSDIM",S,flush=True)
    for ch in range(6):
        var=[a,b,c,d,e,f][ch]; Jc=Jr+P6.ideal([var-1]+[w for w in [a,b,c,d,e,f][:ch]])
        if Jc.dimension()<0: continue
        sols=Jc.variety(QQbar)
        if sols: found.append([sols[0][w] for w in [a,b,c,d,e,f]]); print("  member added",flush=True); break
res=[]
for co in found:
    Qc=sum(x*m for x,m in zip(co,[X0^2,X0*X1,X1^2,X0*X2,X1*X2,X2^2]))
    # point on conic: intersect with X2 = 3*X0+5*X1 (generic), X1=1
    T.<y>=QQbar[]
    g=Qc.change_ring(QQbar)(y,1,3*y+5)
    rt=g.roots(QQbar)
    if not rt: continue
    P=[rt[0][0],QQbar(1),3*rt[0][0]+5]
    B2.<s,t>=QQbar[]
    D_=[s,t,0*s]
    Fq=lambda X: Qc.change_ring(QQbar)(*X)
    def Bil(X,Y): return (Fq([X[i]+Y[i] for i in range(3)])-Fq(X)-Fq(Y))/2
    par=[Fq(D_)*P[i]-2*Bil(P,D_)*D_[i] for i in range(3)]
    br=branch(par)
    rat=all(x in QQ for x in [x/ [y for y in co if y!=0][0] for x in co])
    res.append((br,co,rat))
    print("conic",[str(x) for x in co],"rational" if rat else "irrational","branch(r,nb,g)",br,flush=True)
import pickle; pickle.dump([(br,[str(x) for x in co],rat) for br,co,rat in res],open("conics_%d.pkl"%ch_,"wb"))
