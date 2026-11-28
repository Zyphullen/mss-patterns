load('gram_lib.sage')
curves,new,G=load('gram3.sobj')
Qcls,classes,res,Widx=load('fam1.sobj')
nodes=load('Bnodes.sobj'); out=load('fam3.sobj')
n0=len(curves)
I_of=lambda i: X.ideal([X(f) for f in new[i-n0][1].gens()])
WI=[I_of(i) for i in Widx]
R.<b,c>=K[]
L.<lam>=K[]
emb=K.embeddings(QQbar)[0]
for ci,(k,src,prof,lin,lamd,base) in enumerate(out):
    if 1 in prof: continue
    l1,l2=lin
    vals=[]  # (type, value in QQbar)
    for kk in range(8):
        if prof[kk]!=2: continue
        I=WI[kk]; gb=I.groebner_basis()
        linf=[f for f in gb if f.degree()==1]; quad=[f for f in gb if f.degree()==2][0]
        M=matrix(K,[[f.monomial_coefficient(xx) for xx in x] for f in linf])
        Bp=M.right_kernel().basis()
        p0=[v for v,s in nodes if kk in s][0]
        # basis e1=p0, e2,e3 completing
        e=[vector(K,p0)]
        for v in Bp:
            if matrix(K,e+[v]).rank()>len(e): e.append(v)
        e=e[:3]
        S3.<A,Bv,Cv>=K[]
        pt=[e[0][i]*A+e[1][i]*Bv+e[2][i]*Cv for i in range(6)]
        Qr=quad(*pt)
        Lf=Qr.coefficient({A:1}); Q2=Qr.subs({A:0})
        assert Qr.coefficient({A:2})==0
        phi=[-Q2*e[0][i]+ (Bv*e[1][i]+Cv*e[2][i])*Lf for i in range(6)]
        f1=l1(*phi); f2=l2(*phi)
        g=gcd(f1,f2); f1=f1//g; f2=f2//g
        # as binary forms in Bv,Cv of degree 2; discriminant of f1 - lam f2
        T.<bb,cc,ll>=K[]
        F=T(f1.subs({A:0}).subs({Bv:bb,Cv:cc}) - ll*f2.subs({A:0}).subs({Bv:bb,Cv:cc}))
        a2=F.coefficient({bb:2,cc:0}); a1=F.coefficient({bb:1,cc:1}); a0=F.coefficient({bb:0,cc:2})
        disc=L((a1^2-4*a2*a0).subs({bb:0,cc:0}).univariate_polynomial()(lam)) if True else None
        for r in disc.change_ring(QQbar if False else K).roots(QQbar):
            vals.append(("tangent C%d"%kk,r[0]))
    for Lv,ss in lamd.items():
        vals.append(("node %s"%ss, emb(Lv) if Lv!='inf' else None))
    # group
    groups=[]
    for t,v in vals:
        for gp in groups:
            if gp[0]==v: gp[1].append(t); break
        else: groups.append([v,[t]])
    print("class",ci,prof,"; coincidence groups with >=2 events:",[(CC(v) if v is not None else 'inf',ts) for v,ts in groups if len(ts)>=2],flush=True)
