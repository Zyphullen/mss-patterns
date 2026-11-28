load('gram_lib.sage')
# components over plane line a*Y1+b*Y2+c*W=0 : param Y on line, find proportional L_j, build component ideals
def comps_over(lineform):
    a,b,c=lineform
    # kernel basis of (a,b,c)
    ker=matrix(QQ,[[a,b,c]]).right_kernel().basis()
    P=PolynomialRing(QQ,'u,v'); u,v=P.gens()
    Y=[ker[0][i]*u+ker[1][i]*v for i in range(3)]
    Ls=LJ(Y)
    # group proportional
    grp=[]
    for j,Lf in enumerate(Ls):
        for g in grp:
            k=g[0]; 
            if matrix(QQ,[[Ls[k].monomial_coefficient(m) for m in (u,v)],[Lf.monomial_coefficient(m) for m in (u,v)]]).rank()<2:
                g.append(j); break
        else: grp.append([j])
    out=[]
    # ideal of preimage: Qs plus linear relation x_k^2 * lam = x_j^2 ... : component for sign choice x_j = sqrt(ratio)*e*x_k
    rels=[]
    for g in grp:
        k=g[0]
        for j in g[1:]:
            mm=u if Ls[k].monomial_coefficient(u)!=0 else v
            ratio=Ls[j].monomial_coefficient(mm)/Ls[k].monomial_coefficient(mm)
            rels.append((j,k,ratio))
    # also the plane-line equation in x^2: a*Y1+b*Y2+c*W with Y1=(L2-L1)/2, Y2=(L4-L3)/2, W=(L1+L2)/2
    eq=a*(x[1]^2-x[0]^2)/2+b*(x[3]^2-x[2]^2)/2+c*(x[0]^2+x[1]^2)/2
    for signs in itertools.product([1,-1],repeat=len(rels)):
        gens=list(Qs)+[eq]
        ok=True
        for (j,k,ratio),e in zip(rels,signs):
            sq=K(ratio).sqrt() if K(ratio).is_square() else None
            if sq is None: ok=False;break
            gens.append(x[j]-e*sq*x[k])
        if not ok: return None,grp
        I=X.ideal(gens).radical()
        out.append(I)
    return out,grp
