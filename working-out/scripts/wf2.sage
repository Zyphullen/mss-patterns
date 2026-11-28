load('gram_lib.sage')
curves,new,G=load('gram3.sobj')
out=load('fam3.sobj'); n0=len(curves)
I_of=lambda i: X.ideal([X(f) for f in new[i-n0][1].gens()])
GL,Hc,Bs,piv,names,C=load('lat.sobj'); GL=GL.change_ring(ZZ)
coords=[vector(ZZ,Bs.transpose().solve_right(c)) for c in C]; known=coords[:-1]
for ci in [2,0]:
    k,src,prof,lin,lam,base=out[ci]; l1,l2=lin
    print("class",ci,"fibration forms:",l1,"|",l2, "rational coeffs:", all(c in QQ for f in lin for c in f.coefficients()))
    F=vector(ZZ,k)
    secs=[i for i in range(len(curves)) if known[i]*GL*known[i]==-2 and known[i]*GL*F==1 and names[i][:4] in ("Y1=0","Y2=0","Y3=0")]
    for i in secs[:3]:
        par=curves[i][1]; R=par[0].parent(); s,t=R.gens()
        a1=l1(*par); a2=l2(*par)   # quadratic forms in s,t
        for L in [2,3/5,-7/4,11]:
            g=(a1-L*a2)
            # roots: one is base point (common with E'), other moving
            fa=g.factor()
            pts=[]
            for f,e in fa:
                if f.degree()==1:
                    c0=f.coefficients(); 
                    r=-f.monomial_coefficient(t)/f.monomial_coefficient(s) if f.monomial_coefficient(s)!=0 else None
                    pt=[p(r,1) if r is not None else p(1,0) for p in par]
                    pts.append(pt)
            out2=[]
            for pt in pts:
                pt=vector(K,pt); 
                W=(pt[0]^2+pt[1]^2)/2
                if W==0: out2.append("W=0"); continue
                Ls=[pt[j]^2/W for j in range(6)]
                Y1=(pt[1]^2-pt[0]^2)/(2*W); Y2=(pt[3]^2-pt[2]^2)/(2*W)
                onF = (l1(*pt)-L*l2(*pt))==0
                out2.append(("Y=(%s,%s)"%(Y1,Y2),"all L_j/W squares:",all(QQ(z).is_square() for z in Ls) if all(z in QQ for z in Ls) else "irr"))
            print("  section",names[i],"lam",L,":",out2)
