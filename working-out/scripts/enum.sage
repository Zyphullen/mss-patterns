curves,new,G=load('gram3.sobj')
GL,Hc,Bs,piv,names,C=load('lat.sobj')
GL=GL.change_ring(ZZ); n=len(names)
# classes of all known curves in basis Bs:  C[i] are pivot-coords; basis Bs (rows in pivot coords)
coords=[Bs.transpose().solve_right(c) for c in C]   # n+1 entries, last = H
assert all(v in ZZ^20 for v in coords)
H=vector(ZZ,coords[-1]); known=[vector(ZZ,v) for v in coords[:-1]]
# overlattice: isotropic element of discriminant group
L=IntegralLattice(GL); q=L.discriminant_group()
iso=[g for g in q if g!=0 and g.q()==0][0]
v=vector(QQ,list(iso.lift()))
print("iso lift",v, "v.v=",v*GL*v)
B2=matrix(QQ,list(identity_matrix(QQ,20).rows())+[v])
# HNF of rational lattice
d=B2.denominator(); B2i=(B2*d).change_ring(ZZ).echelon_form()[:20]/d
G2=B2i*GL*B2i.transpose(); print("overlattice det",G2.det(), "even",all(G2[i,i]%2==0 for i in range(20)), "integral", all(x in ZZ for x in G2.list()))
def enum_in(Bm,Gm,label,emax=4):
    Gm=Gm.change_ring(ZZ)
    Hl=Bm.transpose().solve_right(vector(QQ,H))  # coords of H in Bm basis
    h=Gm*Hl
    Q=(h.column()*h.row()-4*Gm)
    Q=Q.change_ring(ZZ)
    bound=emax^2+8
    res=pari(Q).qfminim(bound,10^7,2)  # flag 2 exact
    print(label,"vectors with 4Phi<=",bound,":",res[0])
    out=[]
    for col in res[2]:
        w=vector(ZZ,[ZZ(a) for a in col])
        for sgn in (1,-1):
            ww=sgn*w; e=ww*h; dd=ww*Gm*ww
            if e>0 and dd in (-2,0) and e<=emax:
                out.append((e,dd,Bm.transpose()*ww))  # back to L' coords (rational)
    return out
res1=enum_in(identity_matrix(QQ,20),GL,"L'")
res2=enum_in(B2i,G2,"L''")
from collections import Counter
print("L' :",Counter((e,d) for e,d,_ in res1))
print("L'':",Counter((e,d) for e,d,_ in res2))
save((res2,known,H,GL,names),'enum.sobj')
