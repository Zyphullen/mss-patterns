curves,new,G=load('gram3.sobj')
GL,Hc,Bs,piv,names,C=load('lat.sobj'); GL=GL.change_ring(ZZ)
coords=[vector(ZZ,Bs.transpose().solve_right(c)) for c in C]
H=coords[-1]; known=coords[:-1]
def enum(emax=4):
    h=GL*H; Q=(h.column()*h.row()-4*GL).change_ring(ZZ)
    res=pari(Q).qfminim(emax^2+8,10^7,2); out=[]
    for col in res[2]:
        w=vector(ZZ,[ZZ(a) for a in col])
        for ww in (w,-w):
            e=ww*h; dd=ww*GL*ww
            if 0<e<=emax and dd in (-2,0): out.append((e,dd,ww))
    return out
cls=enum()
ip=lambda a,b:a*GL*b
kset={tuple(k):names[i] for i,k in enumerate(known)}
rat_known=[k for i,k in enumerate(known) if ip(k,k)==-2]
ell_known=[k for i,k in enumerate(known) if ip(k,k)==0]
print("known rational curves",len(rat_known),"distinct classes",len(set(map(tuple,rat_known))),"; known elliptic curves",len(ell_known),"distinct classes",len(set(map(tuple,ell_known))))
from collections import Counter
summary=Counter(); surv=[]
for e,dd,w in sorted(cls,key=lambda z:z[0]):
    isk=tuple(w) in kset
    neg=any(ip(w,k)<0 for k in rat_known if tuple(k)!=tuple(w))
    if dd==0: neg=neg  # elliptic: D.C>=0 for all curves needed for nef
    tag="known" if isk else ("reducible(neg with known)" if neg else "CANDIDATE")
    summary[(e,dd,tag)]+=1
    if tag=="CANDIDATE": surv.append((e,dd,w))
for k in sorted(summary): print(k,summary[k])
save((surv,known,H,GL,names),'surv.sobj')
