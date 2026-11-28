load('ell.sage')
# finite double points of the 6 lines
Lv=[(-1,0,1),(1,0,1),(0,-1,1),(0,1,1),(-1,-1,1),(1,1,1)]
pts=set()
for i,j in itertools.combinations(range(6),2):
    p=vector(QQ,Lv[i]).cross_product(vector(QQ,Lv[j]))
    if p[2]!=0: p=p/p[2]
    else:
        for c in p:
            if c!=0: p=p/c; break
    pts.add(tuple(p))
pts=sorted(pts); print(len(pts),"double pts")
lines=set()
for p,q in itertools.combinations(pts,2):
    l=vector(QQ,p).cross_product(vector(QQ,q)); l=l/gcd(list(l)) 
    for c in l:
        if c!=0: l=l*sign(c); break
    lines.add(tuple(l))
print(len(lines),"lines")
new=[]
for l in sorted(lines):
    if l in [(1,0,0),(0,1,0),(1,1,0)]: continue
    if any(matrix(QQ,[l,Lv_]).rank()<2 for Lv_ in Lv): continue
    C,grp=comps_over(l)
    if C is None: print(l,"not split over K",grp); continue
    hp=C[0].hilbert_polynomial()
    print(l,grp,len(C),hp)
    for I in C: new.append((l,I))
curves_p=[(nm,par,d) for nm,par,d in curves]
n0=len(curves); n=n0+len(new)
G=matrix(QQ,n+1,n+1)
G[:n0,:n0]=G0[:n0,:n0]; 
for i in range(n0): G[i,n]=G[n,i]=G0[i,n0]
G[n,n]=8
for a,(l,I) in enumerate(new):
    i=n0+a; hpI=I.hilbert_polynomial(); G[i,i]=2*(1-hpI(0))-2; G[i,n]=G[n,i]=I.hilbert_polynomial().leading_coefficient()
    for j in range(n0):
        g=0
        for f in I.gens(): g=gcd(g,f(*curves[j][1]))
        G[i,j]=G[j,i]=g.degree()
    for b in range(a):
        I2=new[b][1]
        G[i,n0+b]=G[n0+b,i]=length(I+I2) if I!=I2 else 0
print("rank",G.rank())
print(G.change_ring(ZZ).rank() if all(c in ZZ for c in G.list()) else 'nonint')
save((curves,new,G),'gram3.sobj')
