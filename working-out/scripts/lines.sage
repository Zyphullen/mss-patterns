# Low-genus curves on S lying over lines aY1+bY2+cW=0: genus of each component of the preimage.
import itertools
K.<x>=QQ[]
res=[]
seen=set()
for a,b,c in itertools.product(range(-6,7),repeat=3):
    if (a,b,c)==(0,0,0): continue
    g_=gcd([a,b,c]); t=(a//g_,b//g_,c//g_)
    if t[[i for i in range(3) if t[i]!=0][0]]<0: t=tuple(-u for u in t)
    if t in seen: continue
    seen.add(t); a,b,c=t
    # parametrise the line by x (affine W=1); handle W=0 line separately
    if (a,b)==(0,0): continue
    if b!=0: Y1=x; Y2=(-c-a*x)/b
    else: Y1=K(-c/a); Y2=x
    fs=[1-Y1,1+Y1,1-Y2,1+Y2,1-Y1-Y2,1+Y1+Y2]
    fs=[K(f) for f in fs]
    if any(f==0 for f in fs): continue   # line is a branch line
    # square classes over Qbar of products: track valuations at roots and at infinity mod 2
    pts=set()
    for f in fs:
        for r_,_ in f.change_ring(QQbar).roots(): pts.add(r_)
    pts=sorted(pts,key=lambda z:(z.real(),z.imag()))
    def vec(f):
        v=[f.change_ring(QQbar).roots().count(None)]  # placeholder
        vv=[]
        for P in pts:
            m=0; g2=f.change_ring(QQbar)
            while g2(P)==0: g2=g2//(x-P); m+=1
            vv.append(m%2)
        vv.append(f.degree()%2)   # infinity
        return vv
    M=matrix(GF(2),[vec(f) for f in fs]); r=M.rank()
    # branch points = columns not identically zero in row space
    nb=sum(1 for j in range(M.ncols()) if any(M[i,j] for i in range(M.nrows())))
    if r==0: continue
    g=(2^r*(-2)+nb*2^(r-1))/2^r*2^r/2+1 if False else ( (2^r)*(-2) + nb*2^(r-1) )/2+1
    res.append((g,t,r,nb))
res.sort()
for g,t,r,nb in res[:25]: print("genus",g,"line aY1+bY2+cW=0",t,"rank",r,"branch pts",nb)
print("count lines",len(res),"with g<=1:",sum(1 for z in res if z[0]<=1))
