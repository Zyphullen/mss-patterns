L2r,L3r,Wr,ptr=load('hgD.sobj')
R=L2r.parent(); u,v=R.gens()
for (a,b) in [(1,1),(1,-1)]:
    x0,x3,x4,x5=[p(a,b) for p in ptr]
    W=(x4^2+x5^2)/2; Y1=W-x0^2; Y2=x3^2-W
    print((a,b),"x0,x3,x4,x5=",(x0,x3,x4,x5),"W",W,"Y1/W",Y1/W,"Y2/W",Y2/W,"L2",L2r(a,b),"L3",L3r(a,b))
