K.<r3>=NumberField(x^2-3)
R.<Y1,Y2>=K[]
cons=[[0,1,1,-r3/2,-r3,1],[1,1,0,-r3,-r3/2,1],[0,1,0,r3/2,-r3/2,-1]]
for co in cons:
    Q=co[0]*Y1^2+co[1]*Y1*Y2+co[2]*Y2^2+co[3]*Y1+co[4]*Y2+co[5]
    sig=K.hom([-r3]); Qc=R({k:sig(v) for k,v in Q.dict().items()})
    I=R.ideal([Q,Qc]); V=I.variety()
    rat=[p for p in V if p[Y1] in QQ and p[Y2] in QQ]
    def sqq(x): return x>=0 and QQ(x).is_square()
    print(co,"common points",len(V),"rational",[(p[Y1],p[Y2]) for p in rat],
          "hourglass" ,[all(sqq(v) for v in [1-p[Y1],1+p[Y1],1-p[Y2],1+p[Y2],1-p[Y1]-p[Y2],1+p[Y1]+p[Y2]]) for p in rat])
