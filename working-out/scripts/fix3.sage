load("curves.sage")
for co in [[1,10/3,25/9,-10/3,-2/9,-23/9],[1,5/3,0,5/3,4/3,4/3],[1,5/3,0,1/3,4/3,-4/3]]:
    co=[QQ(x) for x in co]
    Qc=sum(x*m for x,m in zip(co,[X0^2,X0*X1,X1^2,X0*X2,X1*X2,X2^2]))
    M=matrix(QQ,[[2*co[0],co[1],co[3]],[co[1],2*co[2],co[4]],[co[3],co[4],2*co[5]]])
    T.<y>=QQbar[]; g=Qc.change_ring(QQbar)(y,2,7*y+1); rt=g.roots(QQbar)
    P=[rt[0][0],QQbar(2),7*rt[0][0]+1]
    B2.<s,t>=QQbar[]; D_=[s,t,0*s]
    Fq=lambda X: Qc.change_ring(QQbar)(*X)
    Bil=lambda X,Y:(Fq([X[i]+Y[i] for i in range(3)])-Fq(X)-Fq(Y))/2
    par=[Fq(D_)*P[i]-2*Bil(P,D_)*D_[i] for i in range(3)]
    print(co,"det",M.det(),"branch",branch(par))
