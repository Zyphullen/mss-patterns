import pickle
from collections import Counter
RES=pickle.load(open("qres_A.pkl","rb"))
B2.<u,w>=CC[]
cnt=Counter()
for br,degs,qv in RES:
    rows=[[CC(sage_eval(x.replace('?',''),locals={'I':CC(I)})) for x in r] for r in qv]
    qq=[r_[0]*u^2+r_[1]*u*w+r_[2]*w^2 for r_ in rows]
    Ls=[x^2 for x in qq]
    par=[(Ls[1]-Ls[0])/2,(Ls[3]-Ls[2])/2,(Ls[0]+Ls[1])/2]
    M=matrix(CC,[[p.monomial_coefficient(u^k*w^(4-k)) for k in range(5)] for p in par])
    sv=M.singular_values(); rk=sum(1 for x in sv if abs(x)>1e-8*max(sv))
    ker=[]
    if rk<3:
        k=M.left_kernel().basis()[0]; k=k/max(k,key=abs); ker=tuple((round(k[i].real(),3),round(k[i].imag(),3)) for i in range(3))
    cnt[(rk,ker,br)]+=1
for k,v in cnt.items(): print("rank",k[0],"line coeffs (Y1,Y2,W)",k[1],"branch",k[2],"count",v)
