import sys,itertools
pair=eval(sys.argv[1]); fld=sys.argv[2]
p=next(q for q in primes(30000,40000) if q%24==1)
F=GF(p) if fld=="p" else QQ
eps=[1 if j in pair else 0 for j in range(6)]
nv=sum(3 if e else 4 for e in eps)
names=[]
for j in range(6):
    for k in range(3 if eps[j] else 4): names.append("a%d_%d"%(j,k))
A=PolynomialRing(F,names,order='degrevlex')
R=PolynomialRing(A,['s','t']); s,t=R.gens(); gs=A.gens()
S=[];i=0
for j in range(6):
    d=2 if eps[j] else 3
    S.append(sum(gs[i+k]*s^(d-k)*t^k for k in range(d+1))); i+=d+1
f=s*t
Fj=[f^eps[j]*S[j]^2 for j in range(6)]
rels=[Fj[0]+Fj[1]-Fj[2]-Fj[3], Fj[0]+Fj[1]-Fj[4]-Fj[5], Fj[5]-Fj[4]-Fj[1]+Fj[0]-Fj[3]+Fj[2]]
eqs=[]
for r in rels:
    for m in [s^(6-k)*t^k for k in range(7)]: eqs.append(r.monomial_coefficient(m))
eqs=[A(e) for e in eqs]
print(len(eqs),eqs[0])
# normalize: first coeff of S[pick] =1 and last coeff of another =1
j0=[j for j in range(6) if not eps[j]][0]; j1=[j for j in range(6) if not eps[j]][1]
ag=A.gens(); idx=lambda j,k: names.index("a%d_%d"%(j,k))
d1=2 if eps[j1] else 3
eqs+= [ag[idx(j0,0)]-1, ag[idx(j1,d1)]-1]
I=A.ideal(eqs)
# remove degenerate: all S_j nonzero; saturate by product of a few coefficients
import time; t0=time.time()
for j in range(6):
    d=2 if eps[j] else 3
    I=I.saturation(A.ideal([ag[idx(j,k)] for k in range(d+1)]))[0]
print("pair",pair,"field",fld,"dim",I.dimension(),"time",time.time()-t0,flush=True)
if I.dimension()==0: print("degree",I.vector_space_dimension())
save(I,'sext_%s_%s.sobj'%("".join(map(str,pair)),fld))
