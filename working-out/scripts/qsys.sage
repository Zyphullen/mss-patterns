# Plane quartics (and double conics) totally tangent to the 6 finite lines  <=>  conics on the K3 Y6={x_j^2=L_j} in P^5.
# Unknown binary quadratics q_j (over C, constants absorbed):  q1^2+q2^2=q3^2+q4^2=q5^2+q6^2,  q1^2-q2^2+2q3^2-2q5^2=0.
# Case A: q1 has distinct roots -> q1=s*t (PGL2), torus: q2=a s^2+b st+a t^2 (if q2 has s^2,t^2 coeffs nonzero) ...
import sys,time
case=sys.argv[1]
names=['a2','b2','c2']+[x+str(j) for j in range(3,7) for x in 'abc']
R=PolynomialRing(QQ,names+['zz'],order='degrevlex'); V=R.gens()
S.<s,t>=R[]
q2=V[0]*s^2+V[1]*s*t+V[2]*t^2
qs=[None,None,q2]+[V[3+3*(j-3)]*s^2+V[4+3*(j-3)]*s*t+V[5+3*(j-3)]*t^2 for j in range(3,7)]
zz=V[-1]
if case=="A": q1=s*t; extra=[V[0]-V[2]]          # torus normalisation a2=c2 (needs a2*c2!=0, handled in A0)
elif case=="A0": q1=s*t; extra=[V[2]]             # q2 has no t^2 term (then a2!=0 or q2 = st-multiple); fix a2=1 by torus+scale? keep free
elif case=="B": q1=s^2; extra=[]                  # q1 perfect square (contact 4)
elif case=="B1": q1=s^2; extra=[V[1],V[2]-1]
elif case=="B2": q1=s^2; extra=[V[2],V[1]-1,V[0]]
qs[1]=q1
rels=[qs[1]^2+qs[2]^2-qs[3]^2-qs[4]^2, qs[1]^2+qs[2]^2-qs[5]^2-qs[6]^2, qs[1]^2-qs[2]^2+2*qs[3]^2-2*qs[5]^2]
eqs=[c for r in rels for c in r.coefficients()]+extra
# exclude degenerate: q's all proportional to each other / to q1 (multiple covers of lines); require q2 not multiple of q1:
# discriminant-type nondegeneracy: the 2x3 matrix rows q1,q2 has rank 2  -> saturate by its 2x2 minors (use one random combination)
c1=vector(R,[q1.monomial_coefficient(s^2),q1.monomial_coefficient(s*t),q1.monomial_coefficient(t^2)])
c2=vector(R,[V[0],V[1],V[2]])
minors=[c1[i]*c2[j]-c1[j]*c2[i] for i in range(3) for j in range(i+1,3)]
I=R.ideal(eqs)
t0=time.time()
J=I
for mnr in minors:
    if mnr!=0:
        pass
Jsat=I.saturation(R.ideal(minors))[0]
print(case,"sat done %.1fs"%(time.time()-t0),"dim",Jsat.dimension(),flush=True)
pd=Jsat.primary_decomposition() if Jsat.dimension()<=3 else []
for P in pd:
    print("component dim",P.dimension(),"gens",[str(g) for g in P.gens()][:12],flush=True)
