import sys,time
bideg=sys.argv[1]; fld=sys.argv[2]
p=next(q for q in primes(30000,40000) if q%24==1)
F=GF(p) if fld=="p" else QQ
da,dg=(1,2) if bideg=="12" else (2,1)
nm=["a%d"%i for i in range(da+1)]+["b%d"%i for i in range(da+1)]+["c%d"%i for i in range(dg+1)]+["d%d"%i for i in range(dg+1)]+["u%d"%i for i in range(3)]+["v%d"%i for i in range(3)]
A=PolynomialRing(F,nm,order='degrevlex'); g=dict(zip(nm,A.gens()))
R=PolynomialRing(A,['s','t']); s,t=R.gens()
form=lambda pre,d: sum(g["%s%d"%(pre,k)]*s^(d-k)*t^k for k in range(d+1))
al,be,ga,de=form('a',da),form('b',da),form('c',dg),form('d',dg)
x4m1=al*ga; x4p1=be*de; x6m5=2*al*de; x6p5=be*ga
x1=(x4p1-x4m1)/2; x4=(x4p1+x4m1)/2; x5=(x6p5-x6m5)/2; x6=(x6p5+x6m5)/2
q2=x5^2+x6^2-x1^2; q3=x5^2+x6^2-x4^2
f=s*t; S2=form('u',2); S3=form('v',2)
eqs=[]
for r in [q2-f*S2^2, q3-f*S3^2]:
    for k in range(7): eqs.append(A(r.monomial_coefficient(s^(6-k)*t^k)))
# normalizations: scale of (a,b) pair: a0=1 ; scale (c,d): c0=1 ; torus s->lam s: d_last=1 (generic)
eqs+=[g['a0']-1, g['c0']-1, g['d%d'%dg]-1]
I=A.ideal(eqs); t0=time.time()
for grp in [['a0','a1'] if da==1 else ['a0','a1','a2'], ['b%d'%k for k in range(da+1)], ['u0','u1','u2'], ['v0','v1','v2']]:
    I=I.saturation(A.ideal([g[v] for v in grp]))[0]
print(bideg,fld,"dim",I.dimension(),"t",time.time()-t0,flush=True)
if I.dimension()==0:
    print("deg",I.vector_space_dimension(),flush=True)
    for P,_ in I.primary_decomposition_complete() if False else []: pass
save(I,'sext2_%s_%s.sobj'%(bideg,fld))
