import itertools
P.<x0,x1,x2,x3,x4,x5>=QQ[]
X=P.gens()
I=P.ideal([x0^2+x1^2-x2^2-x3^2, x0^2+x1^2-x4^2-x5^2, x0^2-x1^2+2*x2^2-2*x4^2])
pairs=[{0,1},{2,3},{4,5}]
autos=[]
for p in itertools.permutations(range(6)):
    if not all(set(p[i] for i in pr) in pairs for pr in pairs): continue
    phi=P.hom([X[p[i]] for i in range(6)])
    if all(phi(g) in I for g in I.gens()): autos.append(p)
print("pair-preserving permutations preserving Y6:",len(autos))
kept0={0,3,4,5}
targets=[{0,3,4,5},{1,2,4,5},{0,1,2,4},{0,1,3,5},{0,2,3,4},{1,2,3,5}]
for T in targets:
    hit=[p for p in autos if set(p[i] for i in kept0)==T]
    print(sorted(T),"reached by",hit[:1])
