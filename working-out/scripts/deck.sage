load('gram_lib.sage')
curves,new,G=load('gram3.sobj')
GL,Hc,Bs,piv,names,C=load('lat.sobj'); GL=GL.change_ring(ZZ)
coords=[vector(ZZ,Bs.transpose().solve_right(c)) for c in C]
H=coords[-1]; known=coords[:-1]
IDS=[ideal_of(p) for _,p,_ in curves]+[X.ideal(I.gens()) for l,I in new]
GB=[tuple(I.groebner_basis()) for I in IDS]; idx={g:i for i,g in enumerate(GB)}
Kmat=matrix(ZZ,known); rows=Kmat.pivot_rows(); A=Kmat.matrix_from_rows(rows)
decks=[]
for j in range(1,6):   # x_j -> -x_j  (j=0 redundant projectively)
    perm=[]
    for I in IDS:
        J=X.ideal([f.subs({x[j]:-x[j]}) for f in I.gens()])
        perm.append(idx[tuple(J.groebner_basis())])
    M=A.inverse()*matrix(ZZ,[known[perm[i]] for i in rows])
    assert all(known[i]*M==known[perm[i]] for i in range(len(known)))
    decks.append(M)
grp=[identity_matrix(ZZ,20)]
for M in decks: grp=grp+[g*M for g in grp]
out=load('enumG8.sobj')
six=[w for e,dd,tag,w in out if e==6 and tag=="irr-candidate"]
from collections import Counter
st=Counter(); seen=set(); orbits=[]
for w in six:
    if tuple(w) in seen: continue
    orb={tuple(w*g) for g in grp}; seen|=orb
    stab=sum(1 for g in grp if w*g==w)
    orbits.append((w,len(orb),stab)); st[(len(orb),stab)]+=1
print("orbits of the 96 Q-sextics under deck group (Z/2)^5: (orbit size, stabilizer):",st)
# intersection pattern with known curves for one per orbit
Wc=[k for i,k in enumerate(known) if names[i].startswith("(0, 0, 1)")]
lines=[k for i,k in enumerate(known) if names[i].startswith("line")]
for w,o,s in orbits:
    print("orbit",o,"stab",s,"D.lines",sorted(Counter(int(w*GL*l) for l in lines).items()),"D.Wconics",[int(w*GL*c) for c in Wc],
      "D.trivconics", {tag:sorted(int(w*GL*known[i]) for i in range(len(known)) if names[i].startswith(tag)) for tag in ["Y1=0","Y2=0","Y3=0"]})
save((orbits,grp),'deck.sobj')
