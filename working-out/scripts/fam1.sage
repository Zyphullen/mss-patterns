load('gram_lib.sage')
curves,new,G=load('gram3.sobj')
GL,Hc,Bs,piv,names,C=load('lat.sobj'); GL=GL.change_ring(ZZ)
coords=[vector(ZZ,Bs.transpose().solve_right(c)) for c in C]
H=coords[-1]; known=coords[:-1]
mats=[M for a,M in load('galmats.sobj')]
n0=len(curves)
ellidx=[i for i in range(len(known)) if known[i]*GL*known[i]==0]
classes={}
for i in ellidx: classes.setdefault(tuple(known[i]),[]).append(i)
Qcls=[k for k in classes if all(vector(ZZ,k)*M==vector(ZZ,k) for M in mats)]
print("elliptic classes",len(classes),"Q-fixed",len(Qcls))
Widx=[i for i in range(len(known)) if names[i].startswith("(0, 0, 1)")]
res=[]
for k in Qcls:
    F=vector(ZZ,k); Fc=tuple(H-F)
    src=classes.get(Fc)
    prof=[int(F*GL*known[w]) for w in Widx]
    print("class members",[names[i] for i in classes[k]],"| H-F known:", [names[i] for i in src] if src else None, "| W-profile",prof)
    res.append((k,src,prof))
save((Qcls,classes,res,Widx),'fam1.sobj')
