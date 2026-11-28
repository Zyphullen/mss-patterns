curves,new,G=load('gram3.sobj')
GL,Hc,Bs,piv,names,C=load('lat.sobj'); GL=GL.change_ring(ZZ)
coords=[vector(ZZ,Bs.transpose().solve_right(c)) for c in C]
H=coords[-1]; known=coords[:-1]
Qcls,classes,res,Widx=load('fam1.sobj')
mats=[M for a,M in load('galmats.sobj')]
rat=[i for i in range(len(known)) if known[i]*GL*known[i]==-2]
A=block_matrix(ZZ,[[M-identity_matrix(ZZ,20) for M in mats]],nrows=1)
Kb=A.left_kernel().basis_matrix(); rG=Kb.nrows()
for ci,(k,src,prof) in enumerate(res):
    F=vector(ZZ,k)
    comps=[i for i in rat if known[i]*GL*F==0]
    # Shioda-Tate over Qbar: rank MW = 20 - 2 - sum(m_v-1); triv lattice = span(F, section, comps)
    T=matrix(ZZ,[F]+[known[i] for i in comps])
    rT=T.rank()   # = 1 + sum(m_v-1)
    rk_bar=20-1-rT  # minus zero section
    # over Q: invariant parts: trivial lattice ∩ invariant
    TQ=(T.row_space().intersection(Kb.row_space())).rank()
    rk_Q=rG-1-TQ
    secQ=[names[i] for i in rat if known[i]*GL*F==1 and all(known[i]*M==known[i] for M in mats)]
    print(ci,prof[:3],"MW rank over Qbar(l):",rk_bar," over Q(l) (if a Q-section exists):",rk_Q," Q-rational sections among known curves:",secQ[:4],len(secQ))
