curves,new,G=load('gram3.sobj')
GL,Hc,Bs,piv,names,C=load('lat.sobj'); GL=GL.change_ring(ZZ)
coords=[vector(ZZ,Bs.transpose().solve_right(c)) for c in C]
H=coords[-1]; known=coords[:-1]
Qcls,classes,res,Widx=load('fam1.sobj')
orbits,grp=load('deck.sobj')
rat=[i for i in range(len(known)) if known[i]*GL*known[i]==-2]
for ci in [2,0]:
    k,src,prof=res[ci]; F=vector(ZZ,k)
    comps=[i for i in rat if known[i]*GL*F==0]
    import networkx as nx
    Gr=nx.Graph(); Gr.add_nodes_from(comps)
    for a in comps:
        for b in comps:
            if a<b and known[a]*GL*known[b]>0: Gr.add_edge(a,b)
    fibres=[frozenset(tuple(known[i]) for i in c) for c in nx.connected_components(Gr)]
    secs=[i for i in rat if known[i]*GL*F==1]
    print("class",ci,"special fibres",len(fibres),"sections(-2, F.C=1) known:",len(secs))
    for idx,g in enumerate(grp):
        if idx==0: continue
        if F*g!=F: continue
        perm=[fibres.index(frozenset(tuple(vector(ZZ,v)*g) for v in fb)) for fb in fibres]
        fixedfib=sum(1 for i,p in enumerate(perm) if p==i)
        bits=[j+1 for j in range(5) if (idx>>j)&1]
        # action on W-conics
        wperm=[ [tuple(known[w]) for w in Widx].index(tuple(known[w]*g)) for w in Widx]
        print("  deck flip x",bits,": fixes F; fixes",fixedfib,"of",len(fibres),"special fibres", "(trivial on base)" if fixedfib>=3 else "", "| W-conic perm",wperm)
