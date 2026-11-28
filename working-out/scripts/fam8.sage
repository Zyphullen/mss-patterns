curves,new,G=load('gram3.sobj')
GL,Hc,Bs,piv,names,C=load('lat.sobj'); GL=GL.change_ring(ZZ)
coords=[vector(ZZ,Bs.transpose().solve_right(c)) for c in C]
H=coords[-1]; known=coords[:-1]
Qcls,classes,res,Widx=load('fam1.sobj')
rat=[i for i in range(len(known)) if known[i]*GL*known[i]==-2]
mats=[M for a,M in load('galmats.sobj')]
import networkx as nx
tot={}
for ci,(k,src,prof) in enumerate(res):
    F=vector(ZZ,k)
    orth=[i for i in rat if known[i]*GL*F==0]
    Gr=nx.Graph(); Gr.add_nodes_from(orth)
    for a in orth:
        for b in orth:
            if a<b and known[a]*GL*known[b]>0: Gr.add_edge(a,b)
    fibres=[]
    for comp in nx.connected_components(Gr):
        comp=sorted(comp); deg=sum(known[i]*GL*H for i in comp)
        kinds=sorted(set(names[i].split('(')[0] if not names[i].startswith('(') else ('W-conic' if names[i].startswith('(0, 0, 1)') else 'other') for i in comp))
        typ=[ ('line' if names[i].startswith('line') else ('W-conic' if names[i].startswith('(0, 0, 1)') else names[i][:4])) for i in comp]
        fibres.append((len(comp),deg,sorted(typ)))
    # euler from reducible: each fibre of n components with cycle -> I_n, e=n
    print(ci,prof,"reducible fibres (n comps, sum deg of found comps, types):",fibres)
