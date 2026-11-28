load('gram_lib.sage')
curves,new,G=load('gram3.sobj')
GL,Hc,Bs,piv,names,C=load('lat.sobj')
Qcls,classes,res,Widx=load('fam1.sobj')
nodes=load('Bnodes.sobj')
n0=len(curves)
I_of=lambda i: X.ideal([X(f) for f in new[i-n0][1].gens()])
from collections import defaultdict
out=[]
for k,src,prof in res:
    E=I_of(src[0])
    lin=[f for f in E.groebner_basis() if f.degree()==1]
    assert len(lin)==2
    l1,l2=lin
    lam=defaultdict(list); base=[]
    for v,s in nodes:
        a,b=l1(*v),l2(*v)
        if a==0 and b==0: base.append(sorted(s)); continue
        lam[(a/b) if b!=0 else 'inf'].append(sorted(s))
    multi={L:ss for L,ss in lam.items() if len(ss)>=2}
    cover={L:len(set().union(*[set(s) for s in ss])) for L,ss in multi.items()}
    print(names[classes[k][0]].split('#')[0],"prof",prof,"| nodes on base curve:",len(base),"| fibres with >=2 nodes:",{str(L)[:30]:(len(multi[L]),cover[L]) for L in multi},flush=True)
    out.append((k,src,prof,lin,dict(lam),base))
save(out,'fam3.sobj')
