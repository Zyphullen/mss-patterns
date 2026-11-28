load('gram_lib.sage')
curves,new,G=load('gram3.sobj')
GL,Hc,Bs,piv,names,C=load('lat.sobj')
Qcls,classes,res,Widx=load('fam1.sobj')
n0=len(curves)
I_of=lambda i: X.ideal([X(f) for f in new[i-n0][1].gens()])
WI=[I_of(i) for i in Widx]
# nodes of B: pairwise intersections of W-conics, as points over K
nodes=[]  # (point, set of conic indices)
for a in range(8):
    for b in range(a+1,8):
        J=(WI[a]+WI[b])
        J=J.saturation(X.ideal(list(x)))[0]
        if J.dimension()==0 or J==X.ideal(1): continue
        # points: J is 1-dim affine cone ideal (projective points). decompose
        for P in J.minimal_associated_primes():
            if P.dimension()!=1: continue
            # find point: solve linear (primes over K should be linear if split)
            lin=[f for f in P.groebner_basis() if f.degree()==1]
            if len(lin)<5: print("non-linear prime",P.gens()); continue
            M=matrix(K,[[f.monomial_coefficient(xx) for xx in x] for f in lin])
            v=M.right_kernel().basis()[0]
            v=v/[c for c in v if c!=0][0]
            for nd in nodes:
                if nd[0]==v: nd[1].update({a,b}); break
            else: nodes.append([v,{a,b}])
print("nodes of B:",len(nodes),[sorted(s) for v,s in nodes])
save(nodes,'Bnodes.sobj')
