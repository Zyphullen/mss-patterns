import sys
load('gram_lib.sage')
curves,new,G=load('gram3.sobj')
out=load('fam3.sobj')
n0=len(curves)
I_of=lambda i: X.ideal([X(f) for f in new[i-n0][1].gens()])
IY=X.ideal(Qs)
B=x[0]^2+x[1]^2
which=[int(a) for a in sys.argv[1:]] if len(sys.argv)>1 else range(len(out))
for ci in which:
    k,src,prof,lin,lam,base=out[ci]
    l1,l2=lin; E=I_of(src[0])
    print("=== class",ci,"prof",prof,flush=True)
    for L,ss in lam.items():
        if len(ss)<2: continue
        hyp=(l1-L*l2) if L!='inf' else l2
        J=(IY+X.ideal([hyp])).saturation(E)[0].saturation(X.ideal(list(x)))[0]
        comps=J.minimal_associated_primes()
        info=[]
        for P in comps:
            hp=P.hilbert_polynomial(); deg=hp.leading_coefficient(); g=1-hp(0)
            inB = B in P
            # multiplicities of B on component
            Z=(P+X.ideal([B])).saturation(X.ideal(list(x)))[0]
            mults=[]
            if not inB:
                for Q in Z.primary_decomposition():
                    mults.append(Q.hilbert_polynomial())
            info.append(("deg",deg,"pa",g,"inB",inB,"B-mults",[str(m) for m in mults]))
        print(" lam",str(L)[:40],"nodes",len(ss),"| components:",info,flush=True)
