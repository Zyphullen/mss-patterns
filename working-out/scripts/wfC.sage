P.<x0,x1,x2,x3,x4,x5>=QQ[]
I=P.ideal([x0^2+x1^2-x2^2-x3^2, x0^2+x1^2-x4^2-x5^2, x0^2-x1^2+2*x2^2-2*x4^2])
# sanity: random rational hourglass-type point check of relations via L's
W,Y1,Y2=var('W Y1 Y2')
L=[W-Y1,W+Y1,W-Y2,W+Y2,W-Y1-Y2,W+Y1+Y2]
for g in I.gens(): print(expand(g(*[sqrt(l)for l in L])^1).simplify_full() if False else g.subs({x0:1}) is not None)
Ls=[l for l in L]
chk=[(g.change_ring(SR))(*[sqrt(l) for l in L]) for g in I.gens()]
print("Y6 eqs vanish on L:",[expand(c^1).simplify_full()==0 for c in chk])
import itertools
G=SymmetricGroup(6)
def img(perm,signs):
    xs=P.gens(); return [signs[i]*xs[perm[i]] for i in range(6)]
targets={8:"x2 - x5, x3 + x4",14:"x0 - x5, x1 + x4"}
# map class2 forms (x0-x2, x1+x3) to class 8 forms: need phi with phi(x0)-phi(x2), phi(x1)+phi(x3) spanning same pencil
for tgt,(fa,fb) in {8:(x2-x5,x3+x4),14:(x0-x5,x1+x4)}.items():
    found=None
    for p in itertools.permutations(range(6)):
        for sg in itertools.product([1,-1],repeat=6):
            if sg[0]!=1: continue
            im=img(p,sg); phi=P.hom(im)
            a=phi(x0-x2); b=phi(x1+x3)
            if not ((a==fa and b==fb) or (a==fa and b==-fb)): continue
            if all(phi(g) in I for g in I.gens()):
                found=(p,sg); break
        if found: break
    print("class",tgt,"image of class 2 under Y6 automorphism (x_i -> sign*x_perm(i)):",found)
