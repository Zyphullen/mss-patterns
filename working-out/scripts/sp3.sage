load('sp2.sage') if False else None
G.<I>=QuadraticField(-1); O=G.ring_of_integers()
def eps(x0,x1):
    g=gcd(x0,x1); q=G(x0/g+I*x1/g)/(1+I)
    for e in [1,I]:
        for s in [1,-1]:
            a2=q/(s*e)
            if a2.is_square() and a2.sqrt() in O: return e
X=[1,7,5,5,1,7]; w=5   # trivial point (24/25,0)
import itertools
pats=set()
for sg in itertools.product([1,-1],repeat=6):
    Y=[s*v for s,v in zip(sg,X)]
    pats.add(tuple(str(eps(Y[2*k],Y[2*k+1])) for k in range(3)))
print(len(pats),"eps-twists reached from one trivial point by sign flips:",sorted(pats))
