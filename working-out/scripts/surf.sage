# Invariants of the full hourglass surface S: (Z/2)^6 cover of P^2 (coords Y1:Y2:W) branched over the 7 lines
# L1,2: Y1=+-W, L3,4: Y2=+-W, L5,6: Y1+Y2=+-W, L0: W=0 ; triple points T1=(0:1:0) (L1,L2,L0), T2=(1:0:0) (L3,L4,L0), T3=(1:-1:0) (L5,L6,L0).
# Pardini: on Y=Bl_{T1,T2,T3}P^2, f_*O_S = sum_chi L_chi^{-1}, 2L_chi = sum of branch divisors D with chi(sigma_D)=-1.
import itertools
R.<X0,X1,X2>=QQ[]   # X0=Y1, X1=Y2, X2=W
T=[(0,1,0),(1,0,0),(1,-1,0)]
def h0(d,mult):
    # dim of degree-d forms vanishing to order mult[k] at T[k]
    if d<0: return 0
    mons=[X0^i*X1^j*X2^(d-i-j) for i in range(d+1) for j in range(d+1-i)]
    rows=[]
    for k,P in enumerate(T):
        mk=mult[k]
        if mk<=0: continue
        for a in range(mk):
            for b in range(mk-a):
                # all partial derivatives of order < mk vanish at P
                for c_ in [0]:
                    pass
        # use derivatives: all derivatives of total order < mk
        for o in range(mk):
            for a in range(o+1):
                for b in range(o+1-a):
                    c=o-a-b
                    rows.append([ (m.derivative(X0,a) if a else m).derivative(X1,b).derivative(X2,c)(*P) if True else 0 for m in mons])
    if not rows: return len(mons)
    return len(mons)-matrix(QQ,rows).rank()
# branch divisors: (H coeff, E coeffs, inertia vector in F2^6)
e=lambda i: vector(GF(2),[1 if j==i else 0 for j in range(6)])
s0=vector(GF(2),[1]*6)
D=[(1,[1,0,0],e(0)),(1,[1,0,0],e(1)),(1,[0,1,0],e(2)),(1,[0,1,0],e(3)),(1,[0,0,1],e(4)),(1,[0,0,1],e(5)),(1,[1,1,1],s0),
   (0,[-1,0,0],e(0)+e(1)+s0),(0,[0,-1,0],e(2)+e(3)+s0),(0,[0,0,-1],e(4)+e(5)+s0)]
# divisor aH - sum b_k E_k stored as (a,[b1,b2,b3]); exceptional E_k itself is (0,[-1 at k])
K=(-3,[-1,-1,-1])
def dot(A,B): return A[0]*B[0]-sum(x*y for x,y in zip(A[1],B[1]))
q=0; pg=0; chi=0; bad=0
for c in itertools.product([0,1],repeat=6):
    cv=vector(GF(2),c)
    a=0; b=[0,0,0]
    for (ha,eb,sig) in D:
        if cv*sig==1: a+=ha; b=[x+y for x,y in zip(b,eb)]
    if a%2 or any(x%2 for x in b): bad+=1; continue
    L=(a//2,[x//2 for x in b])
    KL=(K[0]+L[0],[x+y for x,y in zip(K[1],L[1])])
    hKL=h0(KL[0],KL[1])
    chim=1+(dot(L,L)+dot(L,K))/2
    chi+=chim; pg+=hKL
    if any(c): q+= hKL-chim   # h^1(-L)=h^2(-L)-chi(-L) since h^0(-L)=0
print("bad chars",bad,"chi(O_S)",chi,"p_g",pg,"q",q,"check 1-q+pg",1-q+pg)
