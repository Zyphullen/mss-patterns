import itertools
DQ,F6=load('D23Q.sobj')
P=F6.parent(); Y1,Y2,W=P.gens()
forms=[Y1,-Y1,Y2,-Y2,Y1+Y2,-Y1-Y2]
fs=set(forms)
syms=[]
for a,b,c,d in itertools.product([-1,0,1],repeat=4):
    if a*d-b*c==0: continue
    img=lambda F: F.subs({Y1:a*Y1+b*Y2,Y2:c*Y1+d*Y2})
    if set(img(f) for f in forms)==fs: syms.append((a,b,c,d))
print("hexagon symmetries:",len(syms))
LJ=[W-Y1,W+Y1,W-Y2,W+Y2,W-Y1-Y2,W+Y1+Y2]
sext={}
for (a,b,c,d) in syms:
    G=F6.subs({Y1:a*Y1+b*Y2,Y2:c*Y1+d*Y2}); G=G/G.lc()
    # which pair of lines is special: the transformed pair
    # original special pair L2=W+Y1, L3=W-Y2 ; preimage under substitution
    inv=matrix(QQ,[[a,b],[c,d]]).inverse()
    sp=[]
    for k in (1,2):
        Lt=LJ[k].subs({Y1:a*Y1+b*Y2,Y2:c*Y1+d*Y2})
        sp.append(LJ.index(Lt)+1)
    sext.setdefault(G,set()).add(tuple(sorted(sp)))
print("distinct sextics:",len(sext))
for G,pairs in sext.items(): print("special pair(s) L:",pairs)
# trivial points images

# trivial points (0,-24/25),(24/25,0) images
pts=[(0,-24/25),(24/25,0)]
for G in sext:
    imgs=set()
    for (a,b,c,d) in syms:
        Gs=F6.subs({Y1:a*Y1+b*Y2,Y2:c*Y1+d*Y2}); Gs=Gs/Gs.lc()
        if Gs!=G: continue
        Mi=matrix(QQ,[[a,b],[c,d]]).inverse()
        for p in pts: q=Mi*vector(QQ,p); assert G(q[0],q[1],1)==0; imgs.add(tuple(q))
    print("sextic",sext[G],"rational trivial points:",imgs)
