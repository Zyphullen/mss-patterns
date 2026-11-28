pt=load('tcpar.sobj'); R=pt[0].parent(); u,v=R.gens()
x0,x3,x4,x5=pt
L=[x0^2,x4^2+x5^2-x0^2,x4^2+x5^2-x3^2,x3^2,x4^2,x5^2]
W=(x4^2+x5^2)/2
Y1=W-L[0]; Y2=L[3]-W
# check these are genuinely the Lj
assert L[1]==W+Y1 and L[2]==W-Y2 and L[4]==W-Y1-Y2 and L[5]==W+Y1+Y2
for nm,F in [("L2",L[1]),("L3",L[2]),("W",W)]: print(nm,F.factor())
# reduce
F=L[1]*L[2]*W*2
fl=[g for g,e in F.factor() if e%2]
G=prod(fl); red,M=G.reduced_form(return_conjugation=True)
print("M",M)
sub=lambda p:p(M[0,0]*u+M[0,1]*v,M[1,0]*u+M[1,1]*v)
L2r,L3r,Wr=[sub(p) for p in (L[1],L[2],W)]
for nm,F in [("L2",L2r),("L3",L3r),("W",Wr)]: print("reduced",nm,F.factor())
save((L2r,L3r,Wr,[sub(p) for p in pt]),'hgD.sobj')
