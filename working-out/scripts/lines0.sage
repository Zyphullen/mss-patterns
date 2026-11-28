R.<s,t>=QQ[]
# E0: Y1^2+Y1Y2+Y2^2 = 3/4 W^2, point P0=(1,-1/2,1); lines through P0 with slope s/t
P2.<Y1,Y2,W>=QQ[]
F=Y1^2+Y1*Y2+Y2^2-3/4*W^2
# param: (Y1,Y2,W) = P0*k + (t, s, 0)*? use standard: points P0 + lam*(a,b,0)
lam=var('lam')
a,b=s,t
G=F(1+lam*a,-1/2+lam*b,1)
G=SR(G).expand()
sol=[x for x in solve(G==0,lam) if x.rhs()!=0][0].rhs()
Yp=[SR(1)+sol*a,SR(-1/2)+sol*b,SR(1)]
den=lcm([SR(y).denominator() for y in Yp])
Yp=[R((y*den).simplify_full()) for y in Yp]
print(Yp, F(*Yp))
LIN=[lambda y:y[2]-y[0],lambda y:y[2]+y[0],lambda y:y[2]-y[1],lambda y:y[2]+y[1],lambda y:y[2]-y[0]-y[1],lambda y:y[2]+y[0]+y[1]]
for L in LIN: print(L(Yp).factor())
