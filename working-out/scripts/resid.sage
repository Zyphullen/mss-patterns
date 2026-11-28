curves,new,G=load('gram3.sobj')
GL,Hc,Bs,piv,names,C=load('lat.sobj'); GL=GL.change_ring(ZZ)
coords=[vector(ZZ,Bs.transpose().solve_right(c)) for c in C]
H=coords[-1]; known=coords[:-1]
orbits,grp=load('deck.sobj')
D=orbits[1][0]
print("D.H",D*GL*H,"D^2",D*GL*D)
for k in [2,3]:
    T=k*H-D
    sols=[]
    for attempt in range(6):
        p=MixedIntegerLinearProgram(maximization=False,solver="GLPK")
        v=p.new_variable(binary=True)
        for i in range(20): p.add_constraint(sum(v[j]*known[j][i] for j in range(len(known)))==T[i])
        for S in sols: p.add_constraint(sum(v[j] for j in S)<=len(S)-1)
        p.set_objective(sum(v[j] for j in range(len(known))))
        try: p.solve()
        except Exception as e: print(k,"no more",attempt); break
        S=[j for j in range(len(known)) if p.get_values(v[j])>0.5]; sols.append(S)
        print(k,"H-D =",[names[j] for j in S])
    save(sols,'resid%d.sobj'%k)
