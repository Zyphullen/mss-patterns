GL,Hc,Bs,piv,names,C=load('lat.sobj')
GL=GL.change_ring(ZZ)
print("even:",all(GL[i,i]%2==0 for i in range(20)))
Gi=GL.inverse()
D,U,V=GL.smith_form()
print("elementary divisors",[D[i,i] for i in range(20) if D[i,i]!=1])
# discriminant group generators: columns of Gi corresponding
L=IntegralLattice(GL)
q=L.discriminant_group()
print(q); print("q gram (mod 2Z):",q.gram_matrix_quadratic())
# isotropic elements
iso=[g for g in q if g!=0 and g.q()==0]
print("nonzero isotropic elements:",len(iso), [g.order() for g in iso])
