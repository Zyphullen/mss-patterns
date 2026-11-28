d=load('fam3.sobj')
for i,e in enumerate(d):
    lin=e[3]; rat=all(c in QQ for f in lin for c in f.coefficients())
    print(i, "rational" if rat else "K", lin, len(e[1]))
