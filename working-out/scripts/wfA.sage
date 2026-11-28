d=load('fam3.sobj')
print(type(d), (list(d.keys())[:5] if isinstance(d,dict) else len(d)))
k0=list(d.keys())[0] if isinstance(d,dict) else 0
print(d[k0] if isinstance(d,dict) else d[0])
