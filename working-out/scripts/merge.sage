import pickle,glob
from collections import Counter
allc={}
for fn in sorted(glob.glob("conics_*.pkl")):
    for br,co,rat in pickle.load(open(fn,"rb")):
        cq=[QQbar(sage_eval(x,locals={})) if False else x for x in co]
        allc.setdefault(tuple(co),(br,rat))
print("records",len(allc))
# dedupe projectively: normalise by first nonzero (strings already normalised by chart => same chart gives same string)
cnt=Counter((v[0],v[1]) for v in allc.values())
for k,n in sorted(cnt.items(),key=lambda z:(z[0][0][2] if z[0][0] else 999)): print(k,n)
low=[(co,v) for co,v in allc.items() if v[0] and v[0][2]<=1]
print("LOW GENUS:",len(low))
for co,v in low: print(co,v)
