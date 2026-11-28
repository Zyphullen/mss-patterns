surv,known,H,GL,names=load('surv.sobj')
ip=lambda a,b:a*GL*b
ell=[k for k in known if ip(k,k)==0]
Wc=[k for i,k in enumerate(known) if names[i].startswith("(0, 0, 1)")]
print("W conics",len(Wc),[ip(k,H) for k in Wc], "sum=2H:", sum(Wc)==2*H)
from collections import Counter
c=Counter(); keep=[]
for e,dd,w in surv:
    if any(ip(w,E)<0 for E in ell): c['neg with elliptic']+=1; continue
    odd=sum(1 for k in Wc if ip(w,k)%2); prof=tuple(sorted(ip(w,k) for k in Wc))
    c[('odd',odd,prof)]+=1; keep.append((w,odd,prof))
for k in sorted(c, key=str): print(k,c[k])
# also D^2=2, deg 4 : H/2 in lattice?
print("H/2 integral in L'?", all(x%2==0 for x in H))
save(keep,'keep.sobj')
