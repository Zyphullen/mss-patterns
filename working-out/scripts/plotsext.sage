import itertools, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
DQ,F6=load('D23Q.sobj'); P=F6.parent(); Y1,Y2,W=P.gens()
forms=[Y1,-Y1,Y2,-Y2,Y1+Y2,-Y1-Y2]; fs=set(forms); syms=[]
for a,b,c,d in itertools.product([-1,0,1],repeat=4):
    if a*d-b*c and set(f.subs({Y1:a*Y1+b*Y2,Y2:c*Y1+d*Y2}) for f in forms)==fs: syms.append((a,b,c,d))
Gs={}
for a,b,c,d in syms:
    G=F6.subs({Y1:a*Y1+b*Y2,Y2:c*Y1+d*Y2}); Gs[G/G.lc()]=1
fig,ax=plt.subplots(figsize=(7,7),facecolor='#111'); ax.set_facecolor('#111')
xs=np.linspace(-2.2,2.2,900); X,Yg=np.meshgrid(xs,xs)
cols=['#ff7043','#ffca28','#66bb6a','#29b6f6','#ab47bc','#ec407a']
for G,col in zip(Gs,cols):
    cd=[(float(c),e[0],e[1],e[2]) for e,c in G.dict().items()]
    Z=sum(c*X**i*Yg**j for c,i,j,k in cd)
    ax.contour(X,Yg,Z,[0],colors=[col],linewidths=1.6)
hexv=[(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1),(1,0)]
ax.plot(*zip(*hexv),color='#bbb',lw=1)
for l in [((-2.2,0),(2.2,0)),((0,-2.2),(0,2.2)),((-2.2,2.2),(2.2,-2.2))]: ax.plot(*zip(*l),color='#555',lw=0.8,ls='--')
tp=[(0,-24/25),(24/25,0),(-24/25,0),(0,24/25),(24/25,-24/25),(-24/25,24/25)]
ax.scatter(*zip(*tp),color='white',s=40,zorder=5)
ax.set_xlim(-2.2,2.2); ax.set_ylim(-2.2,2.2); ax.set_aspect('equal'); ax.axis('off')
ax.set_title('The 6 new rational sextics: genus 5 on the hourglass surface\nrational points found: only the trivial ones (white); any other is astronomically large',color='white',fontsize=11)
plt.tight_layout(); plt.savefig('../visuals/hourglass-sextics.png',dpi=110,facecolor='#111')
