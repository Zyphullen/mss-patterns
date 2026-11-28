DQ,F6=load('D23Q.sobj')
s=singular
s.lib('paraplanecurves.lib')
r=s.ring(0,'(Y1,Y2,W)','dp')
s.eval('poly f=%s;'%str(F6))
s.eval('def RP=paraPlaneCurve(f); setring RP;')
s.eval('short=0;'); out=s.eval('PARA;')
print(out)
open('paraD.txt','w').write(out)
