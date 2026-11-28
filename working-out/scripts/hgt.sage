E=EllipticCurve(QQ,[0,28,0,-252,1296]); P=E(18,108)
h=P.height(); print("canonical height P",h, " n=6126118 -> height >=", (6126118^2*h).n(), " (log-height of X roughly this, i.e. X has about", (6126118^2*h/log(10.)).n(),"digits)")
print("check: (2P+T).x =",(2*P+E(-36,0))[0])
