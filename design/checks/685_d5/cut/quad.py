# 4 corners, sides V,V,V,H : left kink. eps=slope scale. region max(0,2e(y-.5))<x<e(1+3(1-y)), 0<y<1
import numpy as np
g,w=np.polynomial.legendre.leggauss(24);g=(g+1)/2;w=w/2
S,T=np.meshgrid(g,g,indexing='ij');W=np.outer(w,w)
for e in(1e-2,1e-4):
    ex=e*(1+1.5)-e*.25
    # as written: L=0,R; B=0, T: y=.5+x/(2e)
    x=e*S;y=T*.5
    for _ in range(400): x=S*e*(4-3*y)*.5+.5*x; y=T*(.5+x/(2*e))*.5+.5*y
    a=-3*e*S;b=T/(2*e);J=e*(4-3*y)*(.5+x/(2*e))/(1-a*b)
    # horizontal cut at the kink
    A1=np.sum(w*.5*e*(4-3*.5*g));yy=.5+.5*g;A2=np.sum(w*.5*(e*(4-3*yy)-2*e*(yy-.5)))
    print(e,'exact/e',ex/e,'as is: area/e',(W*J).sum()/e,'supa*supb',3*e*1/(2*e),'| cut: area/e',(A1+A2)/e,'supa*supb 0')
