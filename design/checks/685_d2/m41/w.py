import numpy as np
from numpy.polynomial import legendre as Lg, polynomial as Po
for W in(2.,3.,4.):
    chi=Po.polypow([1,0,-1/W**2],3);dc=Po.polyder(chi);mx=max(abs(Po.polyval(np.linspace(0,W,9999),dc)))
    r=[]
    for n in(8,12,16,24):
        g,w=Lg.leggauss(n);G,V=Lg.leggauss(20);e=0
        for a in np.linspace(0,1,2001)[1:-1]:   # band end at x=a, inside x<a: d=W-(a-x)
            f=lambda x:np.where(x<a,Po.polyval(W-(a-x),dc),0.)
            for k in range(6):
                q=lambda x:Lg.legval(2*x-1,np.eye(6)[k])
                x=(g+1)/2;X=(G+1)/2*a
                e=max(e,abs((w/2)@(f(x)*q(x))-(V/2*a)@(f(X)*q(X))))
        r.append(e/mx)
    print(W,['%.1e'%v for v in r],'ratio 12->24 %.1f'%(r[1]/r[3]))
