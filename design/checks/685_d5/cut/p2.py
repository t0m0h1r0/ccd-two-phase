import numpy as np
e=1e-3
def gl(n):g,w=np.polynomial.legendre.leggauss(n);return (g+1)/2,w/2
def go(n,k,dk,r,dr,arc,y0,s0=.3,s1=.6):
    g,w=gl(n);U,V=np.meshgrid(g,g,indexing='ij');W=np.outer(w,w);s=s0+U*(s1-s0)
    T,dT=((lambda x:.35+.8*x+x*x/12),(lambda x:.8+x/6)) if arc else ((lambda x:.9+0*x),(lambda x:0*x))
    f=lambda s,y:(1-s)*e*k(y)+s*(1+e*r(y))
    x=s*1.;y=V*.5
    for _ in range(80):x=f(s,y);y=V*T(x)
    a=e*((1-s)*dk(y)+s*dr(y));b=V*dT(x);J=(s1-s0)*(1+e*r(y)-e*k(y))*T(x)/(1-a*b)
    q=[(W*J).sum(),(W*J*y).sum()]
    # exact: integrate over s then y (split at y0): area = int ds int_0^{Y(s)} (R-L) dy ; outer split where Y(s)=y0
    def Y(s):
        z=.5
        for _ in range(80):z=T(f(s,z))
        return z
    c=[s0,s1]
    if Y(s0)<y0<Y(s1):
        p,m=s0,s1
        for _ in range(60):
            h=(p+m)/2
            if Y(h)<y0:p=h
            else:m=h
        c=[s0,p,s1]
    G,Q=gl(20);A=np.zeros(2)
    for p,m in zip(c[:-1],c[1:]):
        for gi,wi in zip(G,Q):
            t=Y(p+(m-p)*gi);cc=[0,min(y0,t),t]
            for lo,hi in zip(cc[:-1],cc[1:]):
                yy=lo+(hi-lo)*G;v=(1+e*r(yy)-e*k(yy))*(hi-lo)*Q*wi*(m-p);A+=[v.sum(),(v*yy).sum()]
    return max(abs(np.array(q)-A))/e
ns=(12,24,48,96);y0s=np.linspace(.3,.8,41);z=lambda y:0*y
for name,arc in(('arc',1),('flat',0)):
    print('smooth',name,'%.1e'%(e*go(24,np.sin,np.cos,np.cos,lambda y:-np.sin(y),arc,.5)))
    for lab,p in(('1: L cubic kink',3),('2: R C1 only',2)):
        o=[]
        for n in ns:
            m=0
            for y0 in y0s:
                K=lambda y:np.maximum(y-y0,0)**p;D=lambda y:p*np.maximum(y-y0,0)**(p-1)
                m=max(m,go(n,K,D,z,z,arc,y0) if p==3 else go(n,z,z,K,D,arc,y0))
            o.append(m)
        print(lab,name,' '.join('%.1e'%v for v in o),'slope %.2f'%np.polyfit(np.log(ns),np.log(o),1)[0])
