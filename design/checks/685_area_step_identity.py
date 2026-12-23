import numpy as np
rng=np.random.default_rng(1); N=24
th=2*np.pi*np.arange(N)/N
c0=np.c_[(1+0.05*np.cos(3*th))*np.cos(th),(1+0.05*np.cos(3*th))*np.sin(th)]
def A(c): x,y=c[:,0],c[:,1]; return .5*np.sum(x*np.roll(y,-1)-y*np.roll(x,-1))
def gradA(c): x,y=c[:,0],c[:,1]; return .5*np.c_[np.roll(y,-1)-np.roll(y,1),np.roll(x,1)-np.roll(x,-1)]
def L(c): return np.linalg.norm(np.roll(c,-1,0)-c,axis=1).sum()
def gbar(c1):
    a0=np.roll(c0,-1,0)-c0; a=np.roll(c1,-1,0)-c1
    g=(a0+a)/(np.linalg.norm(a0,axis=1)+np.linalg.norm(a,axis=1))[:,None]
    return np.roll(g,1,0)-g
d=gradA(c0); 
def onarea(q):   # c1=c0+q+lam d
    al=A(c0+q)-A(c0); be=np.sum(gradA(c0+q)*d); ka=A(d)
    lam=-2*al/(be+np.sign(be)*np.sqrt(be*be-4*ka*al)); return c0+q+lam*d
for t in range(3):
    c1=onarea(0.05*rng.standard_normal(c0.shape)); c2=onarea(0.05*rng.standard_normal(c0.shape))
    p,pp=c1-c0,c2-c0; D=c1-c2
    n,n2=gradA((c0+c1)/2),gradA((c0+c2)/2); g,g2=gbar(c1),gbar(c2)
    mu=np.sum(g*d)/np.sum(n*d); mu2=np.sum(g2*d)/np.sum(n2*d)
    proj=lambda n,v: v-d*np.sum(n*v)/np.sum(n*d)
    lhs=.5*(np.sum(g*proj(n,D))-np.sum(g2*proj(n2,D)))
    J=lambda v: gradA(v)   # J v
    rhs=.5*np.sum((g-g2)*D)+.25*np.sum(D*J(-(mu+mu2)/2*D+(mu-mu2)*(p+pp)/2))
    print(abs(A(c1)-A(c0)),abs(np.sum(n*p)),lhs,rhs,np.sum((g-g2)*D)>=0, "L secant",abs(np.sum(g*p)-(L(c1)-L(c0))))
