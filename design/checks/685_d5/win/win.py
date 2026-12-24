import numpy as np, scipy.linalg as sl
from numpy.polynomial.legendre import leggauss
def pts(n,L):  # Gauss on [0,1]^2 split in 4x4 ; mapped by L
    g,w=leggauss(n); g=(g+1)/2; q=np.concatenate([(k+g)/4 for k in range(4)]); W=np.tile(w/8,4)
    A,B=np.meshgrid(q,q,indexing='ij'); return (np.stack([A.ravel(),B.ravel()],1)@L), np.outer(W,W).ravel()*abs(np.linalg.det(L))
I=np.array([(i,j) for i in range(-4,6) for j in range(-4,6)])
SQ=np.eye(2); TR=np.array([[1,0],[.5,3**.5/2]])
def radial(R,kind='b'):
    def f(X,L):
        d=X[:,None]-(I@L)[None]; r2=(d**2).sum(2)
        if kind=='b': s=np.clip(1-r2/R**2,0,None); e=s**4; de=(-8*s**3/R**2)[...,None]*d
        else: e=np.exp(-R*r2)*(r2<9); de=-2*R*e[...,None]*d
        S=e.sum(1); assert S.min()>1e-6; dS=de.sum(1)
        return e/S[:,None], de/S[:,None,None]-e[...,None]*dS[:,None]/S[:,None,None]**2
    return f
def prod(hat,R=1.25):
    def one(t):
        if hat: return np.clip(1-abs(t),0,None), -np.sign(t)*(abs(t)<1)
        J=np.arange(-6,7); s=lambda u:np.clip(1-(u/R)**2,0,None); e=s(t)**4; de=-8*t/R**2*s(t)**3
        # normalise with all integer shifts
        fr=t-np.floor(t); E=sum(s(fr+j)**4 for j in J); D=sum(-8*(fr+j)/R**2*s(fr+j)**3 for j in J)
        return e/E, de/E-e*D/E**2
    def f(X,L):
        d=X[:,None]-(I@L)[None]; a,da=one(d[...,0]); b,db=one(d[...,1]); return a*b, np.stack([da*b,a*db],2)
    return f
def kap(f,L,nt,nq):
    X,W=pts(nq,L); p,dp=f(X,L); assert abs(p.sum(1)-1).max()<1e-12 and abs(dp.sum(1)).max()<1e-9
    K=2*np.pi*np.linalg.inv(L).T; best=(9,0); mx=0
    th=[(a/nt,b/nt) for a in range(-nt//2,nt//2+1) for b in range(0,nt//2+1) if (a,b)!=(0,0)]
    th+=[(s*np.cos(t),s*np.sin(t)) for s in (1e-2,1e-3) for t in np.arange(0,np.pi,np.pi/16)]
    for t in th:
        ph=np.exp(2j*np.pi*(I @ np.array(t))); g=np.einsum('qad,a->qd',dp,ph)
        G=np.einsum('qi,qj,q->ij',g.conj(),g,W); s=np.trace(G).real
        e=sl.eigvalsh(G)/s; mx=max(mx,e[-1])
        if e[0]<best[0]: best=(e[0],t)
    return best,mx
if __name__=='__main__':
    for nm,f,L in [('T prod',prod(0),SQ),('T2 hat',prod(1),SQ),('T3 gauss2',radial(2.,'g'),SQ)]+[('sq R%.2f'%R,radial(R),SQ) for R in (1.,1.25,1.5)]+[('tri R%.2f'%R,radial(R),TR) for R in (.9,1.1,1.4)]:
        r=[kap(f,L,n,q) for n,q in ((16,3),(32,3),(16,6))]
        print(nm,' '.join('%.4e'%x[0][0] for x in r),'theta',np.round(r[0][0][1],4),'max %.4f'%max(x[1] for x in r),flush=True)
