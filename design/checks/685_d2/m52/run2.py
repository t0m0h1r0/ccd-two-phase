from base import *
def psi0(X): return np.sin(X[:,0]+.3)*np.sin(1.7*X[:,1])/1.7+.25*X[:,0]*X[:,1]**2
n=lambda x:np.abs(x).max()
def G(N,Y):
    c=C(N,Y);xq=c.P @ Y;x,y=xq.T
    v=np.stack([np.sin(x+.3)*np.cos(1.7*y)+.5*y*x,-(np.cos(x+.3)*np.sin(1.7*y)/1.7+.25*y*y)],1)
    z=c.K @ np.append(-(c.dP.T @ (c.W*psi0(xq))),c.W @ (v*c.Xp).sum(1)); zz=np.stack([c.P @ z[:N],c.P @ z[N:]],1)
    return ((v-zz)*c.nJ).sum(1)/c.sp,v
old=None
for N in(24,48,96,192):
    X=curve(N,'wavy');H=2*np.pi/N;D1,_=ccd(N,H);Xp=D1 @ X;l=np.hypot(*Xp.T)[:,None];t=Xp/l;nn=np.stack([t[:,1],-t[:,0]],1)
    g0,v=G(N,X);d=1e-6*H;r=[]
    for e in(nn,t):
        m=0
        for k in range(0,N,max(1,N//12)):
            Y=X.copy();Y[k]+=d*e[k];m=max(m,n(G(N,Y)[0]-g0)/(d/H*n(v)))
        r.append(m)
    print(N,'法線 %.3e 接線 %.3e'%tuple(r),'' if old is None else ' 傾き %.2f %.2f'%tuple(np.log2(a/b) for a,b in zip(old,r)));old=r
for N in(24,48,96):
    X=curve(N,'circle');th=2*np.pi*np.arange(N)/N;t=np.stack([-np.sin(th),np.cos(th)],1);e=1e-3
    A=lambda Y:(lambda c:.5*c.W @ ((c.P @ Y)*c.nJ).sum(1))(C(N,Y))
    print('面積',N,(A(X+e*np.cos(2*th)[:,None]*t)-A(X))/e**2/(np.pi/2))
