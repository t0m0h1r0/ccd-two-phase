import numpy as np
R=.25;V=np.array([1.,1.])
for N in (24,48,96):
    h=1/N;tau=h*h/2;w=10*h**4;nn=np.array([1.,-1.])/2**.5
    c0=np.array([.0,.0])-R*nn            # 接点は原点（格子の角）から出て V に沿う
    Tb=.5*h**.5;t=np.arange(0,4*Tb,tau);X=t[:,None]*V   # 接点の場所
    c=c0+X;bad=np.zeros(len(t),bool);best=0
    M=int(4*Tb*N)+4;g=np.arange(-4,M)
    for i in g:
        for j in range(i-4,i+5):
            p=np.array([i,j])*h;d=np.hypot(p[0]-c[:,0],p[1]-c[:,1])-R
            near=np.hypot(p[0]-X[:,0],p[1]-X[:,1])<=2*h
            if not near.any():continue
            b=abs(d)<=w;run=np.diff(np.flatnonzero(np.diff(np.r_[0,b.astype(int),0])))[::2]
            if len(run):best=max(best,run.max())
            s=np.r_[False,(d[1:]>0)!=(d[:-1]>0)];bad|=(b|s)&near
    n=int(Tb/tau);cs=np.r_[0,np.cumsum(bad)];f=(cs[n:]-cs[:-n]).max()/n
    r=np.diff(np.flatnonzero(np.diff(np.r_[0,bad.astype(int),0])))[::2].max()
    print(N,'1 つの角の続く歩',best,'場所の続く歩',r,'割合/h',f/h)
rng=np.random.default_rng(0);m=0
def pr(k,n=14):
    q,_=np.linalg.qr(rng.normal(size=(n,k)));return q @ q.T
for _ in range(400):
    n=14;Pm=pr(6);P=pr(7);yn,cn,cm,c1,d,f,g,f1=rng.normal(size=(8,n)) # g=I_{W_n}B xi_{n+1}, f1=phi_{n+1}
    cm=Pm @ cm;ym=Pm @ rng.normal(size=n);u=yn-cn;e=ym-cm;y1=P @ (2*ym-yn);u1=y1-c1;x=2*e-u;r=2*cm-cn-c1;G=c1-P @ c1
    z=(x+r)-P @ (x+r);L=(u1+d) @ f1-u @ f
    Rr=2*(e-Pm @ u) @ f-2*(u-Pm @ u) @ f+r @ f-z @ f-G @ f+u1 @ (g-f)+(u1+d) @ (f1-g)+d @ g
    m=max(m,abs(L-Rr)/(1+abs(L)))
print('交差項',m)
