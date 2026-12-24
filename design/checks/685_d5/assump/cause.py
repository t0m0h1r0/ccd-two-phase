import numpy as np
rng=np.random.default_rng(5); T=2*np.pi
def run(fit=True,uni=False):
    n1,n2=rng.integers(4,12,2); q=4
    A=np.sort(rng.random(n1)); B=np.sort(rng.random(n2))
    k=np.arange(1,5); a=rng.normal(size=(2,4)); b=rng.normal(size=(2,4)); U=rng.normal(size=2)
    f=(lambda x: np.outer(U,np.ones_like(x))) if uni else (lambda x: U[:,None]+a @ np.cos(T*np.outer(k,x))+b @ np.sin(T*np.outer(k,x)))
    F=lambda x: U*x if uni else U*x+(a*np.sin(T*k*x)/(T*k)).sum(1)-(b*np.cos(T*k*x)/(T*k)).sum(1)
    def tiles(C):
        r=[]
        for i in range(len(C)):
            l=C[i]; u=C[(i+1)%len(C)]+(i==len(C)-1); x=l+(u-l)*rng.random(q); m=rng.random(q)+.1; m*=(u-l)/m.sum()
            if not fit: m*=1+.1*rng.normal()
            r.append((l,u,x,m))
        return r
    O,N=tiles(A),tiles(B)
    def ov(p,r):
        L=0;I=np.zeros(2)
        for s in(-1,0,1):
            lo=max(p[0]+s,r[0]);hi=min(p[1]+s,r[1])
            if hi>lo: L+=hi-lo; I+=F(hi)-F(lo)
        return L,I
    # 重なりごとの積分を両側で共通に使う
    L=np.zeros((n1,n2)); I=np.zeros((n1,n2,2))
    for i in range(n1):
        for j in range(n2): L[i,j],I[i,j]=ov(O[i],N[j])
    so=L.sum(1); sn=L.sum(0)
    do=np.array([f(t[2])@t[3] for t in O])-I.sum(1); dn=np.array([f(t[2])@t[3] for t in N])-I.sum(0)
    c=(L.T@(do/so[:,None]))/sn[:,None]-dn/sn[:,None]
    x=np.concatenate([t[2] for t in N]); m=np.concatenate([t[3] for t in N]); lab=np.repeat(np.arange(n2),q)
    z=f(x).T; w=z+c[lab]
    new=np.array([(m[lab==j,None]*w[lab==j]).sum(0) for j in range(n2)])
    old=I.sum(0)+L.T@(do/so[:,None])
    r1=abs(new-old).max()
    M=len(x); G=rng.normal(size=(2*M,3)); G=np.c_[G,np.tile([1,0],M),np.tile([0,1],M)]
    W=np.repeat(m,2); Q,_=np.linalg.qr(np.sqrt(W)[:,None]*G); v=np.sqrt(W)*w.ravel(); yp=(Q@(Q.T@v)/np.sqrt(W)).reshape(-1,2)
    nr=lambda u:(m[:,None]*u*u).sum()
    zo=sum((t[3]*(f(t[2])**2).sum(0)).sum() for t in O)
    dE=.5*nr(yp)-.5*zo
    zb=np.array([(m[lab==j,None]*z[lab==j]).sum(0)/sn[j] for j in range(n2)]); V=L@zb/so[:,None]
    # δ(|z-s|²): 積分は旧新で共通に打ち消すので、|z|² の積分 J を重なりごとに置く（任意の共通の数でよい）
    J=rng.normal(size=(n1,n2))
    def d(ts,Is,Js,ss,s): return sum((t[3]*((f(t[2])-s[i][:,None])**2).sum(0)).sum()-(Js[i]-2*s[i]@Is[i]+s[i]@s[i]*ss[i]) for i,t in enumerate(ts))
    e=-.5*d(O,I.sum(1),J.sum(1),so,V)+.5*d(N,I.sum(0),J.sum(0),sn,zb)-.5*nr(w-yp)
    mo=abs((m[:,None]*yp).sum(0)-sum(f(t[2])@t[3] for t in O)).max()
    return r1,abs(dE-e-.5*nr(c[lab])),abs(dE-e),mo,abs(c).max(),abs(yp-U).max(),abs(c*sn[:,None]).max(),sn.min()
R=np.array([run() for _ in range(300)]); u=np.array([run(uni=True) for _ in range(300)]); X=np.array([run(False,True) for _ in range(300)])
i=u[:,4].argmax(); print("max c",u[i,4],"smallest new tile there",u[i,7],"max |K|c over all",u[:,6].max()); s=u[:,7]>1e-3; print("tiles>1e-3: n",s.sum(),"max c",u[s,4].max())
