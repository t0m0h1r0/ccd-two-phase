import numpy as np
src=open('../r9/fh.py').read();exec(src.split('def kex')[0].split('def ell')[0]);J=lambda v:np.c_[v[:,1],-v[:,0]]
rng=np.random.default_rng(3)
for N in(24,48):
    B0,B1=B(N,0),B(N,1);mu=B(N,0,.5);W=np.tile(ws,N);dm=(mu-np.roll(mu,-1,1))
    I=np.array([[nd((i-j+N//2)%N-N//2)[0] if abs((i-j+N//2)%N-N//2)<3 else 0 for j in range(N)] for i in range(N)])
    s=np.arange(N)/N;t=2*np.pi*s+.3*np.sin(2*np.pi*s);c0=solve(I,np.c_[np.cos(t),np.sin(t)])
    cu=solve(I,np.c_[np.cos(2*np.pi*s),np.sin(2*np.pi*s)]);H=2*np.pi/N;tau=.5*H*H
    def K(cP,v,one=False,cw=None):
        Xp=B1@cP;n=J(Xp);Xw=B1@(cP if cw is None else cw)
        A=np.vstack([np.hstack([(B0*(W*n[:,i])[:,None]).T@B0 for i in(0,1)]),np.hstack([(W*Xp[:,i])@B0 for i in(0,1)])[None],
          np.hstack([(dm*(W*Xw[:,i])[:,None]).T@B1 for i in(0,1)])[:-1]])
        f=norm(n,axis=1) if one else (v*n).sum(1);g=0 if one else W@(v*Xp).sum(1)
        return solve(A,np.r_[B0.T@(W*f),g,np.zeros(N-1)]).reshape(2,N).T
    ar=lambda a,b:.5*W@((B0@a)[:,0]*(B1@b)[:,1]-(B0@a)[:,1]*(B1@b)[:,0])
    qf=lambda a,b:dm.T@(W*((B1@a)*(B1@b)).sum(1))      # 2 形式（G=½qf(c,c)）
    sg=(np.arange(N)[:,None]+gs).ravel()/N*2*np.pi
    P=[(rng.normal(size=4),rng.normal(size=4)) for _ in(0,1)]
    def fld(q):
        a,b=q;return np.c_[a[0]*np.cos(2*sg)+a[1]*np.sin(3*sg)+.3*a[2]*np.cos(N/3*sg),b[0]*np.cos(2*sg)+b[1]*np.sin(sg)+.3*b[2]*np.cos(N/3*sg)]
    def step(e,cw=None):
        ym,yn=e*fld(P[0]),e*fld(P[1]);cP=c0+tau/2*K(c0,yn,cw=cw);w=tau*K(cP,ym,cw=cw);d=K(cP,None,True,cw=cw)
        a2=ar(d,d);a1=ar(c0+w,d)+ar(d,c0+w);a0=ar(c0+w,c0+w)-ar(c0,c0);D=a1*a1-4*a2*a0;lam=-2*a0/(a1+np.sign(a1)*np.sqrt(D))
        dc=w+lam*d;c1=c0+dc;dG=.5*(qf(c1,c1)-qf(c0,c0));cb=c0+dc/2
        m1=qf(cb-cP,dc);m2=lam*qf(cP,d);return dG[:-1],m1[:-1],m2[:-1],lam
    e=.2;g,m1,m2,l=step(e);h=step(e/2);k=step(e,cu)[0];k2=step(e/2,cu)[0]
    print(N,"id",abs(g-m1-m2).max()/abs(g).max(),"half",norm(h[0])/norm(g),"lam part",norm(m2)/norm(m1),"ctrl",norm(k2)/norm(k),"max",abs(g).max(),"lam",l)
