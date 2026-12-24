import numpy as np, sys, del32 as D
_B5=D.B5
def setal(al):
    def B(N):
        e=_B5(N); return (lambda s,d=0: e(s,d)-al*e(s,d+2)) if al else e
    D.B5=B
def curve(o,b):
    s=np.arange(o.N)*1.; tt=np.linspace(0,2*np.pi,20001); m=(tt[1:]+tt[:-1])/2; l=np.concatenate([[0],np.cumsum(np.hypot(np.sin(m),b*np.cos(m))*np.diff(tt))]); th=np.interp(s/o.N*l[-1],l,tt)
    return np.linalg.lstsq(o.ev(s),np.stack([np.cos(th),b*np.sin(th)],1),rcond=None)[0],l[-1]/o.N
for nm,al in (('ccd',-1/60),('c4',0.)):
    setal(al)
    for b in (1.3,):
        for N in (24,48,96):
            o=D.Cv(N); C,h=curve(o,b); s=np.arange(N)*1.; c=np.array([.3,-.7])
            if N==24: print(nm,'T1',abs(o.K(C,lambda X:np.tile(c,(len(X),1)),o.H)-c).max(),'P1',D.step(o,C,D.v0,.01,o.H,o.H)[:2])
            T=o.ev(s,1)@C; n=np.stack([T[:,1],-T[:,0]],1)/np.hypot(*T.T)[:,None]
            def P(tau,eps=1e-5):
                a=D.step(o,C,D.v0,tau,o.H,o.H); R=[]
                for ph in (0.,.7,1.9):
                    k=round(N*2/(2*np.pi)); X=np.linalg.lstsq(o.ev(s),np.cos(2*np.pi*k*s/N+ph)[:,None]*n,rcond=None)[0]; J=np.hypot(*(o.B1@C).T); X/=D.nr(o,X,J)[1]
                    q=D.step(o,C+eps*X,D.v0,tau,o.H,o.H); R.append(D.nr(o,(q[2]-a[2])/eps,J))
                return np.sqrt((np.array(R)**2).mean(0))
            t0=.01*24/N; R=[P(t0*2),P(t0),P(t0/2)]; print(nm,'R1',N,'tau=ch',R[1],'ratio',np.round(R[0]/R[1],2),np.round(R[1]/R[2],2),'tau=ch2',P(.02*(24/N)**2),flush=True)
    for b in (1.3,3.):
        L=[]
        for N in (24,48,96,192):
            o=D.Cv(N); C,h=curve(o,b); A,T,n=o.mat(C,o.H); J=np.hypot(*T.T); G=np.linalg.pinv(A)[:,:N]*((o.H*o.w)@J)   # 平均 1 の右辺
            nn=n/J[:,None]; tt=T/J[:,None]; dn=nn[:,:1]*(o.B0@G[:N])+nn[:,1:]*(o.B0@G[N:]); dt=tt[:,:1]*(o.B0@G[:N])+tt[:,1:]*(o.B0@G[N:]); L.append((abs(dn).sum(1).max(),abs(dt).sum(1).max(),np.linalg.matrix_rank(A)-2*N))
        print(nm,'R2',b,np.round(L,3).tolist(),flush=True)
