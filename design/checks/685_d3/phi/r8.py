import io,contextlib,numpy as np, del32 as D
_B5=D.B5; al=-1/60
D.B5=lambda N:(lambda s,d=0,e=_B5(N): e(s,d)-al*e(s,d+2))
def curve(o):
    s=np.arange(o.N)*1.; tt=np.linspace(0,2*np.pi,20001); m=(tt[1:]+tt[:-1])/2; l=np.concatenate([[0],np.cumsum(np.hypot(np.sin(m),1.3*np.cos(m))*np.diff(tt))]); th=np.interp(s/o.N*l[-1],l,tt)
    return np.linalg.lstsq(o.ev(s),np.stack([np.cos(th),1.3*np.sin(th)],1),rcond=None)[0]
for N in (48,96):
    o=D.Cv(N); C=curve(o); s=np.arange(N)*1.; Tn=o.ev(s,1)@C; nn=np.stack([Tn[:,1],-Tn[:,0]],1)/np.hypot(*Tn.T)[:,None]; T=o.B1@C; J=np.hypot(*T.T); n=np.stack([T[:,1],-T[:,0]],1)/J[:,None]
def img(o,q,C0,v,tau):
    X0=o.ev(q)@C0; X1=X0+tau*v(X0)
    for _ in range(80):
        Y=X0+tau*v((X0+X1)/2); s=abs(Y-X1).max(); X1=Y
        if s<1e-15: break
    return X1
def gap(o,C0,C1,v,tau):
    P=o.B0@C1; T=o.B1@C1; J=np.hypot(*T.T); nn=np.stack([T[:,1],-T[:,0]],1)/J[:,None]; q=o.s.copy()
    for _ in range(25):
        X=img(o,q,C0,v,tau); e=1e-5; dX=(img(o,q+e,C0,v,tau)-img(o,q-e,C0,v,tau))/(2*e); dq=((X-P)*T).sum(1)/(dX*T).sum(1); q=q-dq
        if abs(dq).max()<1e-13: break
    return ((img(o,q,C0,v,tau)-P)*nn).sum(1),J
def cand(o,C0,vs,ws,tau,shift=None):
    vb=lambda X:sum(w*v(X) for w,v in zip(ws,vs))
    Cp=C0+tau/2*o.K(C0,vb,o.H)
    if shift is not None: Cp=Cp+shift
    C1=C0+tau*o.K(Cp,vb,o.H)
    for it in range(12):
        g=0
        for w,v in zip(ws,vs): gg,J=gap(o,C0,C1,v,tau); g=g+w*gg
        A,_,_=o.mat(C1,o.H); r=np.concatenate([(o.H*o.w)@(g*J),np.zeros(o.N+1)]); dl=np.linalg.lstsq(A,r,rcond=None)[0].reshape(2,-1).T; C1=C1+dl
        if abs(dl).max()<1e-14: break
    return C1,abs(r).max()
def geo(o,C,B0,B1): X=B0@C; T=B1@C; J=np.hypot(*T.T); t=T/J[:,None]; return X,t,np.stack([t[:,1],-t[:,0]],1),J
def MR(o,C0,C1,vs,ws,tau):
    Cb=(C0+C1)/2; d=C1-C0
    def e(v,sh):
        B0,B1=(o.B0,o.B1) if sh==0 else (o.ev(o.s+sh),o.ev(o.s+sh,1)); X,t,n,J=geo(o,Cb,B0,B1); r=tau*v(X)-B0@d; return (r*n).sum(1),(r*t).sum(1),J
    M=0;R=0;L=0
    for w,v in zip(ws,vs):
        e0,ta,J=e(v,0); de=(e(v,1e-5)[0]-e(v,-1e-5)[0])/2e-5/J; M=M+w*e0; R=R+w*ta/2*de; L=L+w*e0**2
    G=(o.H*(o.w*J))@o.B0; Pi=lambda f:np.linalg.solve(G,(o.H*(o.w*J))@f); return Pi(M),Pi(R),J,L
def dn(o,c,J): return np.sqrt(o.w@((o.B1@c)**2/J))
for N in (24,48,96):
    o=D.Cv(N); C=curve(o); h=7.25/N/2.4; tau=.02*(24/N)**2; ws=(.3,.7)
    cst=lambda X:np.tile([.3,-.7],(len(X),1)); C1,rs=cand(o,C,(cst,cst),ws,tau); m=MR(o,C,C1,(cst,cst),ws,tau); print('Q0',N,'%.1e %.1e'%(abs(m[0]).max(),rs))
    C1s,rs=cand(o,C,(D.v0,D.v0),ws,tau); M0,R0,J,_=MR(o,C,C1s,(D.v0,D.v0),ws,tau); print('  smooth M/tau^3 %.3f'%(dn(o,M0,J)/tau**3))
    for eps in (.3,1e-3):
        a,b=D.wave(h,.3,.2),D.wave(h,1.1,1.); vs=(lambda X:D.v0(X)+eps*a(X),lambda X:D.v0(X)+eps*b(X))
        C1,rs=cand(o,C,vs,ws,tau); M,R,J,L=MR(o,C,C1,vs,ws,tau); dM,dR=M-M0,R-R0; en=np.sqrt(o.w@(L*J))/tau
        print('Q1',N,eps,'res %.1e |M| %.3e |R| %.3e (M-R)/R %.3f'%(rs,dn(o,dM,J),dn(o,dR,J),dn(o,dM-dR,J)/dn(o,dR,J)),'Q2 %.4f'%(dn(o,dM,J)/(tau**2/h**2*en)),flush=True)
    s=np.arange(N)*1.; X,t,n,_=geo(o,C,o.ev(s),o.ev(s,1)); et=np.cos(2*np.pi*s/4+.4); sh=np.linalg.lstsq(o.ev(s),1e-4*et[:,None]*n,rcond=None)[0]
    p,_=cand(o,C,(D.v0,D.v0),ws,tau,sh); q,_=cand(o,C,(D.v0,D.v0),ws,tau,-sh); dc=(p-q)/2
    X,t,n,J=geo(o,C,o.B0,o.B1); dt=lambda c,u:np.sqrt(o.w@((((o.B1@c)*u).sum(1))**2/J))
    # a: 節点のすべり（滑らか）
    def af(sg):
        X,t,n,J=geo(o,C,o.ev(o.s+sg),o.ev(o.s+sg,1)); Kc=o.K(C,D.v0,o.H); a=((D.v0(X)-o.ev(o.s+sg)@Kc)*t).sum(1); return a*((o.ev(o.s+sg,1)@sh)*n).sum(1)/J
    da=(af(1e-4)-af(-1e-4))/2e-4/J; ref=tau*np.sqrt(o.w@(da**2*J)); print('Q3',N,'normal %.5f'%(dt(dc,n)/ref),'tangent/(tau d eta) %.3f'%(dt(dc,t)/(tau*dt(sh,n))),flush=True)
