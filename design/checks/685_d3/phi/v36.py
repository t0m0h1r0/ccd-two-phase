import io,contextlib,numpy as np, del32 as D
_B5=D.B5; al=-1/60
D.B5=lambda N:(lambda s,d=0,e=_B5(N): e(s,d)-al*e(s,d+2))
def curve(o):
    s=np.arange(o.N)*1.; tt=np.linspace(0,2*np.pi,20001); m=(tt[1:]+tt[:-1])/2; l=np.concatenate([[0],np.cumsum(np.hypot(np.sin(m),1.3*np.cos(m))*np.diff(tt))]); th=np.interp(s/o.N*l[-1],l,tt)
    return np.linalg.lstsq(o.ev(s),np.stack([np.cos(th),1.3*np.sin(th)],1),rcond=None)[0]
for N in (48,96):
    o=D.Cv(N); C=curve(o); s=np.arange(N)*1.; Tn=o.ev(s,1)@C; nn=np.stack([Tn[:,1],-Tn[:,0]],1)/np.hypot(*Tn.T)[:,None]; T=o.B1@C; J=np.hypot(*T.T); n=np.stack([T[:,1],-T[:,0]],1)/J[:,None]
    k=round(N*2.7/2/np.pi); X=np.linalg.lstsq(o.ev(s),np.cos(2*np.pi*k*s/N+.4)[:,None]*nn,rcond=None)[0]; X/=D.nr(o,X,J)[1]
    st=lambda C0,t,**q:D.step(o,C0,D.v0,t,o.H,o.H,**q)[2]
    t0=.02*(24/N)**2; v=[D.nr(o,(st(C+1e-5*X,t)-st(C-1e-5*X,t))/2e-5,J)[1] for t in (4*t0,2*t0,t0,t0/2)]; print('V1',N,k,'%.2e'%v[2],np.round(np.array(v[:-1])/v[1:],2))
    sd=lambda c:np.sqrt((o.w*J)@((((o.B1@c)*n).sum(1)/J)**2)); h=7.25/N/2.4; w=D.wave(h,1.1,1.); V=w(o.B0@C); q=np.sqrt(o.w@((V**2).sum(1)*J))
    for t in (t0,t0/2):
        R=[]
        for e in (1e-4,-1e-4):
            Cp=C+t/2*o.K(C,lambda x:D.v0(x)+e/q*w(x),o.H); cd=o.K(Cp,D.v0,o.H); R.append((t*cd,st(C,t,exact=cd)))
        a=(R[0][0]-R[1][0])/2e-4; d=(R[0][1]-R[1][1])/2e-4; print('V2',N,'ĉ1 %.2e δ %.2e 和/δ %.4f'%(sd(a),sd(d),sd(a+d)/sd(d)))
