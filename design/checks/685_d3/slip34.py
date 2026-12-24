import numpy as np, del32 as D
_B5=D.B5
def setal(al): D.B5=(lambda N:(lambda s,d=0,e=_B5(N): e(s,d)-al*e(s,d+2))) if al else _B5
rot=lambda X:np.stack([-.8*X[:,1]+.3,.8*X[:,0]-.2],1)
def curve(o):
    s=np.arange(o.N)*1.; tt=np.linspace(0,2*np.pi,20001); m=(tt[1:]+tt[:-1])/2; l=np.concatenate([[0],np.cumsum(np.hypot(np.sin(m),1.3*np.cos(m))*np.diff(tt))]); th=np.interp(s/o.N*l[-1],l,tt)
    return np.linalg.lstsq(o.ev(s),np.stack([np.cos(th),1.3*np.sin(th)],1),rcond=None)[0]
def gn(v,X,n,e=1e-5): return ((v(X+e*n)-v(X-e*n))/(2*e)*n).sum(1)
for nm,al in (('ccd',-1/60),('c4',0.)):
    setal(al)
    for N in (24,48,96,192):
        o=D.Cv(N); C=curve(o); s=np.arange(N)*1.; P=o.B0@C; T=o.B1@C; J=np.hypot(*T.T); t=T/J[:,None]; n=np.stack([t[:,1],-t[:,0]],1); W=o.w*J; nr=lambda f:np.sqrt(W@f**2)
        Tn=o.ev(s,1)@C; nn=np.stack([Tn[:,1],-Tn[:,0]],1)/np.hypot(*Tn.T)[:,None]
        for fn,v in (('F1',D.v0),('F2',rot)):
            K0=o.K(C,v,o.H); a=((v(P)-o.B0@K0)*t).sum(1); g=gn(v,P,n); out=[]
            for k in (3,)+tuple(round(N*w/(2*np.pi)) for w in (1,2,2.5)):
                X=np.linalg.lstsq(o.ev(s),np.cos(2*np.pi*k*s/N+.4)[:,None]*nn,rcond=None)[0]; eta=((o.B0@X)*n).sum(1); de=((o.B1@X)*n).sum(1)/J
                f=lambda e:(o.K(C+e*X,v,o.H)-o.K(C-e*X,v,o.H))/(2*e)
                d=f(1e-5); q=((o.B0@d)*n).sum(1); q2=((o.B0@f(1e-6))*n).sum(1); A=-a*de; L=A+eta*g; dq=((o.B1@d)*n).sum(1)/J
                if fn=='F2': out.append('k%d %.1e'%(k,nr(q)/nr(de)))
                else: out.append('k%d 比%.3f 相関%.3f 差%.1e ∂/η%.3g 幅%.0e'%(k,nr(q)/nr(A),(W@(q*A))/nr(q)/nr(A),nr(q-L)/nr(A),nr(dq)/nr(eta),nr(q-q2)/nr(q)))
            print(nm,N,fn,'max|a| %.3f'%abs(a).max(),' | '.join(out),flush=True)
