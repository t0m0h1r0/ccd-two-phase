# 事後の確かめ：対照の残り = 回転 .8 × (ずらしの接線の分) か
import numpy as np, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    src=open('slip34.py').read().split("for nm,al in")[0]; exec(src)
for nm,al in (('ccd',-1/60),('c4',0.)):
    setal(al)
    for N in (24,96):
        o=D.Cv(N); C=curve(o); s=np.arange(N)*1.; T=o.B1@C; J=np.hypot(*T.T); t=T/J[:,None]; n=np.stack([t[:,1],-t[:,0]],1); nr=lambda f:np.sqrt((o.w*J)@f**2); Tn=o.ev(s,1)@C; nn=np.stack([Tn[:,1],-Tn[:,0]],1)/np.hypot(*Tn.T)[:,None]
        for w in (2,2.5):
            k=round(N*w/2/np.pi); X=np.linalg.lstsq(o.ev(s),np.cos(2*np.pi*k*s/N+.4)[:,None]*nn,rcond=None)[0]; d=(o.K(C+1e-5*X,rot,o.H)-o.K(C-1e-5*X,rot,o.H))/2e-5
            q=((o.B0@d)*n).sum(1); p=(np.stack([-.8*(o.B0@X)[:,1],.8*(o.B0@X)[:,0]],1)*n).sum(1); print(nm,N,k,'残り %.1e'%nr(q),'差 %.1e'%nr(q-p))
