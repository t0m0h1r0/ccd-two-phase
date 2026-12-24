import numpy as np
src=open('slip34.py').read().split("for nm,al in")[0]; exec(src)
L=np.arange(-400,401)*2*np.pi
sinc=lambda w:np.sinc(w/2/np.pi)
def r(th,al,e=1e-4):
    ph=lambda w:sinc(w)**6*(1-al*w*w); h=lambda w:sinc(w)**2
    S=lambda t,e:((t+L)*ph(t+L)*h(t+e+L)).sum(); G=lambda t:(ph(t+L)*h(t+L)).sum(); l=lambda t:((t+L)**2*ph(t+L)**2).sum()
    f=lambda e:(S(th,e)*l(th+e)/G(th+e)-S(th+e,-e)*l(th)/G(th))/(2*e)/l(th)
    return (f(e)+f(-e))/2
for nm,al in (('ccd',-1/60),('c4',0.)):
    # φ_α = B5 - α B5'' => 記号 (1+α w²)、道具と同じ符号に直す
    th=np.linspace(.05,np.pi-1e-3,600); R=np.array([r(t,-al*-1*-1 if False else -al*1.0) if False else r(t,-al) for t in th]); i=abs(R).argmax()
    setal(al); o=D.Cv(192); C=curve(o); T=o.B1@C; J=np.hypot(*T.T); t=T/J[:,None]; n=np.stack([t[:,1],-t[:,0]],1); P=o.B0@C; K0=o.K(C,D.v0,o.H); dv=D.v0(P)-o.B0@K0
    s=np.linspace(0,192,4001)[:-1]; a=np.interp(s,o.s,(dv*t).sum(1),period=192); as_=np.gradient(a,s)/J.mean(); g=np.interp(s,o.s,gn(D.v0,P,n),period=192); g=g
    m=[abs(g-as_*x*sg).max() for sg in (1,-1) for x in (R.min(),R.max(),.5)]
    print(nm,'r(0+) %.4f  min %.3f max %.3f at θ=%.3f'%(R[0],R.min(),R.max(),th[i]),'G(π) %.4f'%(( (lambda w:sinc(w)**6*(1+al*w*w)*sinc(w)**2)(np.pi+L)).sum()),'|a_s| %.3f |g| %.3f'%(abs(as_).max(),abs(g).max()),'極限の候補',np.round(m,3))
    print([ (round(x,2),round(float(y),3)) for x,y in zip(th[::50],R[::50])],[round(float(y),3) for y in R[-12:]])
