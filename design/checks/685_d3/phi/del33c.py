import numpy as np, del32 as D
def cv(o): return D.curve(o)
def go(o,C,h,tau,eps=1e-4):
    base=D.step(o,C,D.v0,tau,o.H,o.H)[2]; J=np.hypot(*(o.B1@C).T); R=[]
    for al,ph in ((.3,.2),(1.1,1.),(2.,2.3)):
        w=D.wave(h,al,ph); V=w(o.B0@C); s=np.sqrt(o.w@((V**2).sum(1)*J)); Cp=C+tau/2*o.K(C,lambda X:D.v0(X)+eps/s*w(X),o.H)
        R.append(D.nr(o,(D.step(o,C,D.v0,tau,o.H,o.H,exact=o.K(Cp,D.v0,o.H))[2]-base)/eps,J))
    return np.sqrt((np.array(R)**2).mean(0))
for N in (24,48,96):
    o=D.Cv(N); C=cv(o); h=7.25/N/2.4; t=.01*24/N; R=[go(o,C,h,x) for x in (2*t,t,t/2)]; print(N,R[1],np.round(R[0]/R[1],2),np.round(R[1]/R[2],2))
