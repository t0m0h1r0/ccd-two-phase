import numpy as np
from scipy.linalg import eigh
src=open('r8b.py').read().split("for N in (24,48,96):")[0]
src=src.split("\n"); src="\n".join(l for l in src if not l.startswith("for N in (48,96)"))
exec(src)

for N in (24,48,96):
    o=D.Cv(N); C=curve(o); h=7.25/N/2.4; s=np.arange(N)*1.; X,t,n,_=geo(o,C,o.ev(s),o.ev(s,1)); k=round(N/2.7)
    sh=np.linalg.lstsq(o.ev(s),np.cos(2*np.pi*k*s/N+.4)[:,None]*n,rcond=None)[0]
    def ea(c,cb,tau): X,t,n,J=geo(o,cb,o.B0,o.B1); r=tau*D.v0(X)-o.B0 @ c; return (r*n).sum(1),(r*t).sum(1),J,n
    for tau in (.02*(24/N)**2,.005*(24/N)**2):
        L=[]
        for e in (1e-5,-1e-5): C0=C+e*sh; C1,_=cand(o,C0,(D.v0,D.v0),(.3,.7),tau); L.append(ea(C1-C0,(C0+C1)/2,tau)+(C1-C0,(C0+C1)/2))
        J=L[0][2]; dcb=(L[0][5]-L[1][5])/2e-5; nu=((o.B0 @ dcb)*L[0][3]).sum(1); G=(o.H*(o.w*J)) @ o.B0; c=np.linalg.solve(G,(o.H*(o.w*J)) @ nu); d=dn(o,c,J)
        a=L[0][1]/tau; f=a*(o.B1 @ c)/J; pf=f-o.B0 @ np.linalg.solve(G,(o.H*(o.w*J)) @ f); l2=lambda q:np.sqrt((o.w*J) @ q**2)
        print('d',N,'%.1e'%tau,'|a|max %.3f |de|/(tau dnu) %.4f |(I-P)a dnu|/dnu %.4f  dnu %.3e'%(abs(a).max(),l2((L[0][0]-L[1][0])/2e-5)/tau/d,l2(pf)/d,d), 'normalwave-in-space %.3f'%(l2(nu-o.B0 @ c)/l2(nu)))
