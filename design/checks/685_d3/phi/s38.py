import numpy as np
from scipy.linalg import eigh
src=open('r8b.py').read().split("for N in (24,48,96):")[0]
src=src.split("\n"); src="\n".join(l for l in src if not l.startswith("for N in (48,96)"))
exec(src)
for nm,af in (('1',lambda x:1+0*x),('1+.5cos',lambda x:1+.5*np.cos(x)),('cos',np.cos)):
    for N in (24,48,96,192):
        o=D.Cv(N); H=2*np.pi/N; a=af(o.s*H); W=o.w*H; B0,B1=o.B0,o.B1/H; G=(B0.T*W) @ B0; S=(B1.T*W) @ B1
        P=lambda F:B0 @ np.linalg.solve(G,(B0.T*W) @ F); F=a[:,None]*B1; F=F-P(F); c=-np.linalg.solve(G,(B1.T*(W*a)) @ F)  # PD(aF)
        Q=S @ c; Q=(Q+Q.T)/2; Z=np.linalg.svd(np.ones((1,N)))[2][1:].T; w=eigh(Z.T @ Q @ Z,Z.T @ S @ Z,eigvals_only=True)*H*H; print('S1',nm,N,'%.3e %.4f'%(w[-1],w[0]))
for N in (24,48,96):
    o=D.Cv(N); C=curve(o); h=7.25/N/2.4; tau=.02*(24/N)**2; s=np.arange(N)*1.; X,t,n,_=geo(o,C,o.ev(s),o.ev(s,1)); k=round(N/2.7)
    sh=np.linalg.lstsq(o.ev(s),np.cos(2*np.pi*k*s/N+.4)[:,None]*n,rcond=None)[0]; r=[]
    for e in (1e-5,-1e-5): C1,_=cand(o,C+e*sh,(D.v0,D.v0),(.3,.7),tau); M,R,J,_=MR(o,C+e*sh,C1,(D.v0,D.v0),(.3,.7),tau); r.append((M,R,(C+e*sh+C1)/2))
    M,R,cb=[(p-q)/2e-5 for p,q in zip(*r)]; X,t,n,J=geo(o,C,o.B0,o.B1); nu=np.linalg.solve((o.H*(o.w*J)) @ o.B0,(o.H*(o.w*J)) @ ((o.B0 @ cb)*n).sum(1)); d=dn(o,nu,J)
    print('S2',N,'(M-R)/R %.3f size %.4f'%(dn(o,M-R,J)/dn(o,R,J),dn(o,M,J)/(tau**2/h**2*d)),'S3 %.4f'%(-(o.w/J) @ ((o.B1 @ nu)*(o.B1 @ R))/(d*dn(o,R,J))),flush=True)
