import numpy as np
from scipy.linalg import eigh
src=open('r8b.py').read().split("for N in (24,48,96):")[0].split("\n"); exec("\n".join(l for l in src if not l.startswith("for N in (48,96)")))
def top(Q,S,H):
    Q=(Q+Q.T)/2; e,V=np.linalg.eigh((S+S.T)/2); V=V[:,e>1e-9*e[-1]]; w=eigh(V.T @ Q @ V,V.T @ S @ V,eigvals_only=True); return w[-1]*H*H,w[0]*H*H
C1=lambda x:np.cos(x)
T=[('U1',C1,lambda x,k:1+0*x),('U2',lambda x:1-np.cos(x),lambda x,k:1+0*x),('U3',lambda x:abs(np.cos(x)),lambda x,k:1+0*x),('U4',C1,lambda x,k:1+.3*np.cos(x+.7)),('U5',C1,lambda x,k:1+.3*np.cos(2*np.pi*k/8)),('U6',lambda x:np.sign(np.cos(x)),lambda x,k:1+0*x)]
def out(nm,L): p=[l[0] for l in L]; print(nm,'H2mu+',['%.2e'%x for x in p],'ratio',[round(b/a,3) for a,b in zip(p,p[1:])],'mu-',['%.2f'%l[1] for l in L],flush=True)
for nm,af,Jf in T:
    L=[]
    for N in (24,48,96,192):
        o=D.Cv(N); H=2*np.pi/N; x=o.s*H; J=Jf(x,o.s)*H; W=o.w*J; B0,B1=o.B0,o.B1/J[:,None]; G=(B0.T*W) @ B0; S=(B1.T*W) @ B1; a=af(x)
        F=a[:,None]*B1; F=F-B0 @ np.linalg.solve(G,(B0.T*W) @ F); L.append(top(S @ (-np.linalg.solve(G,(B1.T*(W*a)) @ F)),S,H))
    out(nm,L)
L=[]
for N in (24,48,96,192):
    o=D.Cv(N); C=curve(o); A,_,_=o.mat(C,o.H); X,t,n,J=geo(o,C,o.B0,o.B1); Ai=np.linalg.pinv(A,rcond=1e-11)[:,:N]   # 法線の積率 -> (cx,cy)
    K=o.K(C,D.v0,o.H); a=((D.v0(X)-o.B0 @ K)*t).sum(1); q=o.w*J; m0=(o.H*q)   # φ の積率
    e=1e-5
    def nrm(sg): X_,t_,n_,J_=geo(o,C,o.ev(o.s+sg),o.ev(o.s+sg,1)); B=o.ev(o.s+sg); return np.hstack([B*n_[:,:1],B*n_[:,1:]]) @ Ai
    E=nrm(0); dE=(nrm(e)-nrm(-e))/(2*e)/J[:,None]
    F=a[:,None]*dE; F=F-E @ (m0 @ F); Rm=-(o.B1.T*(o.w*a)) @ F   # ∮φ ∂_s(aF) ds = -∮φ'aF（試し=基底）
    S=(dE.T*q) @ dE; Q=(dE.T*q) @ (dE @ Rm); H=o.w @ J/N; L.append(top(Q,S,H))
    if N==96: print('U7 a range %.3f %.3f'%(a.min(),a.max()))
out('U7',L)
