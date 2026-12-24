import numpy as np, scipy.linalg as sl, io, sys
src=open('slip34.py').read().split("for nm,al in")[0]; exec(src)
def Kf(o,C,v,W):          # 正規方程式でなく QR（列の数だけ速く）
    return o.K(C,v,W)
def run(o,C,v,W,full=False,e=1e-5):
    N=o.N; s=np.arange(N)*1.; T=o.B1@C; J=np.hypot(*T.T); t=T/J[:,None]; n=np.stack([t[:,1],-t[:,0]],1); w=o.w*J; Tn=o.ev(s,1)@C; nn=np.stack([Tn[:,1],-Tn[:,0]],1)/np.hypot(*Tn.T)[:,None]; tt=np.stack([-nn[:,1],nn[:,0]],1)
    V=[]; 
    for fr in ((nn,tt) if full else (nn,)):
        for j in range(N): X=np.zeros((N,2)); X[j]=fr[j]; V.append(X)
    A=[];Dx=[];Dt=[];Z=[]
    for X in V:
        d=(o.K(C+e*X,v,W)-o.K(C-e*X,v,W))/(2*e); A.append(((o.B1@d)*n).sum(1)/J); Dx.append(((o.B1@X)*n).sum(1)/J); Dt.append(((o.B1@X)*t).sum(1)/J); Z.append(o.B0@X)
    A,Dx,Dt=[np.array(x) for x in (A,Dx,Dt)]; Z=np.array(Z); F=(Dx*w)@A.T; M=(Dx*w)@Dx.T+(Z[:,:,0]*w)@Z[:,:,0].T+(Z[:,:,1]*w)@Z[:,:,1].T+((Dt*w)@Dt.T if full else 0)
    return abs(sl.eigh((F+F.T)/2,M,eigvals_only=True)).max(), np.sqrt(sl.eigh((A*w)@A.T,M,eigvals_only=True).max())
if __name__=='__main__':
    for nm,al in (('ccd',-1/60),('c4',0.)):
        setal(al)
        for N in (24,48,96,192):
            o=D.Cv(N,6,1); C=curve(o); r=run(o,C,D.v0,o.H); m=[nm,N,'Z1 %.4f Z2 %.3f'%r]
            Hs=np.array([D.hat(o.s,m_,N,.25) for m_ in range(N)]); m.append('Z4 %.3f'%run(o,C,D.v0,Hs)[0]); m.append('Z5 %.4f'%run(o,C,rot,o.H)[0])
            if N<=96: m.append('Z3 %.4f'%run(o,C,D.v0,o.H,True)[0])
            if N==48: m.append('幅 %.4f'%run(o,C,D.v0,o.H,e=1e-6)[0])
            print(*m,flush=True)
