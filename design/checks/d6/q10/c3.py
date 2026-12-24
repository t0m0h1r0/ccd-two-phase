import numpy as np,sys,time
from kap import ph
g8,w8=np.polynomial.legendre.leggauss(8)
def d2(x):  # φ̃''：B スプライン形の微分
    from math import comb
    x=np.asarray(x,float); y=np.where(x<=0,x,-x); s=0*y
    for i in range(7):
        t=np.maximum(y-(i-3),0); s=s+(-1)**i*comb(6,i)*((t/60)+t**3/6)
    return s
class Conf:
    def __init__(s,a,b,h):
        s.a,s.b,s.h=a,b,h
        lo=int(np.ceil(a/h-1e-12)); hi=int(np.floor(b/h+1e-12)); s.fr=np.arange(lo,hi+1); s.nd=np.arange(lo-3,hi+4)
        T=np.zeros((len(s.nd),len(s.fr))); n=len(s.fr)
        for i,j in enumerate(s.nd):
            if lo<=j<=hi: T[i,j-lo]=1
            else:
                blk=s.fr[:6] if j<lo else s.fr[-6:]
                for k in blk: T[i,k-lo]=np.prod([(j-q)/(k-q) for q in blk if q!=k])
        s.T=T[:,1:]  # ψ の定数を外す
        e=np.unique(np.concatenate([[a],np.arange(int(np.floor(a/h))+1,int(np.ceil(b/h)))*h,[b]])); e=e[np.concatenate([[True],np.diff(e)>1e-13])]
        s.x=np.concatenate([p+(q-p)*(g8+1)/2 for p,q in zip(e,e[1:])]); s.g=np.concatenate([(q-p)*w8/2 for p,q in zip(e,e[1:])])
    def V(s,x): return (ph(x[:,None]/s.h-s.nd,1) @ s.T)/1.0
    def dV(s,x): return (d2(x[:,None]/s.h-s.nd) @ s.T)/s.h
def run(N,Tend=.25,c=1.,fix=True):
    h=1/N; D=c*h*h; a0=4.37*h; ns=int(round(Tend/(h*h))); C=Conf(a0,a0+.5,h); m=C.g.copy(); x=C.x; out=[]; resm=0; mn=1
    for n in range(1,ns+1):
        xm=x+D; C=Conf(a0+n*D,a0+n*D+.5,h); Vm=C.V(xm); V=C.V(C.x); M=(Vm.T*m) @ Vm; G=(V.T*C.g) @ V
        if fix:
            k=V.shape[1]; sc=np.sqrt(np.diag(G)); iu=np.triu_indices(k)
            # 台の重なる組だけ
            keep=[(i,j) for i,j in zip(*iu) if np.any(V[:,i]*V[:,j]!=0)]; I=np.array(keep)
            P=(V[:,I[:,0]]*V[:,I[:,1]]/(sc[I[:,0]]*sc[I[:,1]])).T*np.sqrt(C.g); r=((M-G)[I[:,0],I[:,1]])/(sc[I[:,0]]*sc[I[:,1]])
            z,_,rk,sv=np.linalg.lstsq(P,r,rcond=1e-11); m=C.g+np.sqrt(C.g)*z; resm=max(resm,abs(P @ z-r).max()); mn=min(mn,(m/C.g).min())
        else: m=C.g.copy()
        x=C.x
        if n==1 or n==ns or n%max(1,ns//16)==0:
            W=np.cos(2*np.pi*(C.x-n*D)); w=np.linalg.solve(G,V.T @ (C.g*W)); dV=C.dV(C.x); K=(dV.T*C.g) @ dV+G
            A=M-G; d=A @ w; S=np.sqrt(d @ np.linalg.solve(K,d)); L=np.linalg.cholesky(G); Li=np.linalg.inv(L); R=abs(np.linalg.eigvalsh(Li @ A @ Li.T)).max(); out.append((n,S,R))
            if R>.5: break
    return np.array(out),resm,mn,ns
if __name__=='__main__':
    o,*_=run(16,c=0.,Tend=.02); print('D=0 S',o[-1])
    prev=None
    for N in map(int,sys.argv[1:]):
        t=time.time(); o,res,mn,ns=run(N); print('N',N,'steps',ns,'reached',int(o[-1,0]),'S1 %.3e ST %.3e ratio %.1f'%(o[0,1],o[-1,1],o[-1,1]/o[0,1]),'R1 %.2e RT %.2e'%(o[0,2],o[-1,2]),'gram res %.1e min m/g %.3f'%(res,mn),'%.0fs'%(time.time()-t))
        if prev: q=np.log(N/prev[0]); print('   slopes S1 %.2f ST %.2f'%(np.log(prev[1]/o[0,1])/q,np.log(prev[2]/o[-1,1])/q))
        print('   S(n):',' '.join('%d:%.1e'%(a,b) for a,b,_ in o[::3])); prev=(N,o[0,1],o[-1,1])
