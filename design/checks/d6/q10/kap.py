import numpy as np
from math import comb,pi,tanh
exec(open('cut1d.py').read().split('T=np.zeros')[0].split('L=12;')[0])
g,w=np.polynomial.legendre.leggauss(8)
def ph(x,d=0):
    x=np.asarray(x,float); y=np.minimum(x,-x); y=np.where(x<=0,x,-x); s=0*y
    for i in range(7):
        t=np.maximum(y-(i-3),0); c=(-1)**i*comb(6,i)
        s=s+c*((t**3/360+t**5/120) if d==0 else (t**2/120+t**4/24))
    return s if d==0 else np.where(x<=0,1,-1)*s
def cells(a,b): 
    e=[a]+[k for k in range(int(np.floor(a))+1,int(np.ceil(b)))]+[b]
    x=np.concatenate([p+(q-p)*(g+1)/2 for p,q in zip(e,e[1:]) if q>p]); W=np.concatenate([(q-p)*w/2 for p,q in zip(e,e[1:]) if q>p]); return x,W
def per(x,j,P,d): return sum(ph(x-j+m*P,d) for m in (-1,0,1))
def side(eta,D):  # 相 = [1-eta, D]、節点 1.. 自由、0,-1,-2 は結び。境は 1-eta
    nd=np.arange(-2,D+3); fr=np.arange(1,D+3); T=np.zeros((len(nd),len(fr)))
    for a,j in enumerate(nd):
        if j>=1: T[a,j-1]=1
        else:
            for k in range(1,7): T[a,k-1]=np.prod([(j-m)/(k-m) for m in range(1,7) if m!=k])
    x,W=cells(1-eta,D); G=[]
    for d in (0,1):
        B=np.array([ph(x-j,d) for j in nd]); G.append(T.T @ ((B*W) @ B.T) @ T)
    tr=[T.T @ np.array([float(ph(1-eta-j,d)) for j in nd]) for d in (0,1)]
    return G,tr
def run(L,eta,rL,rH=1.,r=2.5):
    x,W=cells(0,L); X=[np.array([per(x,j,L,d) for j in range(L)]) for d in (0,1)]
    Mx=(X[0]*W) @ X[0].T; Kx=(X[1]*W) @ X[1].T
    Nc=int(round(L/r)); xs=np.unique(np.concatenate([np.arange(0,L+1.),np.arange(Nc+1)*r])); xq=np.concatenate([p+(q-p)*(g+1)/2 for p,q in zip(xs,xs[1:])]); Wq=np.concatenate([(q-p)*w/2 for p,q in zip(xs,xs[1:])])
    F=np.array([per(xq/r,i,Nc,0) for i in range(Nc)]); Xq=[np.array([per(xq,j,L,d) for j in range(L)]) for d in (0,1)]
    C=(F*Wq) @ Xq[1].T; A=(F*Wq) @ Xq[0].T
    # 上の相：切れた幅 eta、下の相：1-eta（鏡に写して同じ部品）
    S=0
    for e,rho,s in ((eta,rH,1),(1-eta if eta<1 else 1.,rL,-1)):
        (My,Ky),(t0,t1)=side(e,L//2)
        # 1 次元ずつの対角化で M^{-1} を掛ける
        l,V=np.linalg.eigh(My); Li=V/np.sqrt(l); m,U=np.linalg.eigh(Li.T @ Ky @ Li); Y=Li @ U
        a,Q=np.linalg.eigh(Mx); Lx=Q/np.sqrt(a); n,Z=np.linalg.eigh(Lx.T @ Kx @ Lx); Zx=Lx @ Z
        n=np.maximum(n,0); m=np.maximum(m,0)
        c=C @ Zx; b=A @ Zx; y0=Y.T @ t0; y1=Y.T @ t1
        E=n[:,None]+m[None,:]; E[E<1e-9]=np.inf  # 定数の流れ関数を外す
        P=np.concatenate([np.einsum('ij,k->ijk',c,s*y0),np.einsum('ij,k->ijk',b,y1)])
        S=S+np.einsum('ajk,bjk->ab',P/(rho*E),P)
    return S,Nc,F,Wq,xq
if __name__=='__main__':
    print('phi',ph(np.array([0.,1,2]))*np.array([15/8,9/2,90]))
    for L in (20,40,80):
        S,Nc,F,Wq,xq=run(L,.5,1.); k=2*pi/L; r=np.concatenate([(F*Wq) @ np.cos(k*xq),np.zeros(Nc)])
        print('known L',L,(r @ np.linalg.pinv(S,rcond=1e-11) @ r)/(.5*(L/2)/k/tanh(k*L/2)))
    def sup(S,Nc):
        l,V=np.linalg.eigh(S); i=np.where(l>1e-9*l[-1])[0]
        SN=S[:Nc,:Nc]; ln=np.linalg.eigvalsh(SN); q=ln[ln>1e-9*ln[-1]]
        return l[i[0]]**-.5,len(l)-len(i),V[:,i[0]]
    for L in (20,40,80):
        for rL in (1.,1e-3):
            out=[]
            for e in (.5,1e-1,1e-2,1e-4,1e-6,1e-8,1e-10):
                S,Nc,*_=run(L,e,rL); s,nz,v=sup(S,Nc); out.append(s/np.sqrt(rL/(1+rL)))
            f=np.abs(np.fft.rfft(v[:Nc])); print('L',L,'rho_L',rL,'sup kappa/|r|/sqrt(rho_eff)',np.round(out,4),'zero',nz,'normal share',round(np.sum(v[:Nc]**2),3),'mode',f.argmax(),'of',Nc//2)
