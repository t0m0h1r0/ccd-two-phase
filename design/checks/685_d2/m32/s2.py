import sys;sys.dont_write_bytecode=True;sys.path.insert(0,"EXT_A/scratch-ba")
import numpy as np
from ba import S1
N=8;g,w=np.polynomial.legendre.leggauss(12);g=(g+1)/2;w=w/2
X=(np.arange(N)[:,None]+g).ravel();W=np.tile(w,N)
def B(x,d=0): # φ̃' と定数の空間（C¹、4 次）
    x=np.mod(x,N);j=np.minimum(np.floor(x).astype(int),N-1);s=x-j;a=S1(s,1+d);M=np.zeros((len(x),N+1))
    for k in range(6):np.add.at(M,(np.arange(len(x)),(j+k-2)%N),a[:,k])
    M[:,N]=1. if d==0 else 0.;return M@T
T=np.eye(N+1);_,sv,Vt=np.linalg.svd(np.sqrt(W)[:,None]*B(X));T=Vt[sv>1e-10].T;n=T.shape[1]
def sup(b,Q):
    e,U=np.linalg.eigh((Q+Q.T)/2);k=e>1e-13*e.max();S=U[:,k]/np.sqrt(e[k]);return np.linalg.eigvalsh(S.T@((b+b.T)/2)@S)[-1],k.sum()
def go(D,pair):
    # zn=新しい点、zo=運んだ点 X+D（値は物質の点で読む）
    if pair: zn=np.hstack([2*B(X-D/2),-B(X-D)]);zo=np.hstack([2*B(X+D/2),-B(X)])
    else: zn=B(X);zo=B(X+D)
    E=np.zeros_like(zn);Q=0
    for K in range(N):
        i=slice(12*K,12*K+12);P=(12*((K-1)%N)+np.arange(36))%(12*N);u=np.r_[g-1,g,g+1]-.5
        q=np.linalg.qr(np.sqrt(W[P])[:,None]*np.vander(u,3,increasing=True));Ri=np.linalg.inv(q[1]);f=lambda x:np.vander(x,3,increasing=True)@Ri
        qP=f(u);vb=(W[P]@zn[P])/3;Q=Q+(lambda r:r.T@(W[P][:,None]*r))(zn[P]-qP@(qP.T@(W[P][:,None]*zn[P])))
        # ℓ_K：運んだ点の和 − 新しい則の、局所の分け方（旧タイル K の和 − 新セル K の和 ＋ 掃いた分は多項式 q の積分で戻す）
        fo=f(g-.5+D);fn=f(g-.5)
        so=fo.T@(w[:,None]*zo[i]);  # Σ m q(x_i) z(x_i)
        # ∫_{K+D} q z を、折れで割った細かい則で
        br=np.unique(np.r_[D,1,1+D/2,1+D]) if pair else np.array([D,1,1+D]);tot=0
        for a,b_ in zip(br[:-1],br[1:]):
            x=a+(b_-a)*g;xx=K+x;z=np.hstack([2*B(xx-D/2),-B(xx-D)]) if pair else B(xx);tot=tot+f(x-.5).T@((b_-a)*w[:,None]*z)
        amp=so-tot-((fo.T@w)-sum(f((a+(b_-a)*g)-.5).T@((b_-a)*w) for a,b_ in zip(br[:-1],br[1:])))[:,None]*vb
        # 新しい則の外れ（∫_K − Σ）
        br=np.array([0,D/2,D,1]) if pair else np.array([0,1.]);tn=0
        for a,b_ in zip(br[:-1],br[1:]):
            x=a+(b_-a)*g;xx=K+x;z=np.hstack([2*B(xx-D/2),-B(xx-D)]) if pair else B(xx);tn=tn+f(x-.5).T@((b_-a)*w[:,None]*z)
        amp=amp+tn-fn.T@(w[:,None]*zn[i])
        E[P]+=qP@amp
    y=zn+E;b=y.T@(W[:,None]*y)-zo.T@(W[:,None]*zo)
    mom=np.abs(W@y-W@zo).max()
    return b,Q,mom
dm=B(X,1);_,_,V=np.linalg.svd(np.sqrt(W)[:,None]*dm);R=np.zeros((2*n,4+n));R[:n,:4]=V[:4].T;R[n:,4:]=np.eye(n)
p=None
for D in (.008,.004,.002,.001):
    b,Q,mom=go(D,1);b=R.T@b@R;Q=R.T@Q@R;Q=(Q+Q.T)/2
    e,U=np.linalg.eigh(Q);k=e>1e-13*e.max();S=U[:,k]/np.sqrt(e[k]);v=np.linalg.eigvalsh(S.T@((b+b.T)/2)@S)[-1]
    print(D,'sup b/Q %.4e'%v,'階数 %d/%d'%(k.sum(),len(e)),'Q の比（零の次） %.1e'%(np.sort(e)[1]/e.max()),'傾き %.2f'%np.log2(p/v) if p else '');p=v
