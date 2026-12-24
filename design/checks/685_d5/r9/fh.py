import numpy as np
V={0:(8/15,0,-.9),1:(2/9,-.4,.8/3),2:(1/90,-.05,.55/3),3:(0,0,0)}
def nd(j): a=V[min(abs(j),3)]; return (a[0],np.sign(j)*a[1],a[2])
M=np.array([[1,0,0,0,0,0],[0,1,0,0,0,0],[0,0,2,0,0,0],[1]*6,[0,1,2,3,4,5],[0,0,2,6,12,20]],float)
C={j:np.linalg.solve(M,np.r_[nd(j),nd(j+1)]) for j in range(-3,3)} # x=j+t
g,w=np.polynomial.legendre.leggauss(12);
gs=np.r_[(g+1)/4,(g+1)/4+.5];ws=np.r_[w,w]/4  # 半節点で割る
def B(N,d,sh=0.):
    s=(np.arange(N)[:,None]+gs).ravel();R=np.zeros((len(s),N))
    for m in range(N):
        x=(s-m-sh+N/2)%N-N/2; k=np.floor(x).astype(int)
        for j in range(-3,3):
            q=k==j; c=np.polynomial.polynomial.polyder(C[j],d) if d else C[j]
            R[q,m]=np.polynomial.polynomial.polyval(x[q]-j,c)
    return R
from numpy.linalg import solve,norm
def ell(N,off=0.):
    a,b=1.,1.3;t=np.linspace(0,2*np.pi,20001);sp=np.sqrt((a*np.sin(t))**2+(b*np.cos(t))**2)
    # スペクトル的に弧長
    n=4096;tt=2*np.pi*np.arange(n)/n;F=np.fft.rfft(np.sqrt((a*np.sin(tt))**2+(b*np.cos(tt))**2))/n
    k=np.arange(1,60);S=lambda t:F[0].real*t+2*np.real((F[1:60]/(1j*k))@(np.exp(1j*np.outer(k,t))-1))
    L=S(np.array([2*np.pi]))[0];s=L*(np.arange(N))/N;t=s/L*2*np.pi
    for _ in range(30): t=t-(S(t)-s)/np.sqrt((a*np.sin(t))**2+(b*np.cos(t))**2)
    return np.c_[a*np.cos(t),b*np.sin(t)],L
def flow(x): return np.c_[np.sin(1.3*x[:,1]+.3)+.5*x[:,0],np.cos(1.1*x[:,0])-.5*x[:,1]]
J=lambda v:np.c_[v[:,1],-v[:,0]] # 外向き
def run(N,bump=True,ctrl=False):
    B0,B1,B2=B(N,0),B(N,1),B(N,2);D1=B(N,1);mu=B(N,0,.5);W=np.tile(ws,N)
    X,L=ell(N);H=L/N;I=np.array([[nd((i-j+N//2)%N-N//2)[0] if abs((i-j+N//2)%N-N//2)<3 else 0 for j in range(N)] for i in range(N)])
    c0=solve(I,X);tau=.5*H*H
    def sys(cP):
        Xp=B1@cP;r=norm(Xp,axis=1);n=J(Xp)/r[:,None];ds=W*r
        A1=np.hstack([(B0*(ds*n[:,i])[:,None]).T@B0 for i in(0,1)])
        A2=np.hstack([(W*Xp[:,i])@B0 for i in(0,1)])[None]
        dm=mu-np.roll(mu,-1,1); A3=np.hstack([(dm*(W*Xp[:,i])[:,None]).T@B1 for i in(0,1)])[:-1]
        return np.vstack([A1,A2,A3]),Xp,r,n,ds
    def rhs(v,Xp,n,ds): return np.r_[B0.T@(ds*(v*n).sum(1)),W@(v*Xp).sum(1),np.zeros(N-1)]
    A,Xp,r,n,ds=sys(c0);cd=solve(A,rhs(flow(B0@c0),Xp,n,ds)).reshape(2,N).T
    c1=c0+tau*cd;cP=c0+tau/2*cd
    if bump:
        nn=J(X-np.array([0,0]));nn=np.c_[X[:,0],X[:,1]/1.69];nn/=norm(nn,axis=1)[:,None];i=N//3;j=N//3+2
        for c in(c0,c1,cP): c[i]+=H**4.5*nn[i]
        cP[j]+=tau*H**3*nn[j]
    P=c0 if ctrl else cP
    A,Xp,r,n,ds=sys(P)
    a0,a1=B1@c0,B1@c1;tb=(a0+a1)/(norm(a0,axis=1)+norm(a1,axis=1))[:,None]
    Lv=np.r_[*(((W*tb[:,i])@B1) for i in(0,1))]        # ḡ·ζ = ∮ t̄·ζ' dσ
    y=solve(A.T,Lv);al,be=y[:N],y[N]
    fn=B0@al
    s0,s1=B2@c0+0,B2@c1;S=norm(a0,axis=1)+norm(a1,axis=1)
    dS=(a0*s0).sum(1)/norm(a0,axis=1)+(a1*s1).sum(1)/norm(a1,axis=1)
    dt=((s0+s1)-tb*dS[:,None])/S[:,None]/r[:,None]      # ∂_s t̄
    k=-(dt*n).sum(1);kt=-(dt*(Xp/r[:,None])).sum(1)
    Pk=B0@solve((B0*ds[:,None]).T@B0,B0.T@(ds*k))
    x=B0@((c0+c1)/2)                                     # 厳密: 流れで動いた曲線の代わりに、凸なしの同じ作りの細かい曲線
    v=np.c_[np.sin(x[:,0]*2+x[:,1]),np.cos(x[:,1]*1.7)]
    chk=abs(ds@(fn*(v*n).sum(1))+be*(W@(v*Xp).sum(1))-Lv@solve(A,rhs(v,Xp,n,ds)))
    return H,fn,Pk,be*r,kt,chk,x
def kex(x0,tau=0): pass
def show(nm,bump,ctrl):
    out=[]
    for N in(24,48,96,192):
        H,fn,Pk,b,kt,chk,x=run(N,bump,ctrl)
        out.append((H,ex(N,fn,bump),abs(fn-Pk).max(),abs(b).max(),abs(kt).max(),chk))
    o=np.array(out);s=np.log2(o[:-1]/o[1:])/np.log2(o[:-1,:1]/o[1:,:1])
    print(nm);
    for j,l in((1,"f_n-kappa"),(2,"f_n-Pk"),(3,"beta X'"),(4,"k_t")): print("  ",l,["%.2e"%q for q in o[:,j]],np.round(s[:,j],2))
    print("   tool",o[:,5].max())
def ex(N,fn,bump):
    # 厳密の曲率：厳密な流れの曲線（楕円の点を RK4 で τ/2 動かし、微分は写しの連鎖で）
    X,L=ell(N*24) if False else (None,None)
    return exk(N,fn)
def exk(N,fn):
    # 同じ σ の点の厳密：等弧長の助変数 s=H(j+gs) の楕円の点を中点まで流す。接線のすべりは曲率を O(τ·h^0) ずらすので、最近点で読む
    a,b=1.,1.3
    H=run.__globals__['ell'](N)[1]/N;tau=.5*H*H
    th=2*np.pi*np.arange(4096)/4096;p=np.c_[a*np.cos(th),b*np.sin(th)]
    f=flow;h=tau/2;k1=f(p);k2=f(p+h/2*k1);k3=f(p+h/2*k2);k4=f(p+h*k3);q=p+h/6*(k1+2*k2+2*k3+k4)
    F=np.fft.fft(q[:,0]+1j*q[:,1]);m=np.fft.fftfreq(4096,1/4096);F[abs(m)>200]=0
    mm=np.arange(-200,201);Fc=np.array([F[int(i)] for i in mm])/4096
    x=run(N,CUR[0],CUR[1])[6];z=x[:,0]+1j*x[:,1]
    zz=q[:,0]+1j*q[:,1];t=th[np.abs(z[:,None]-zz[None]).argmin(1)] if len(z)*4096<5e7 else None
    for _ in range(6):
        E=np.exp(1j*np.outer(t,mm));Z=E@Fc;Z1=E@(1j*mm*Fc);Z2=E@(-(mm**2)*Fc);d=Z-z
        t=t-np.real(d*np.conj(Z1))/(abs(Z1)**2+np.real(d*np.conj(Z2)))
    E=np.exp(1j*np.outer(t,mm));Z1=E@(1j*mm*Fc);Z2=E@(-(mm**2)*Fc)
    return abs(fn-np.imag(np.conj(Z1)*Z2)/abs(Z1)**3).max()
for nm,bp,ct in(("凸あり",True,False),("凸なし",False,False),("対照: c0 の上",True,True)):
    CUR=(bp,ct);show(nm,bp,ct)
