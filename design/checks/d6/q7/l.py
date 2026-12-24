import numpy as np, sys
from scipy.interpolate import BSpline
from scipy.linalg import cho_factor, cho_solve
p=5
def card(d):
    b=BSpline.basis_element(np.arange(d+2)-(d+1)/2,extrapolate=False)
    return lambda x: np.nan_to_num(b(np.asarray(x,float)))
B5=card(5);B4=card(4);B11=card(11);B9=card(9)
dB5=lambda x:B4(x+.5)-B4(x-.5)
class Mod:
    def __init__(s,N,r,th,nq=8,split=1):
        s.N=N;s.h=h=1/N;s.r=r;s.y0=th*h
        t=np.r_[[-.5]*p,np.linspace(-.5,.5,N+1),[.5]*p];s.t=t
        br=np.linspace(-.5,.5,N*split+1);br=np.unique(np.r_[br,s.y0]);br=br[np.r_[True,np.diff(br)>1e-13]]
        x,w=np.polynomial.legendre.leggauss(nq)
        s.y=(br[:-1,None]+np.diff(br)[:,None]*(x+1)/2).ravel();s.w=(np.diff(br)[:,None]*w/2).ravel()
        s.rho=np.where(s.y>s.y0,r,1.)
        s.D,s.D1=s.ev(s.y)
        W=s.w*s.rho
        s.K=s.D1.T @ (W[:,None]*s.D1);s.M=s.D.T @ (W[:,None]*s.D)
        s.b0=s.ev(np.array([s.y0]))[0][0]
    def ev(s,y):
        a=BSpline.design_matrix(y,s.t,p).toarray()[:,1:-1]
        n=len(s.t)-p-1;C=np.eye(n)
        d=BSpline(s.t,C,p).derivative()(y)[:,1:-1]
        return a,d
    def sym(s,kap):
        d=np.arange(-6,7);e=np.exp(1j*kap*s.h*d)
        m=(s.h*(B11(d)*e).sum()).real
        k=(-(B9(d+1)-2*B9(d)+B9(d-1))*e).sum().real/s.h
        return m,k
    def ab(s,k):   # 真の振幅：b=1 の時の Z の y の形
        k=abs(k);r=s.r;y0=s.y0
        J=r*k/np.tanh(k*(.5-y0))+k/np.tanh(k*(.5+y0))
        a=(r-1)/J
        def rat(u,U,c): # sinh/sinh, cosh/sinh を桁あふれ無しで
            return np.exp(k*(u-U))*(1+c*np.exp(-2*k*u))/(1-np.exp(-2*k*U))
        def f(y):
            up=y>y0;u=np.where(up,.5-y,.5+y);U=np.where(up,.5-y0,.5+y0)
            return a*rat(u,U,-1),a*np.where(up,-1,1)*k*rat(u,U,1)
        return J,f
    def solve(s,m0,ja):
        N=s.N;h=s.h;ks=2*np.pi*(m0+N*np.arange(-ja,ja+1));ks=ks[ks!=0]
        kap=2*np.pi*m0;m,k=s.sym(kap)
        F=np.outer(s.b0,(s.r-1)*h*np.sinc(ks*h/2/np.pi)**6)
        c=cho_solve(cho_factor(s.K*m+s.M*k),F)
        return ks,kap,F,c
    def sper(s,kap,x):
        i=np.arange(-4,6);u=x[:,None]/s.h-i;e=np.exp(1j*kap*s.h*i)
        return (B5(u)*e).sum(1),(dB5(u)*e).sum(1)/s.h
    def field(s,ks,kap,c,x,y,D,D1):  # 誤差の速度 (点, 波)
        S,S1=s.sper(kap,x);out=[]
        for j,k in enumerate(ks):
            _,f=s.ab(k);a,a1=f(y);E=np.exp(1j*k*x)
            u=np.outer(E,a1)-np.outer(S,D1 @ c[:,j]);v=np.outer(1j*k*E,a)-np.outer(S1,D @ c[:,j])
            out.append(np.r_[u.ravel(),v.ravel()])
        return np.array(out).T
def run(N,r,th,ja=4,nq=16,split=1,full=False):
    M=Mod(N,r,th,nq,split);h=M.h
    xg,wg=np.polynomial.legendre.leggauss(nq);x=h*(xg+1)/2;wx=h*wg/2
    j0=np.floor(M.y0/h)*h;sel=(M.y>j0-h)&(M.y<j0+2*h)
    y=M.y[sel];D=M.D[sel];D1=M.D1[sel];W=np.sqrt(np.outer(wx,M.w[sel]).ravel());W=np.r_[W,W]
    G=0;A=0;chk=0
    for m0in in range(-(N//2)+1,N//2+1):
        ks,kap,F,c=M.solve(m0in,ja);wt=1/np.sqrt(1+abs(ks))
        V=M.field(ks,kap,c,x,y,D,D1)*W[:,None]*wt
        G=G+V @ V.conj().T
        E=np.diag([h*(r-1)**2/M.ab(k)[0] for k in ks])-F.T @ c
        A=max(A,np.linalg.eigvalsh(E*np.outer(wt,wt))[-1]/h/(1+r))
        if full and m0in in(1,N//3):
            Wf=np.sqrt(np.outer(wx,M.w*M.rho).ravel());Wf=np.r_[Wf,Wf]
            Vf=M.field(ks,kap,c,x,M.y,M.D,M.D1)*Wf[:,None]
            d=(abs(Vf)**2).sum(0);q=d>1e-3*d.max();chk=max(chk,np.max(abs(d-np.diag(E))[q]/d[q]))
    return np.sqrt(np.linalg.eigvalsh(G)[-1]),np.sqrt(A),chk
def smooth(N,r,th):
    M=Mod(N,r,th);h=M.h;kap=2*np.pi;m,k=M.sym(kap)
    f=np.cos(np.pi*M.y)*np.exp(M.y);f1=(-np.pi*np.sin(np.pi*M.y)+np.cos(np.pi*M.y))*np.exp(M.y);w=M.w*M.rho
    xg,wg=np.polynomial.legendre.leggauss(8);x=h*(xg+1)/2;wx=h*wg/2
    X=h*np.sinc(kap*h/2/np.pi)**6
    # ∫e^{iks}B' ds = −ik·X なので、∂_s どうしの対は k²X
    F=X*(M.D1.T @ (w*f1)+kap**2*M.D.T @ (w*f));c=cho_solve(cho_factor(M.K*m+M.M*k),F)
    S,S1=M.sper(kap,x);E=np.exp(1j*kap*x)
    e=abs(np.outer(E,f1)-np.outer(S,M.D1 @ c))**2+abs(np.outer(1j*kap*E,f)-np.outer(S1,M.D @ c))**2
    return np.sqrt((e*np.outer(wx,w)).sum()/h)
if __name__=='__main__':
    if sys.argv[1]=='tools':
        e=[smooth(N,10,.3) for N in(16,32,64)];print('T1',e,np.log2(np.array(e[:-1])/e[1:]))
        a=run(32,10,.3,full=True);print('T2',a)
        for N in(32,128):
            u=run(N,1000,.3,4)[0];v=run(N,1000,.3,8)[0];print('T3',N,u,v,v/u-1)
        u=run(32,10,.3)[0];v=run(32,10,.3,nq=20,split=2)[0];print('T4',u,v,v/u-1)
    else:
        for r in(10,1000):
            for th in(.1,.5,.8):
                R=[];Ns=(32,64,128,256,512)
                for N in Ns:R.append(run(N,r,th)[:2])
                S,A=np.array(R).T;q=(S*np.array(Ns))**2;d=np.diff(q)
                print(r,th,'S',S,'傾きS',np.log2(S[:-1]/S[1:]).round(3),'傾きA',np.log2(A[:-1]/A[1:]).round(3),'(S/h)^2',q.round(4),'増え',d.round(4),'比',(d[-1]/d[-2]).round(3),flush=True)
