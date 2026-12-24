# (乙) δ の小さい確かめ。曲線だけ。plan_d3_32.md
import numpy as np, sys
from scipy.interpolate import BSpline, make_interp_spline
def B5(N):                    # 周期 5 次、値の関数 (sigma, d) -> 行列
    k=5; t=np.arange(-k,N+k+1.)
    def ev(s,d=0):
        s=np.mod(s,N); A=np.zeros((len(s),N))
        for j in range(-k,N):
            c=np.zeros(N+k); c[j+k]=1; A[:,j%N]+=BSpline(t,c,k,extrapolate=False)(s,d) if d==0 else BSpline(t,c,k).derivative(d)(s)
        return A
    return ev
def hat(s,m,N,sh=0.): d=np.mod(s-m-sh+N/2,N)-N/2; return np.maximum(0,1-abs(d))
class Cv:
    def __init__(o,N,ng=8,sub=2):
        o.N=N; o.ev=B5(N); x,w=np.polynomial.legendre.leggauss(ng)
        o.s=np.concatenate([(i+(x+1)/2)/sub for i in range(N*sub)]); o.w=np.tile(w/2/sub,N*sub)
        o.B0,o.B1=o.ev(o.s),o.ev(o.s,1); o.H=np.array([hat(o.s,m,N) for m in range(N)]); o.M=np.array([hat(o.s,m,N,.5) for m in range(N)])
        o.I=np.array([np.mod(np.floor(o.s+.5),N)==m for m in range(N)])*1.
    def mat(o,C,W):           # 行 (ア)(イ)(ウ)、未知 = (cx, cy)
        T=o.B1 @ C; n=np.stack([T[:,1],-T[:,0]],1); a=(W*o.w) @ np.hstack([n[:,:1]*o.B0,n[:,1:]*o.B0])
        b=(o.w @ np.hstack([T[:,:1]*o.B0,T[:,1:]*o.B0]))[None]; D=o.M-np.roll(o.M,-1,0); c=(D*o.w) @ np.hstack([T[:,:1]*o.B1,T[:,1:]*o.B1]); return np.vstack([a,b,c]),T,n
    def K(o,C,v,W):
        A,T,n=o.mat(C,W); V=v(o.B0 @ C); r=np.concatenate([(W*o.w) @ (V*n).sum(1),[o.w @ (V*T).sum(1)],np.zeros(o.N)]); return np.linalg.lstsq(A,r,rcond=None)[0].reshape(2,-1).T
def step(o,C0,v,tau,W,Wd,exact=None):
    Cm=C0+tau/2*o.K(C0,v,W); C1=C0+tau*(o.K(Cm,v,W) if exact is None else exact)
    # 像：札 q -> 中点の写像 X1 = X0 + tau v((X0+X1)/2)
    def img(q):
        X0=o.ev(q) @ C0; X1=X0+tau*v(X0)
        for _ in range(60):
            Y=X0+tau*v((X0+X1)/2)
            if abs(Y-X1).max()<1e-15: X1=Y; break
            X1=Y
        return X1
    P=o.B0 @ C1; T=o.B1 @ C1; n=np.stack([T[:,1],-T[:,0]],1); J=np.hypot(*T.T); nn=n/J[:,None]; q=o.s.copy()
    for _ in range(12):       # P 点の法線の上の像の点
        X=img(q); e=1e-5; dX=(img(q+e)-img(q-e))/(2*e); f=((X-P)*T).sum(1); dq=f/(dX*T).sum(1); q=q-dq
        if abs(dq).max()<1e-13: break
    g=((img(q)-P)*nn).sum(1)
    A,_,_=o.mat(C1,Wd); r=np.concatenate([(Wd*o.w) @ (g*J),np.zeros(o.N+1)]); dl=np.linalg.lstsq(A,r,rcond=None)[0].reshape(2,-1).T
    d=o.B0 @ dl; ds=(o.B1 @ dl)/J[:,None]; L=o.w @ J
    return np.sqrt(o.w @ ((d**2).sum(1)*J)),np.sqrt(o.w @ ((ds**2).sum(1)*J)),dl,(J,abs(g).max())
def nr(o,dl,J): d=o.B0 @ dl; ds=(o.B1 @ dl)/J[:,None]; return np.sqrt(o.w @ ((d**2).sum(1)*J)),np.sqrt(o.w @ ((ds**2).sum(1)*J))
def v0(X): x,y=X.T; return np.stack([np.sin(x)*np.cos(y)+.6*x+.3,-np.cos(x)*np.sin(y)-.6*y+.4*x-.2],1)
def wave(h,a,ph): k=2/h*np.array([np.cos(a),np.sin(a)]); return lambda X: np.stack([-k[1]*np.sin(X @ k+ph),k[0]*np.sin(X @ k+ph)],1)*h/2
def curve(o):
    s=np.arange(o.N)*1.; th=2*np.pi*s/o.N
    for _ in range(50):       # 弧長で等間隔
        tt=np.linspace(0,2*np.pi,4001); l=np.concatenate([[0],np.cumsum(np.hypot(-np.sin((tt[1:]+tt[:-1])/2),1.3*np.cos((tt[1:]+tt[:-1])/2))*np.diff(tt))]); th=np.interp(s/o.N*l[-1],l,tt); break
    return np.linalg.solve(o.ev(s),np.stack([np.cos(th),1.3*np.sin(th)],1))
def pert(o,C,h,tau,W,Wd,eps=1e-4):
    a=step(o,C,v0,tau,W,Wd); R=[]
    for al,ph in ((.3,.2),(1.1,1.),(2.0,2.3)):
        w=wave(h,al,ph); V=w(o.B0 @ C); J=np.hypot(*(o.B1 @ C).T); s=np.sqrt(o.w @ ((V**2).sum(1)*J)); b=step(o,C,lambda X:v0(X)+eps/s*w(X),tau,W,Wd); R.append(nr(o,(b[2]-a[2])/eps,J))
    return np.sqrt((np.array(R)**2).mean(0))
if __name__=='__main__':
    md=sys.argv[1]
    if md=='tools':
        for N in (24,48):
            o=Cv(N); C=curve(o); c=np.array([.3,-.7]); cst=lambda X:np.tile(c,(len(X),1)); K=o.K(C,cst,o.H); print('T1',N,abs(K-c).max(),'cond rows',np.linalg.cond(o.mat(C,o.H)[0]))
            a=step(o,C,cst,.02,o.H,o.H,exact=np.tile(c,(N,1))); print('T2',N,a[0],a[3][1]); a=step(o,C,cst,.02,o.H,o.H); print('P3',N,a[0])
            z=step(o,C,v0,.02,o.H,o.H); p=Cv(N,8,4); y=step(p,C,v0,.02,p.H,p.H); print('T3',N,z[0],abs(z[2]-y[2]).max()/abs(z[2]).max())
    if md=='P1':
        for N in (24,48,96):
            o=Cv(N); C=curve(o); R=[step(o,C,v0,t,o.H,o.H)[:2] for t in (.04,.02,.01,.005)]; print('P1',N,R[-1],[np.round(np.array(R[i])/R[i+1],2).tolist() for i in range(3)],flush=True)
    if md in('P2','P4'):
        for N in (24,48,96):
            o=Cv(N); C=curve(o); h=7.25/N/2.4; Wd=o.H if md=='P2' else o.I
            R=[pert(o,C,h,t,o.H,Wd) for t in (.02*24/N,.01*24/N,.005*24/N)]; print(md,N,'h',round(h,4),'tau',.01*24/N,R[1],'ratio',[np.round(R[i]/R[i+1],2).tolist() for i in (0,1)],'  tau=ch2:',pert(o,C,h,.02*(24/N)**2,o.H,Wd),flush=True)
