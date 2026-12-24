import numpy as np
from scipy.interpolate import BSpline
rng=np.random.default_rng(1)
b=BSpline.basis_element(np.arange(-3,4.),extrapolate=False)
f=lambda d:(lambda x:np.nan_to_num(b.derivative(d)(x) if d else b(x)))
phi=lambda x:f(0)(x)+f(2)(x)/60
dphi=lambda x:f(1)(x)+f(3)(x)/60
ddphi=lambda x:f(2)(x)+f(4)(x)/60
gx,gw=np.polynomial.legendre.leggauss(10)
def tab(N):
    c=np.arange(2*N)*.5+.25
    s=(c[:,None]+gx*.25).ravel(); w=np.tile(gw*.25,2*N)
    d=(s[:,None]-np.arange(N)+N/2)%N-N/2
    dh=(s[:,None]-np.arange(N)-.5+N/2)%N-N/2
    return s,w,phi(d),dphi(d),ddphi(d),phi(dh)
def shape(t,circ):
    r=1. +0*t if circ else 1+.12*np.cos(3*t)+.05*np.sin(2*t)
    return np.c_[r*np.cos(t),r*np.sin(t)]
def nodes(N,circ):
    t=np.linspace(0,2*np.pi,200001);X=shape(t,circ)
    # 弧長は細かい台形で
    d=np.r_[0,np.cumsum(np.hypot(*np.diff(X,axis=0).T))]
    return shape(np.interp(np.arange(N)/N*d[-1],d,t),circ)
def coef(N,P):
    d=(np.arange(N)[:,None]-np.arange(N)+N/2)%N-N/2
    return np.linalg.solve(phi(d),P)
J=lambda V:np.c_[V[:,1],-V[:,0]]  # 外向き n ds
class C:
    def __init__(s,N,cX,c0=None,c1=None):
        s.N=N;s.s,s.w,F,D,DD,Mu=tab(N);s.F=F;s.D=D
        X1=D@cX;s.X=F@cX;s.X1=X1;s.X2=DD@cX;s.nds=J(X1);s.rho=np.hypot(*X1.T)
        W=s.w[:,None]
        A=np.c_[F.T@(W*F*s.nds[:,:1]),F.T@(W*F*s.nds[:,1:])]
        I=np.r_[(s.w*X1[:,0])@F,(s.w*X1[:,1])@F][None]
        dm=Mu-np.roll(Mu,-1,1)
        U=np.c_[dm.T@(W*D*X1[:,:1]),dm.T@(W*D*X1[:,1:])][:-1]
        s.S=np.r_[A,I,U]
        a,bb=(X1,X1) if c0 is None else (D@c0,D@c1)
        q=(a+bb)/(np.hypot(*a.T)+np.hypot(*bb.T))[:,None]
        s.g=np.r_[(s.w*q[:,0])@D,(s.w*q[:,1])@D]
        s.nA=np.r_[(s.w*s.nds[:,0])@F,(s.w*s.nds[:,1])@F]
    def rhs(s,v):
        return np.r_[s.F.T@(s.w*(v*s.nds).sum(1)),s.w@(v*s.X1).sum(1),np.zeros(s.N-1)]
    def K(s,v): return np.linalg.solve(s.S,s.rhs(v))
    def ab(s):
        y=np.linalg.solve(s.S.T,s.g);return y[:s.N],y[s.N]
    def aloc(s):
        k=(s.X1[:,0]*s.X2[:,1]-s.X1[:,1]*s.X2[:,0])/s.rho**3
        M=s.F.T@((s.w*s.rho)[:,None]*s.F);s.M=M;s.k=k
        return np.linalg.solve(M,s.F.T@(s.w*s.rho*k))
    def lump(s):
        N=s.N;n=s.nA.reshape(2,N).T;m=np.hypot(*n.T);nh=n/m[:,None];th=np.c_[-nh[:,1],nh[:,0]]
        def Kt(v):
            vn=s.F.T@(s.w*(v*s.nds).sum(1))/m
            av=(s.F.T@(s.w[:,None]*v))/(s.F.T@s.w)[:,None]
            return (vn[:,None]*nh+(av*th).sum(1)[:,None]*th).T.ravel()
        G=s.g.reshape(2,N).T
        return Kt,(G*nh).sum(1)/m   # 力の密度の法線の係数
def vel(X):
    x,y=X.T   # 流れ関数の速度（発散 0）
    return np.c_[np.cos(1.3*y)+.4*x*1,np.sin(.9*x)-.4*y]
def run():
    e=np.array([.6,.8]);out={k:[] for k in 'ABCbD'}
    Ns=[24,48,96,192]
    for N in Ns:
        c=coef(N,nodes(N,False));k=C(N,c);v=vel(k.X);E=np.r_[np.full(N,.6),np.full(N,.8)]
        ev=np.tile(e,(len(k.s),1));flux=k.w@(v*k.nds).sum(1)
        T1=abs(k.K(ev)-E).max();T2=abs(k.nA@k.K(v)-flux)
        z=C(N,coef(N,nodes(N,True)));vz=vel(z.X)
        T3=abs(z.g@z.K(vz))
        print('T',N,'%.1e %.1e %.1e'%(T1,T2,T3),'cond %.1e'%np.linalg.cond(k.S))
        a,be=k.ab();al=k.aloc();out['A'].append(abs(a-al).max())
        H=2*np.pi/N
        dl=coef(N,vel(nodes(N,False)))*H**2
        q=C(N,c,c-dl/2,c+dl/2);a,be=q.ab();out['B'].append(abs(a-q.aloc()).max());out['b'].append(abs(be))
        r=C(N,c+coef(N,rng.choice([-1,1],(N,2))*H**5));a,_=r.ab();out['C'].append(abs(a-r.aloc()).max())
        Kt,fn=k.lump();Kz,_=z.lump();aa=k.F.T@k.w
        kn=(k.F.T@(k.w*k.rho*k.k))/(k.F.T@(k.w*k.rho))
        node=((np.arange(2*N*10)%20)==0)
        print('D',N,'%.1e %.1e %.1e %.1e'%(abs(Kt(ev)-E).max(),abs(k.nA@Kt(v)-flux),abs(k.g@Kt(ev)),abs(z.g@Kz(vz))))
        # 密度と本当の曲率（元の形）との差は k.k に対して読む
        out['D'].append(abs(k.F@fn-k.k).max())
        if N==96:
            R=np.linalg.inv(k.M)[0];print('G',np.abs(R[10:18]/R[9:17]).round(4))
    for kx,v in out.items(): print(kx,['%.2e'%x for x in v],'傾き',np.round(np.log2(np.array(v[:-1])/v[1:]),2))
run()
