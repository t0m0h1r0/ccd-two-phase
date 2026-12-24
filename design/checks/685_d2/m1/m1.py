import os,sys
os.environ.setdefault('OMP_NUM_THREADS','1'); os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np
from scipy.interpolate import BSpline
from scipy.linalg import null_space
P=4; XA,XB=0.3137,0.7291          # 相 0: (XA,XB)、相 1: 外（周期）
gx,gw=np.polynomial.legendre.leggauss(6)
B=BSpline.basis_element(np.arange(P+2),extrapolate=False); dB=B.derivative()
def basis(x,h,N,off,d=0):
    """周期の P 次 B スプラインの値 (len x, N)。格子点 = off + i h"""
    s=(np.asarray(x)-off)/h; i=np.floor(s+1e-13).astype(int); M=np.zeros((len(s),N))
    for k in range(P+1):
        a=i-k; f=(B if d==0 else dB)(np.clip(s-a,0,P+1)); f=np.nan_to_num(f)
        np.add.at(M,(np.arange(len(s)),a%N),f/(h**d))
    return M
def tie(h,N,off,lo,hi):
    """相 [lo,hi] の内の節点 = 台の中に切れていないセルが在る。外は近い内の 5 点から 4 次の延長。戻り E: N x n_in"""
    i0=int(np.ceil((lo-off)/h-1e-12)); i1=int(np.floor((hi-off)/h+1e-12))   # 切れていないセル i0..i1-1
    a0,a1=i0-P,i1-1                       # 内の基底の番号 a0..a1
    n=min(a1-a0+1,N); E=np.zeros((N,n)); 
    for q in range(n): E[(a0+q)%N,q]=1
    if n<N:
        def ext(a,base):                  # base..base+P の 4 次の延長
            return np.array([np.prod([(a-(base+m))/((base+k)-(base+m)) for m in range(P+1) if m!=k]) for k in range(P+1)])
        for r in range(1,3):
            if n+2*r<=N:
                E[(a0-r)%N,:P+1]+=ext(a0-r,a0); E[(a1+r)%N,n-P-1:]+=ext(a1+r,a1-P)
    return E
class Space:
    def __init__(s,N,off,eps):
        h=1/N; s.N,s.h,s.off=N,h,off; a,b=XA+eps,XB+eps; s.a,s.b=a,b
        s.E=[tie(h,N,off,a,b),tie(h,N,off,b,a+1)]; s.n=[e.shape[1] for e in s.E]
        C=np.zeros((2,sum(s.n)))
        for r,x in enumerate((a,b)):
            v=basis([x],h,N,off); C[r,:s.n[0]]=(v @ s.E[0])[0]; C[r,s.n[0]:]=-(v @ s.E[1])[0]
        s.Z=null_space(C)
    def ev(s,x,ph,d=0):
        M=np.zeros((len(x),sum(s.n))); k=0 if ph==0 else s.n[0]
        M[:,k:k+s.n[ph]]=basis(x,s.h,s.N,s.off,d) @ s.E[ph]; return M @ s.Z
def quad(offs,h,a,b):
    e=[a,b]
    for o in offs:
        g=o+h*np.arange(np.floor((a-o)/h),np.ceil((b-o)/h)+1); e+=list(g[(g>a)&(g<b)])
    e=np.unique(e); L=np.diff(e); return (e[:-1,None]+L[:,None]*(gx+1)/2).ravel(),(L[:,None]*gw/2).ravel()
def exact(mu):
    """定常: -(mu u')' = f、f = 相ごとに滑らか。u 連続・mu u' 連続。相ごとの延長を返す"""
    K=2*np.pi
    # u_ph = sin(Kx)/mu_ph + c_ph （mu u' = K cos Kx は両相で同じ）。連続のために 1 次の解は使えないので、
    # u_ph = (sin Kx + A x~ + B)/mu_ph の形は周期でない。代わりに S(x) = K cos(Kx) + q cos(2Kx) + p を応力に取り、跳びを q,p で合わせる
    F=lambda x:np.sin(K*x); G=lambda x:np.sin(2*K*x)/2/K*K
    # u0=(F+qG+p x+c0)/mu0 in (XA,XB), u1=(F+qG+p x+c1)/mu1 in (XB,XA+1)
    m0,m1=mu
    A=np.zeros((4,4));r=np.zeros(4) # 未知 q? 固定 q=.3、未知 p,c0,c1
    q=.3; H=lambda x:F(x)+q*G(x)
    A=np.array([[XB/m0-XB/m1,1/m0,-1/m1],[XA/m0-(XA+1)/m1,1/m0,-1/m1],[0,1.,0.]]); r=np.array([-(H(XB)/m0-H(XB)/m1),-(H(XA)/m0-H(XA+1)/m1),0.2])
    p,c0,c1=np.linalg.solve(A,r)
    dH=lambda x:K*np.cos(K*x)+q*K*np.cos(2*K*x); d2=lambda x:-K*K*np.sin(K*x)-2*q*K*K*np.sin(2*K*x)
    u=[lambda x:(H(x)+p*x+c0)/m0, lambda x:(H(x)+p*x+c1)/m1]
    du=[lambda x:(dH(x)+p)/m0, lambda x:(dH(x)+p)/m1]
    return u,du,(lambda x:-d2(x))
def run(N,mu,rho,ceps,mode,T=0.05,V=1.0,check=False):
    h=1/N; nst=int(round(T/(h*h/2))); tau=T/nst; eps=ceps*tau**2; u,du,f=exact(mu)
    def offs(n,half):
        t=(n+.5*half)*tau
        if mode=='move': return V*t
        return XA+(1 if half else -1)*tau*0.3       # 往復: XA のそばの格子の線が毎半歩、界面を跨ぐ
    key=lambda n,half:(round(offs(n,half),15),eps if half else 0.)
    def mk(n,half): return Space(N,offs(n,half),eps if half else 0.)
    S=mk(0,0)
    def mass(S1,S2,os): 
        M=0
        for ph,(a,b) in enumerate(((XA,XB),(XB,XA+1))):
            x,w=quad(os,h,a,b); M=M+rho[ph]*(S1.ev(x,ph).T*w) @ S2.ev(x,ph)
        return M
    def load(S1,g,os):
        r=0
        for ph,(a,b) in enumerate(((XA,XB),(XB,XA+1))):
            x,w=quad(os,h,a,b); r=r+S1.ev(x,ph).T @ (w*g[ph](x))
        return r
    y=np.linalg.solve(mass(S,S,[S.off]),load(S,[lambda x:rho[0]*u[0](x),lambda x:rho[1]*u[1](x)],[S.off]))
    cache=None; hist=[]; ys=[]
    for n in range(nst):
        if mode=='move' or cache is None:
            Sm,S1=mk(n,1),mk(n+1,0); os=[S.off,Sm.off,S1.off]
            Mm=mass(Sm,Sm,os); Mm0=mass(Sm,S,os); M1=mass(S1,S1,os); M1m=mass(S1,Sm,os); M10=mass(S1,S,os)
            A=0
            for ph,(a,b) in enumerate(((Sm.a,Sm.b),(Sm.b,Sm.a+1))):
                x,w=quad([Sm.off],h,a,b); D=Sm.ev(x,ph,1); A=A+mu[ph]*(D.T*w) @ D
            F=load(Sm,[f,f],[Sm.off]); cache=(Mm,Mm0,M1,M1m,M10,A,F,Sm,S1)
            I1=np.linalg.inv(2*Mm+tau*A); I2=np.linalg.inv(M1)
        ym=I1 @ (2*Mm0 @ y+tau*F); y=I2 @ (2*M1m @ ym-M10 @ y); S=S1
        hist.append((Sm,ym))
    return dict(tau=tau,S=S,y=y,hist=hist,u=u,du=du,h=h)
def diff(R0,R1,rho,mu):
    """ε 在りと無しの差。相ごとに、質量の相の上で"""
    h=R0['h']
    def nrm(Sa,ya,Sb,yb,d):
        r=0
        for ph,(a,b) in enumerate(((XA,XB),(XB,XA+1))):
            x,w=quad([Sa.off],h,a+1e-12,b-1e-12); r+=np.sum(w*(Sa.ev(x,ph,d) @ ya-Sb.ev(x,ph,d) @ yb)**2)
        return r
    st=max(1,len(R0['hist'])//200); hs=list(range(0,len(R0['hist']),st))
    g=np.mean([nrm(*R0['hist'][k],*R1['hist'][k],1) for k in hs])*len(R0['hist'])*R0['tau']
    err=0
    for ph,(a,b) in enumerate(((XA,XB),(XB,XA+1))):
        x,w=quad([R1['S'].off],h,a,b); err+=np.sum(w*(R1['S'].ev(x,ph) @ R1['y']-R1['u'][ph](x))**2)
    return nrm(R0['S'],R0['y'],R1['S'],R1['y'],0)**.5, g**.5, nrm(R0['S'],R0['y'],R1['S'],R1['y'],1)**.5, err**.5
if __name__=='__main__':
    if sys.argv[1]=='tools':
        S=Space(24,0.0113,0.); rng=np.random.default_rng(0)
        for ph,(a,b) in enumerate(((XA,XB),(XB,XA+1))):
            x,w=quad([S.off],1/24,a,b); 
            c=rng.standard_normal(5); t=(x-.8)/.5; g=np.polyval(c,t)
            E=basis(x,1/24,24,S.off) @ S.E[ph]; q=np.linalg.lstsq(E,g,rcond=None)[0]; print('T1 4 次式の再現',ph,abs(E @ q-g).max())
        print('T1 基底の和',abs(basis(np.linspace(0,1,50),1/24,24,.01).sum(1)-1).max())
        u,du,f=exact((1.,10.)); print('T1 厳密解の跳び',u[0](XB)-u[1](XB),u[0](XA)-u[1](XA+1),(du[0](XA)-10*du[1](XA+1)))
        for N in (12,24,48):
            S=Space(N,0.0113,0.); s=0
            for ph,(a,b) in enumerate(((XA,XB),(XB,XA+1))):
                x,w=quad([S.off],1/N,a,b); s=s+0
            R=run(N,(1.,10.),(1.,1.),0.,'move',T=.01); print('T1 eps=0 の誤差',N,diff(R,R,0,0)[3])
    else:
        mode=sys.argv[1]; mu=(1.,float(sys.argv[2])); rho=(1.,float(sys.argv[3])); prev=None
        for N in map(int,sys.argv[4].split(',')):
            R0=run(N,mu,rho,0.,mode); R1=run(N,mu,rho,20.,mode); v=np.array(diff(R0,R1,rho,mu))
            print(mode,mu[1],rho[1],N,' '.join('%.3e'%z for z in v),'' if prev is None else ' 傾き '+' '.join('%.2f'%z for z in np.log(prev[1]/v)/np.log(N/prev[0])),flush=True); prev=(N,v)
