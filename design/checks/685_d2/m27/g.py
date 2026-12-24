import numpy as np,sys
from scipy.interpolate import BSpline
from scipy.linalg import cholesky,solve_triangular,qr
p=5;k=4*np.pi;V=.23;T=.4;Y0=.317
xg,wg=np.polynomial.legendre.leggauss(8)
def quad(br):
    br=np.unique(br);br=br[np.r_[True,np.diff(br)>1e-14]]
    a=br[:-1,None];d=np.diff(br)[:,None]
    return (a+d*(xg+1)/2).ravel(),(d*wg/2).ravel()
class S:
    def __init__(s,N,Y,rho):
        s.N=N;s.Y=Y;h=1/N;K=int(np.floor(Y*N));s.K=K
        s.kl=np.r_[[0]*(p+1),np.arange(1,K)*h,[K*h]*(p+1)]
        s.kr=np.r_[[(K+1)*h]*(p+1),np.arange(K+2,N)*h,[1]*(p+1)]
        s.nl=len(s.kl)-p-1;s.nr=len(s.kr)-p-1
        s.cl=np.r_[0:s.nl]
        s.L=BSpline(s.kl,np.eye(s.nl),p,extrapolate=True);s.R=BSpline(s.kr,np.eye(s.nr),p,extrapolate=True)
        s.dL=s.L.derivative();s.dR=s.R.derivative();s.rho=rho
        s.n=s.nl+s.nr
        s.br=np.r_[np.arange(N+1)*h,Y]
        q,w=quad(s.br);s.B=s.ev(q,w)
        jl=lambda f,g:np.r_[-f(Y),g(Y)]
        C=[jl(s.L,s.R),jl(s.dL,s.dR)]
        e=np.zeros(s.n);e[0]=1;C.append(e);e=np.zeros(s.n);e[-1]=1;C.append(e)
        s.C=np.array(C)
        # 直交化：B=QR
        s.Rf=np.linalg.qr(s.B,mode='r')
        s.CR=solve_triangular(s.Rf,s.C.T,trans='T').T   # 拘束、直交座標
        s.Qc,s.Rc=np.linalg.qr(s.CR.T)
    def ev(s,q,w,side=None):
        """重みつきの (ψ', kψ) の行列。side: 点の相（左 True）"""
        l=(q<s.Y) if side is None else side
        M=np.zeros((2*len(q),s.n));m=len(q)
        sw=np.sqrt(w*np.where(l,s.rho[0],s.rho[1]))[:,None]
        il=np.where(l)[0];ir=np.where(~l)[0]
        M[il,:s.nl]=s.dL(q[il]);M[ir,s.nl:]=s.dR(q[ir])
        M[m+il,:s.nl]=k*s.L(q[il]);M[m+ir,s.nl:]=k*s.R(q[ir])
        return M*np.r_[sw,sw]
    def G(s,val):
        z=s.Qc @ np.linalg.solve(s.Rc.T,np.array([0,val,0,0.]))
        return solve_triangular(s.Rf,z)
    def proj(s,M,f):
        """f（重みつきの点の値）の Z への射影のノルム"""
        b=solve_triangular(s.Rf,M.T @ f,trans='T');b=b-s.Qc @ (s.Qc.T @ b);return np.linalg.norm(b)
def run(N,rho):
    h=1/N;tau=h*h;n=int(round(T/tau));sl=lambda t:1+.5*np.sin(3*t)
    a=S(N,Y0,rho);ga=a.G(sl(0));A=[0,0];mx=dict(G=0,PG=0,QD=0,PGs=0,Ds=0,orth=0,py=0);ns=0
    for i in range(1,n+1):
        b=S(N,Y0+V*tau*i,rho);gb=b.G(sl(i*tau));d=V*tau
        q,w=quad(np.r_[b.br,a.br[1:-2]+d,a.br[-1]+d]);l=q<b.Y
        M=b.ev(q,w,l);fb=M @ gb;fa=a.ev(q-d,w,l) @ ga
        D=np.linalg.norm(fb-fa);nG=np.linalg.norm(a.Rf @ ga);PG=b.proj(M,fa);PD=b.proj(M,fb-fa)
        mx['G']=max(mx['G'],nG);mx['orth']=max(mx['orth'],b.proj(M,fb)/nG);mx['py']=max(mx['py'],abs(PD-PG)/nG)
        QD=np.sqrt(max(D*D-PD*PD,0));sw=a.K!=b.K
        A[sw]+=D*D
        if sw: ns+=1;mx['PGs']=max(mx['PGs'],PG/nG);mx['Ds']=max(mx['Ds'],D/nG)
        else: mx['PG']=max(mx['PG'],PG/(tau/h*nG));mx['QD']=max(mx['QD'],QD/(tau/h*nG))
        a,ga=b,gb
    return A,ns,mx
for rho in [(1,1),(1,100),(100,1)]:
    pr=None
    for N in [16,32,64,96]:
        A,ns,m=run(N,rho);v=np.array([m['G'],A[0],A[1]])
        sp='' if pr is None else ' 傾き '+' '.join('%.2f'%x for x in np.log(pr[1]/v)/np.log(N/pr[0]))
        print(rho,N,'替わる歩',ns,'|G| %.3e 和:替わらない %.3e 替わる %.3e'%tuple(v),sp,{a:float('%.3g'%b) for a,b in m.items()},flush=True)
        pr=(N,v)
