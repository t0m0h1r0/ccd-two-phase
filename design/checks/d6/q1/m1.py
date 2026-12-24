import os,sys,json
for k in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS"): os.environ[k]="1"
import numpy as np
from numpy.polynomial import legendre as Lg
import scipy.linalg as sl
P=5; NU=0.1; TEND=0.25; tp=2*np.pi
# w = A(x)cos t + B(x) sin 2t
def A(x,d=0):
    s,c=np.sin(tp*x),np.cos(tp*x); E=np.exp(s)
    return [E,tp*c*E,tp**2*(c*c-s)*E][d]
def Bf(x,d=0):
    s,c=np.sin(tp*x+1),np.cos(tp*x+1); E=np.exp(.7*c)
    return [E,-.7*tp*s*E,(.49*tp**2*s*s-.7*tp**2*c)*E][d]
class Sp:
    def __init__(s,N,breaks,nq):
        s.N=N;s.h=1/N;s.b=np.array(breaks);s.nc=len(breaks);s.H=np.diff(np.append(s.b,1.0))
        s.nd=s.nc*P;q,w=Lg.leggauss(nq);s.q=q;s.w=w
        s.V=np.array([[Lg.legval(x,np.eye(P)[k])*np.sqrt(2*k+1) for k in range(P)] for x in q])
    def load(s,f):
        o=np.zeros(s.nd)
        for i in range(s.nc):
            x=s.b[i]+s.H[i]*(s.q+1)/2; o[i*P:i*P+P]=s.V.T @ (s.w/2*f(x))*np.sqrt(s.H[i])
        return o
    def der(s):
        D=np.zeros((s.nd,s.nd))
        dV=np.array([[Lg.legval(x,Lg.legder(np.eye(P)[k])) if k else 0. for k in range(P)] for x in s.q])*np.sqrt(2*np.arange(P)+1)
        loc=s.V.T @ (s.w[:,None]/2*dV)
        for i in range(s.nc): D[i*P:i*P+P,i*P:i*P+P]=loc*2/s.H[i]
        return D
    def space(s,smooth):   # smooth[i]=C^r at break i
        R=[]
        for i in range(s.nc):
            l=(i-1)%s.nc
            for d in range(smooth[i]+1):
                r=np.zeros(s.nd)
                for k in range(P):
                    c=Lg.legder(np.eye(P)[k],d) if d else np.eye(P)[k]
                    r[l*P+k]+=Lg.legval(1.,c)*np.sqrt((2*k+1)/s.H[l])*(2/s.H[l])**d
                    r[i*P+k]-=Lg.legval(-1.,c)*np.sqrt((2*k+1)/s.H[i])*(2/s.H[i])**d
                R.append(r/np.linalg.norm(r))
        R=np.array(R);U,S,Vt=np.linalg.svd(R);rk=(S>1e-9).sum()
        gap=S[rk-1]/(S[rk] if rk<len(S) else 1e-300); assert gap>1e3,(S[rk-2:rk+2])
        return Vt[rk:].T
def setup(row,N,nq=10):
    h=1/N
    if row=="E":
        b=np.sort(np.concatenate([np.arange(N)*h,(np.arange(N)+.25)*h]));s=Sp(N,b,nq)
        Z=s.space([3,4]*N);M=s.space([4,3]*N)
    else:
        s=Sp(N,np.arange(N)*h,nq);c3=s.space([3]*N)
        if row in"AC": Z=M=c3
        if row=="B": Z=s.space([2]*N);M=c3
        if row=="D": Z=c3;M=s.space([2]*N)
        if row=="F": r=[3]*N;r[N//3]=2;Z=s.space(r);M=c3
    s.Z=Z;s.M=M;s.D=s.der();s.tau=h*h/2;s.n=int(round(TEND/s.tau))
    s.AM=NU*(s.D @ M).T @ (s.D @ M);s.AM=(s.AM+s.AM.T)/2
    s.wA,s.wB=s.load(A),s.load(Bf)
    s.fA=s.load(lambda x:-NU*A(x,2));s.fB=s.load(lambda x:-NU*Bf(x,2))
    s.gA=s.load(lambda x:A(x,1));s.gB=s.load(lambda x:Bf(x,1))
    return s
w=lambda s,t:s.wA*np.cos(t)+s.wB*np.sin(2*t)
F=lambda s,t:-s.wA*np.sin(t)+2*s.wB*np.cos(2*t)+s.fA*np.cos(t)+s.fB*np.sin(2*t)
def run(s,row,y0=None,force=True,n=None):
    tau=s.tau;n=n or s.n
    c=sl.cho_factor(np.eye(s.M.shape[1])+tau/2*s.AM);MZ=s.M.T @ s.Z
    y=s.Z.T @ w(s,0) if y0 is None else y0.copy()
    if row=="C":
        lam,Q=np.linalg.eigh(s.AM);y=y+s.h**4*Q[:,-1]
    Y=[y]
    for k in range(n):
        r=MZ @ y+(tau/2*(s.M.T @ F(s,(k+.5)*tau)) if force else 0)
        y=2*MZ.T @ sl.cho_solve(c,r)-y;Y.append(y)
    return np.array(Y)
def errs(s,Y): return np.array([Y[k]-s.Z.T @ w(s,k*s.tau) for k in range(len(Y))])
def hm1(s,e):  # sum tau <d_n,phi_n>, phi in H1_0: e_1..e_N の側、|phi'| = sum |phi_n-phi_{n-1}|^2/tau, phi_{-1}=phi_N=0
    return np.sqrt(s.tau*((e-e.mean(0))**2).sum())
def norms(s,e):
    d=np.diff(e,axis=0)/s.tau
    DZ=s.D @ s.Z;G=np.eye(s.Z.shape[1])+DZ.T @ DZ
    l2=np.linalg.norm(d,axis=1);L=np.linalg.cholesky(G);vp=np.linalg.norm(sl.solve_triangular(L,d.T,lower=True),axis=0)
    return dict(e=np.linalg.norm(e,axis=1).max(),maxL2=l2.max(),lastL2=l2[-1],L2L2=np.sqrt(s.tau*(l2**2).sum()),maxV=vp.max(),Hm1=hm1(s,e))
def parts(s):
    I=np.eye(s.M.shape[1]);T=np.linalg.inv(I+s.tau/2*s.AM);MZ=s.M.T @ s.Z;B=MZ.T @ T @ MZ
    return T,MZ,B
def g_parts(s,k):
    T,MZ,B=s.pp;tau=s.tau;w0,w1=w(s,k*tau),w(s,(k+1)*tau);wm=(w0+w1)/2
    Gn=w0-s.Z @ (s.Z.T @ w0);Gm=wm-s.M @ (s.M.T @ wm)
    gx=lambda t:s.gA*np.cos(t)+s.gB*np.sin(2*t)
    dGm=(gx(k*tau)+gx((k+1)*tau))/2-s.D @ (s.M @ (s.M.T @ wm))     # ((1-P_M)w_m)' の DG 成分
    l1=NU*(s.D @ s.M).T @ dGm
    Aw=lambda t:s.fA*np.cos(t)+s.fB*np.sin(2*t)
    s2=F(s,(k+.5)*tau)-(w1-w0)/tau-(Aw(k*tau)+Aw((k+1)*tau))/2
    g1=-2*MZ.T @ (T @ (s.M.T @ Gn))-2*s.Z.T @ Gm+tau*MZ.T @ (T @ l1)
    return g1,tau*MZ.T @ (T @ (s.M.T @ s2)),Gn,Gm,np.sqrt(NU)*np.linalg.norm(dGm)
def tools():
    ok=True
    def pr(n,v,l):
        nonlocal ok;g=v<=l;ok&=bool(g);print(f"{n}: {v:.2e} (線 {l:.0e}) {'OK' if g else 'NG'}")
    s=setup("A",12);lam,Q=np.linalg.eigh(s.AM);j=len(lam)//2;z=s.tau*lam[j]
    Y=run(s,"A",Q[:,j],False,20);R=((1-z/2)/(1+z/2))**np.arange(21);pr("T1",np.abs(Y @ Q[:,j]-R).max(),1e-10)
    s=setup("B",12);Y=run(s,"B");X=Y-(Y @ (s.Z.T @ s.M)) @ (s.M.T @ s.Z)
    q=np.linalg.norm(X[0]);pr("T2",np.abs(X-X[0]*((-1.)**np.arange(len(X)))[:,None]).max()/q,1e-9)
    s=setup("E",12);e=errs(s,run(s,"E"));s.pp=parts(s);B=s.pp[2];S=2*B-np.eye(len(B));x=e[0].copy();m=0;r=0
    lam,U=np.linalg.eigh(np.eye(len(B))-B)
    for k in range(s.n):
        g1,g2,Gn,Gm,e1=g_parts(s,k);x=S @ x+g1+g2;m=max(m,np.linalg.norm(x-e[k+1]))
        gam=np.linalg.norm((U.T @ g1)/np.sqrt(np.maximum(lam,1e-14)));r=max(r,gam/(2*np.linalg.norm(Gn)+2*np.linalg.norm(Gm)+np.sqrt(2*s.tau)*e1))
    pr("T3",m/np.linalg.norm(e,axis=1).max(),1e-6);pr("T6 比",r,1.0);print("  E の K の固有値",lam[0],lam[-1])
    n=len(e)-1;d=np.diff(e,axis=0)
    # 双対：phi_{-1}=0 と phi_N=0 を置き、phi_0..phi_{N-1} 自由
    L=(2*np.eye(n)-np.eye(n,k=1)-np.eye(n,k=-1))/s.tau
    dual=np.sqrt((d*np.linalg.solve(L,d)).sum());pr("T4",abs(dual/hm1(s,e)-1),1e-8)
    e2=errs(setup("E",12,14),run(setup("E",12,14),"E"));s1=setup("E",12);s3=setup("E",12,14)
    pr("T5",np.abs(e @ s1.Z.T-e2 @ s3.Z.T).max()/np.abs(e).max(),1e-5)
    print("tools","ALL OK" if ok else "FAILED")
if __name__=="__main__":
    if "--tools" in sys.argv: tools();sys.exit()
    out={}
    for row in"ABCDEF":
        R=[]
        for N in(12,24,48,96):
            s=setup(row,N);r=norms(s,errs(s,run(s,row)));b=np.linalg.eigvalsh(parts(s)[2]);r["beta"]=b[0];r["N"]=N
            if row in"BF":
                y0=s.Z.T @ w(s,0);r["alt"]=2*np.linalg.norm(y0-s.Z.T @ (s.M @ (s.M.T @ (s.Z @ y0))))/s.tau
            R.append(r)
        out[row]=R;print("==",row)
        for k in R[0]:
            if k=="N":continue
            v=[x[k] for x in R];print(f"  {k:7s}",*[f"{x:.3e}" for x in v]," 傾き",*([f"{np.log2(v[i]/v[i+1]):.2f}" for i in range(3)] if min(v)>0 else ["-"]))
    json.dump(out,open("m1.json","w"),default=float,indent=1)
