import sys; sys.path.insert(0,"EXT_A/scratch-ba"); sys.dont_write_bytecode=True
import numpy as np, scipy.linalg as sl; from ba import S1
g,w=np.polynomial.legendre.leggauss(8); g=(g+1)/2; w=w/2
def ph(x,d=0):
    j=np.floor(x).astype(int); V=S1((x-j).ravel(),d).reshape(x.shape+(6,)); o=np.zeros_like(x)
    for a in range(6): o=np.where(j==-(a-2),V[...,a],o)
    return o
class C:
    def __init__(s,n): s.n=n; e=np.arange(2*n)/2; s.t=(e[:,None]+g/2).ravel(); s.W=np.tile(w/2,2*n); s.P=s.B(s.t); s.P1=s.B(s.t,1); s.P2=s.B(s.t,2); s.M=s.B(s.t-.5); s.G=(s.P*s.W) @ s.P.T
    def B(s,x,d=0): n=s.n; return np.array([ph((x-m+n/2)%n-n/2,d) for m in range(n)])
def make(kind,q):
    f={"circle":lambda t:np.exp(1j*t),"ellipse":lambda t:1.25*np.cos(t)+.8j*np.sin(t),"3,.1":lambda t:(1+.1*np.cos(3*t))*np.exp(1j*t)}[kind]
    n=q.n; T=np.linspace(0,2*np.pi,20001); z=f(T); L=np.r_[0,np.cumsum(np.abs(np.diff(z)))]; t=np.interp(np.arange(n)*L[-1]/n,L,T); A=np.array([ph((np.arange(n)-m+n/2)%n-n/2) for m in range(n)]).T
    c=np.linalg.solve(A,f(t)); return c
def rows(q,c,p=None,shift=True):
    X1=c @ q.P1; sp=np.abs(X1); T=X1/sp; N=-1j*T; Pw=q.P if p is None else q.B(p%q.n)
    R1=np.concatenate([(Pw*q.W*sp*N.real) @ q.P.T,(Pw*q.W*sp*N.imag) @ q.P.T],1)
    R2=np.concatenate([((q.W*X1.real) @ q.P.T)[None],((q.W*X1.imag) @ q.P.T)[None]],1); mu=q.M if shift else q.P; D=mu-np.roll(mu,-1,0)
    R3=np.concatenate([(D*q.W*X1.real) @ q.P1.T,(D*q.W*X1.imag) @ q.P1.T],1); return R1,R2,R3,sp
def cinv(q,c,p=None,shift=True):
    R1,R2,R3,sp=rows(q,c,p,shift); h=sp.mean(); n=q.n; B=np.vstack([R1/h,R2/h**2/np.sqrt(n),R3/h**2]); r=np.vstack([sl.cholesky(q.G,lower=True),np.zeros((n+1,n))])   # rhs = L z, |z|=|f_r| in dsigma L2
    s=np.linalg.svd(B,compute_uv=False); K=np.linalg.lstsq(B,r,rcond=1e-13)[0]; H=np.block([[q.G,0*q.G],[0*q.G,q.G]]); return float(np.sqrt(np.linalg.eigvalsh(K.T @ H @ K)[-1])),float(s[-1]/s[0]),float(np.abs(B @ K-r).max())
def psi(eps,k):
    def f(z):
        x,y=z.real,z.imag; ux=lambda: None; a=.5*np.cos(1.1*x+.3)*np.cos(.9*y-.2); vx=-(-.5*np.sin(1.1*x+.3)*1.1*np.sin(.9*y-.2)/.9); u=a; v=vx
        ph_=k*(.8*x+.6*y); return u+eps*.6*np.cos(ph_)+1j*(v-eps*.8*np.cos(ph_))
    return f
def proj(q,cr,z,p):      # foot on reference curve: parameter p, normal offset
    for _ in range(30):
        X,X1,X2=(cr @ q.B(p%q.n,d) for d in (0,1,2)); d=X-z; dp=(np.conj(d)*X1).real/(np.abs(X1)**2+(np.conj(d)*X2).real); p=p-dp
        if np.abs(dp).max()<1e-14: break
    X,X1,X2=(cr @ q.B(p%q.n,d) for d in (0,1,2)); sp=np.abs(X1); N=-1j*X1/sp; return p,(np.conj(N)*(z-X)).real,sp,(np.conj(X1)*X2).imag/sp**3
def mom(q,cr,z,p0):
    p,e,sp,k=proj(q,cr,z,p0.copy()); A=sp*(e+k*e*e/2); per=(p-q.t).reshape(-1,len(g)); xx=np.vander(g*.5,len(g),increasing=True); dx=np.vander(g*.5,len(g),increasing=True)*0
    for i in range(1,len(g)): dx[:,i]=i*(g*.5)**(i-1)
    dp=1+(per @ np.linalg.solve(xx,np.eye(len(g))).T @ dx.T).ravel(); return (q.B(p%q.n)*q.W*A*dp).sum(1),p
def nonlinear(q,c0,eps):
    n=q.n; c0=c0*1.0; L=np.abs(c0 @ q.P1).mean(); h=L/1.57; tau=1.8*h*h; f=psi(eps,2*np.pi/(2.5*L))
    def K(c,v): R1,R2,R3,sp=rows(q,c); B=np.vstack([R1,R2,R3]); X1=c @ q.P1; N=-1j*X1; r=np.r_[(q.P*q.W*(np.conj(N)*v).real).sum(1),(q.W*(np.conj(X1)*v).real).sum(),np.zeros(n)]; s=np.linalg.lstsq(B,r,rcond=1e-13)[0]; return s[:n]+1j*s[n:],B
    cm=c0+tau/2*K(c0,f(c0 @ q.P))[0]; kv,B=K(cm,f(cm @ q.P)); c1=c0+tau*kv; z0=c0 @ q.P; z=z0.copy()
    for _ in range(100): z=z0+tau*f((z0+z)/2)
    S,_=mom(q,cm,z,q.t); d=np.zeros(n,complex); r=[]; ps=0
    for it in range(12):
        m,p=mom(q,cm,(c1+d) @ q.P,q.t); ps=np.abs(p-q.t).max(); R=S-m; r.append(np.abs(R).max())
        if r[-1]<1e-15: break
        s=np.linalg.lstsq(B,np.r_[R,np.zeros(n+1)],rcond=1e-13)[0]; d=d+s[:n]+1j*s[n:]
    return dict(resid=["%.1e"%a for a in r],delta_max=float(np.abs(d @ q.P).max()),tau3=tau**3,slip=float(ps))
if __name__=="__main__":
    for kd in ("circle","ellipse","3,.1"):
        for n in (16,32,64,128,256):
            q=C(n); c=make(kd,q); a=cinv(q,c); o=[a[0]]
            for amp in (.05,.2,.5): o+= [cinv(q,c,q.t+amp*np.sin(2*np.pi*q.t/n))[0],cinv(q,c,q.t+amp*np.sin(2*np.pi*q.t*round(.45*n)/n))[0]]
            u=cinv(q,c,None,False); print(kd,n,"C_inv %.3f"%a[0],"smin/smax %.1e resid %.0e"%a[1:],"shifted (slow,fast) .05/.2/.5:",np.round(o[1:],3),"unshifted mu C_inv %.2e resid %.0e"%(u[0],u[2]),flush=True)
    for kd in ("ellipse","3,.1"):
        for eps in (0,1e-3):
            D=[]
            for n in (32,64,128): q=C(n); r=nonlinear(q,make(kd,q),eps); D.append(r["delta_max"]); print(kd,"eps",eps,n,r,flush=True)
            print("   exponents",np.log2(np.array(D[:-1])/D[1:]))
