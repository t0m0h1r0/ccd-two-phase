"""研究 #482：d_L の上界 min_mu ||grad H_L(q-mu)||（円の上の H^{1/2}）と、重力の荷重の 3 つの形の比べ（C、代用の S。482_nc_check.py を読み込む）。"""
import importlib.util, numpy as np
from scipy.linalg import svd
s=importlib.util.spec_from_file_location("m",__file__.replace("482_nc_gravity","482_nc_check")); m=importlib.util.module_from_spec(s); s.loader.exec_module(m)
P=2*np.pi
# upper bound min_mu ||grad H(q-mu)|| on the circle (H^{1/2} seminorm, quintic periodic spline)
th=P*np.arange(4096)/4096; f=m.q(m.CX+m.R*np.cos(th),m.CY+m.R*np.sin(th))
k=np.fft.fftfreq(4096,1/4096); W=np.sqrt(P*np.abs(k))
def bound(Nc):
    A=np.array([sum(np.where(np.abs(th*Nc/P-j+Nc*w)<3,m.bspline5(th*Nc/P-j+Nc*w)[0],0) for w in (-1,0,1)) for j in range(Nc)]).T
    FA=np.fft.fft(A,axis=0)/4096; Ff=np.fft.fft(f)/4096
    M=W[:,None]*FA; b=W*Ff
    Qb=np.linalg.qr(np.column_stack([np.ones(Nc),np.eye(Nc)[:,:-1]]))[0][:,1:]; M=M@Qb
    mu=np.linalg.lstsq(np.vstack([M.real,M.imag]),np.concatenate([b.real,b.imag]),rcond=1e-12)[0]
    return np.linalg.norm(M@mu-b)*np.sqrt(2) if False else np.sqrt(np.sum(np.abs(M@mu-b)**2))
# norm check: f=cos(theta) has ||grad H f||^2 = pi
assert abs(np.sum(P*np.abs(k)*np.abs(np.fft.fft(np.cos(th))/4096)**2)-np.pi)<1e-12
for Nc in (16,32,48,64,96): print("bound",Nc,f"{bound(Nc):.3e}")
N=32
M_,F=m.assemble(N,lambda x,y:(0*x,0*x)); T=[m.whiten(M_[0],1e-12),m.whiten(M_[1],1e-12)]
def solve(Nc,r,form):
    Bn,_,load=m.curve(N,Nc,False)
    Qc=np.linalg.qr(np.column_stack([np.ones(Nc),np.eye(Nc)[:,:-1]]))[0][:,1:]
    B=Qc.T@Bn
    rl,rh=1.0,r
    cl,ch={"volume":(rl*load,-rh*load),"heavy":(0*load,-(rh-rl)*load),"light":((rl-rh)*load,0*load)}[form]
    C=np.hstack([B@T[0]/np.sqrt(rl),-B@T[1]/np.sqrt(rh)])
    U,sv,Vt=svd(C,full_matrices=False)
    d=np.concatenate([T[0].T@cl/np.sqrt(rl),T[1].T@ch/np.sqrt(rh)])
    a=d-Vt.T@(Vt@d); n0=T[0].shape[1]
    return a[:n0]/np.sqrt(rl), a[n0:]/np.sqrt(rh)
for form in ("volume","heavy","light"):
    for r in (1.0,1e3,1e6):
        ref=solve(96,r,form)
        line=f"{form:6s} r={r:.0e} |u_L(96)|={np.linalg.norm(ref[0]):.3e}"
        for Nc in (16,32,48):
            u=solve(Nc,r,form)
            line+=f" | Nc={Nc} dL={np.linalg.norm(u[0]-ref[0]):.2e} dH={np.linalg.norm(u[1]-ref[1]):.2e}"
        print(line)
