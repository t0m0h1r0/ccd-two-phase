from gal import *
import json
EPS=2.2e-16; Ns=(32,64,128,256); al=0.25
def run(N,m,test,mode):
    h=1.0/N; ints=(al*h,al*h+0.5); V=VG(N,m,ints)
    xq,wq=quad(V.breaks()); P,dP=V.eval(xq); xi=(xq-al*h)%1.0; mu=mu_of(xi)
    K=(dP*(mu*wq)[:,None]).T @ dP
    cs=cmp5.Case(N,al); u_ex,fn,_=cmp5.exact(cs,test)       # fn = nodal f at x_i
    if mode=="exact":
        fq=4*np.pi*np.sin(4*np.pi*xi) if test==2 else -4*np.pi*np.cos(4*np.pi*xi)+4*np.pi*np.sin(4*np.pi*xi)
    else:                                                    # I_h f = sum_i f(x_i) phi_i  (CCD reconstruction of nodal f)
        fq=P[:,:N] @ fn
    rhs=(P*(wq*fq)[:,None]).sum(0)
    xn=np.arange(N)*h; Pn,_=V.eval(xn+1e-12*h); rowc=Pn.mean(0); nd=V.nd
    A=np.zeros((nd+1,nd+1)); A[:nd,:nd]=K; A[:nd,nd]=rowc; A[nd,:nd]=rowc
    c=np.linalg.solve(A,np.concatenate([rhs,[0.0]]))[:nd]
    uh=Pn @ c; E=float(np.abs((uh-uh.mean())-(u_ex-u_ex.mean())).max())
    dg=np.sqrt(np.diag(K)); Ks=K/np.outer(dg,dg); ev=np.sort(np.linalg.eigvalsh((Ks+Ks.T)/2)); pos=ev[ev>1e-9*ev.max()]; cond=float(ev.max()/pos.min())
    return E,10*EPS*cond*float(np.abs(u_ex-u_ex.mean()).max())
for mode in ("exact","interp"):
    for test in (2,3):
        r=[run(N,3,test,mode) for N in Ns]; E=[x[0] for x in r]
        print(mode,"t%d"%test,"E",["%.2e"%x for x in E],"slopes",["%.2f"%np.log2(E[i]/E[i+1]) for i in range(3)],"floor256 %.1e"%r[-1][1],flush=True)
