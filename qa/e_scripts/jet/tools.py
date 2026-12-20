from gal3 import *
import gal as g0
ok=True
def row(n,c,d):
    global ok; ok&=bool(c); print(("PASS " if c else "FAIL ")+n+" : "+d,flush=True)
# J1 CCD symbol-built jets == library-built ring D (s3.Ring)
from s3 import Ring
N=32; R=Ring(N); V=VS(N,3,(0.25/N,0.25/N+0.5),"CCD")
row("J1 CCD jets from symbol == library Ring.D",np.abs(V.D-R.D).max()<=1e-10,"max=%.1e"%np.abs(V.D-R.D).max())
# J2 jet orders on u=sin(6 pi x): z1,z2 errors order ~6 for all schemes ; constants
for s in ("CCD","Pade6","Exp6"):
    errs=[]
    for Nn in (32,64,128):
        Z1,Z2=jets(Nn,s); x=np.arange(Nn)/Nn; u=np.sin(6*np.pi*x)*0+np.sin(2*np.pi*3*x)
        z1=(6*np.pi)/Nn*np.cos(2*np.pi*3*x)*1.0 ; errs.append(np.abs(Z1 @ u-z1).max())
    sl=[np.log2(errs[i]/errs[i+1]) for i in range(2)]
    row("J2 %s 1st-derivative jet order 7 (z1=h u', 6th-order derivative) & Z1*1=0,Z2*1=0"%s,all(abs(q-7)<=0.4 for q in sl) and np.abs(jets(32,s)[0] @ np.ones(32)).max()<1e-12 and np.abs(jets(32,s)[1] @ np.ones(32)).max()<1e-12,"slopes=%s"%["%.2f"%q for q in sl])
# J3 CCD naive-chi space (bfun) vs direct local chi_hat (gal.py): same Galerkin E within 20% (tests 2,3; N=32,64,128)
import gal
def direct_E(N,test):
    import importlib
    h=1/N; Vd=gal.VG(N,3,(0.25*h,0.25*h+0.5)); xq,wq=quad(Vd.breaks()); P,dP=Vd.eval(xq); xi=(xq-0.25*h)%1; mu=mu_of(xi)
    K=(dP*(mu*wq)[:,None]).T @ dP
    cs=cmp5.Case(N,0.25); u_ex=cmp5.exact(cs,test)[0]
    fq=4*np.pi*np.sin(4*np.pi*xi) if test==2 else -4*np.pi*np.cos(4*np.pi*xi)+4*np.pi*np.sin(4*np.pi*xi)
    rhs=(P*(wq*fq)[:,None]).sum(0); xn=np.arange(N)*h; Pn,_=Vd.eval(xn+1e-12*h); rowc=Pn.mean(0); nd=Vd.nd
    A=np.zeros((nd+1,nd+1)); A[:nd,:nd]=K; A[:nd,nd]=rowc; A[nd,:nd]=rowc
    c=np.linalg.solve(A,np.concatenate([rhs,[0.0]]))[:nd]; uh=Pn @ c
    return float(np.abs((uh-uh.mean())-(u_ex-u_ex.mean())).max())
for test in (2,3):
    r=[]
    for N in (32,64,128):
        a=solve(N,"CCD",test)['E']; b=direct_E(N,test); r.append((N,a,b,abs(a-b)/b))
    row("J3 CCD naive-chi vs direct-chi E test %d (<=20%%)"%test,all(x[3]<=0.2 for x in r),str(["N=%d naive=%.2e direct=%.2e rel=%.2f"%x for x in r]))
print("ALL PASS" if ok else "SOME FAIL")
