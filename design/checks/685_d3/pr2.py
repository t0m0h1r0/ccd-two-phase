import os
import os,sys; sys.dont_write_bytecode=True
import numpy as np, resource
sys.path.insert(0,os.environ.get('CREST_A','.')+'/scratch-r2'); import r3g as G
R=G.R; N=G.N; NC=G.NC; h=1/N; from t4 import phi
from curve import phihat
P2=2*np.pi
import scipy.sparse as sps
def lam_(g,b):
    d=1/np.sqrt(np.diag(g)); w,v=np.linalg.eigh(d[:,None]*g*d); k=w>1e-11*w[-1]; q=v.T @ (d*b); return d*(v[:,k] @ (q[k]/w[k]))
def main(tool=False):
    th=P2/NC; c=(.5+.31*h)+1j*(.5+.17*h)+.25*np.exp(1j*th*np.arange(NC))/phihat(th)[0].real
    S=R.Space(c,N,{'L':1.,'H':1.},ngc=int(os.environ.get('NG','16'))); E,info=R.build_ext(S,1); E=np.asarray(E.todense() if hasattr(E,'todense') else E); out={}
    # 周期の補間の係数（節点の値 8/15,2/9,1/90 の逆）
    x=np.arange(N)*h; psi=lambda X,Y:np.cos(P2*X+.3)*np.cos(P2*Y)/P2
    sy=8/15+4/9*np.cos(P2*np.arange(N)/N)+2/90*np.cos(2*P2*np.arange(N)/N); co=np.fft.ifft2(np.fft.fft2(psi(*np.meshgrid(x,x,indexing='ij')))/sy[:,None]/sy[None,:]).real
    for ph in 'LH':
        X,Y,q=S.pts[ph]; B=G.bmat(S,ph,X,Y)[0]; W=np.tile(q,2); o=S.off[ph]; nd=len(S.nodes[ph])
        ci=S.ext_rows[ph][0]; keys=sorted(ci,key=lambda t:ci[t]); nod=[None if t[0]=='const' else t for t in keys]; cols=[ci[t] for t in keys]; Ep=E[:,cols]
        A=(B @ sps.csr_matrix(Ep)).tocsr(); g=(A.T @ A.multiply(W[:,None]).tocsr()).toarray()
        def norms(cf,u):
            e=u-A @ cf; y=lam_(g,A.T @ (W*e)); return float(np.sqrt(W @ e**2)),float(np.sqrt(W @ (A @ y)**2)),float(np.sqrt(W @ u**2))
        cf=np.array([0. if n is None else co[n[0]%N,n[1]%N] for n in nod]); u=np.concatenate([-np.cos(P2*X+.3)*np.sin(P2*Y),np.sin(P2*X+.3)*np.cos(P2*Y)])
        k=float((A @ cf*W) @ u/((A @ cf*W) @ (A @ cf))); kr=min((1.,h,1/h),key=lambda t:abs(np.log(abs(k)/t))); a,b,n0=norms(cf*kr*np.sign(k),u); out[ph]=(a,b)
        if tool:
            i=np.array([(0,0) if n is None else n for n in nod],float); z=np.array([n is None for n in nod]); ii=((i-N/2)/N); cq=ii[:,0]**1*1.0; cq[z]=0
            # ψ の係数が 1 次式 j → 速度は一定
            v=A @ cq; print(ph,'k/倍率 %.6f'%(k/kr),'1次式の速度のばらつき %.1e'%(np.ptp(v[len(X):])/abs(v).max()),'S の元の残り %.1e'%(norms(cf,A @ cf)[1]/norms(cf,A @ cf)[2]),'内の数',len(cols),'節点の数',nd)
    print(N,{p:'%.4e %.4e'%out[p] for p in out},'MB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,flush=True); return out
main('--t' in sys.argv)
