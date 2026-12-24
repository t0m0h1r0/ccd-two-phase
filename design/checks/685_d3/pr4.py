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
    th=P2/NC; CX,CY=[float(t) for t in os.environ.get("CC",".31,.17").split(",")]; c=(.5+CX*h)+1j*(.5+CY*h)+.25*np.exp(1j*th*np.arange(NC))/phihat(th)[0].real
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
        if os.environ.get('RX') and ph=='H':
            e=u-A @ (cf*kr*np.sign(k)); n_=len(X); j0=round(c.imag.mean()*N); i0=int(np.floor(c.real.max()*N))
            print('右端の割合 %.3f'%(c.real.max()*N-i0), 'NC',NC)
            for j in range(j0-3,j0+4):
                for ii_ in (i0-1,i0):
                    m=(np.floor(X*N)==ii_)&(np.floor(Y*N)==j)
                    if m.any():
                        ee=np.hypot(e[:n_][m],e[n_:][m])*N**5; print('  セル',ii_-i0,j-j0,'面積 %.2e 最大|e|N^5 %.3f 二乗和の根N^6 %.3f'%(q[m].sum()*N*N,ee.max(),(q[m] @ ee**2)**.5*N),end=';')
            print()
            for j in range(j0-2,j0+3):
                r=[]
                for p in range(-4,3):
                    t=((i0+p)%N,j%N)
                    if t in S.ext_rows['H'][1]: r.append((p,'外',int(round(sum(abs(v) for _,v in S.ext_rows['H'][1][t]))),sorted({(a[0]-i0) for a,_ in S.ext_rows['H'][1][t]})[:1], sorted({a[1]-j0 for a,_ in S.ext_rows['H'][1][t]})))
                    elif t in S.nodes['H']: r.append((p,'内'))
                print('  行',j-j0,r)
        if os.environ.get('LOC'):
            e=u-A @ (cf*kr*np.sign(k)); n_=len(X); ce=W[:n_]*(e[:n_]**2+e[n_:]**2); key=np.floor(X*N).astype(int)*N+np.floor(Y*N).astype(int); t_=np.bincount(key,ce,N*N); od=np.argsort(-t_)[:6]; cut=set(S.cut)
            lam=lambda j:sum(abs(v) for _,v in S.ext_rows[ph][1][j]) if j in S.ext_rows[ph][1] else 1.
            print(ph,'上位6セルの割合 %.3f'%(t_[od].sum()/t_.sum()),[( divmod(int(i),N),round(t_[i]/t_.sum(),3),(divmod(int(i),N) in cut),round(max(lam(((divmod(int(i),N)[0]+p)%N,(divmod(int(i),N)[1]+q)%N)) for p in range(-2,4) for q in range(-2,4) if ((divmod(int(i),N)[0]+p)%N,(divmod(int(i),N)[1]+q)%N) in S.nodes[ph]))) for i in od])
        if tool:
            i=np.array([(0,0) if n is None else n for n in nod],float); z=np.array([n is None for n in nod]); ii=((i-N/2)/N); cq=ii[:,0]**1*1.0; cq[z]=0
            # ψ の係数が 1 次式 j → 速度は一定
            v=A @ cq; print(ph,'k/倍率 %.6f'%(k/kr),'1次式の速度のばらつき %.1e'%(np.ptp(v[len(X):])/abs(v).max()),'S の元の残り %.1e'%(norms(cf,A @ cf)[1]/norms(cf,A @ cf)[2]),'内の数',len(cols),'節点の数',nd)
    print(os.environ.get("CC",""),info["H"]["lam_max"],info["L"]["lam_max"],N,{p:'%.4e %.4e'%out[p] for p in out},'MB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,flush=True); return out
main('--t' in sys.argv)
