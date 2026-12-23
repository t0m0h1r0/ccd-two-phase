"""研究 #700 16.6 の 1(a)（C）：移流の対 ⟨w·∇g, v⟩、g=curl(ψ−Πψ)（Π＝CCD の節点の補間）、v=curl χ（頂点の双 1 次の全て）。
sup/‖v‖_{L²}。周期の一様な格子・界面なし。"""
import numpy as np
exec(open(__file__.replace('685_q1_advect','685_q1_vertex')).read().split('def run(')[0])
def run(N,var):
    h=1.0/N; g,w=np.polynomial.legendre.leggauss(8); t=(g+1)/2; w=w/2
    Iq={d:interp('ccd',N,t,d) for d in (0,1,2)}; xn=np.arange(N)*h; F=psi(xn[:,None],xn[None,:],0,0)
    q=(xn[:,None]+t[None,:]*h).ravel(); W=np.tile(w*h,N)
    eta={(a,b):psi(q[:,None],q[None,:],a,b)-Iq[a] @ F @ Iq[b].T for a,b in ((2,0),(1,1),(0,2))}
    w1=1+0*q[:,None]*q[None,:]; w2=0.3*w1
    if var: w1=1+0.5*np.sin(P2*q[None,:]); w1=w1*np.ones((len(q),1)); w2=0.3+0.4*np.sin(P2*q[:,None])*np.ones((1,len(q)))
    # w·∇g：g_x=η_y, g_y=−η_x
    ax=w1*eta[(1,1)]+w2*eta[(0,2)]; ay=-(w1*eta[(2,0)]+w2*eta[(1,1)])
    L=np.zeros((len(q),N)); D=np.zeros((len(q),N)); m=len(t)
    for c in range(N):
        L[c*m:(c+1)*m,c]=1-t; L[c*m:(c+1)*m,(c+1)%N]=t; D[c*m:(c+1)*m,c]=-1/h; D[c*m:(c+1)*m,(c+1)%N]=1/h
    WW=W[:,None]*W[None,:]
    f=(L.T @ (WW*ax) @ D - D.T @ (WW*ay) @ L).reshape(-1)        # v_x=χ_y, v_y=−χ_x
    M=(L.T*W) @ L; K=(D.T*W) @ D; G=np.kron(M,K)+np.kron(K,M)
    ew,ev=np.linalg.eigh(G); k=ew>1e-10*ew[-1]; z=ev[:,k].T @ f
    return np.sqrt(np.sum(z**2/ew[k]))
for var in (False,True):
    prev=None
    for N in (8,16,32,48):
        s=run(N,var); line=f"w {'variable' if var else 'const'} N={N}: {s:.3e}"
        if prev: line+=f"  slope {np.log(prev[1]/s)/np.log(N/prev[0]):.2f}"
        print(line,flush=True); prev=(N,s)
