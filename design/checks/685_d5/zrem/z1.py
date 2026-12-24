import numpy as np, scipy.linalg as sl
N=10; G=8; gx,gw=np.polynomial.legendre.leggauss(G); gx=(gx+1)/2; gw=gw/2; m=2
def B(x):  # Hermite C1 cubic, periodic, dof 2N, at points x
    x=np.mod(x,N); k=np.minimum(np.floor(x).astype(int),N-1); t=x-k; M=np.zeros((len(x),2*N)); i=np.arange(len(x)); k1=(k+1)%N
    M[i,2*k]+=1-3*t**2+2*t**3; M[i,2*k+1]+=t-2*t**2+t**3; M[i,2*k1]+=3*t**2-2*t**3; M[i,2*k1+1]+=t**3-t**2; return M
def quad(a,b): return a+(b-a)*gx,(b-a)*gw
def maxgen(A,C):  # sup x'Ax/x'Cx on range of C
    w,V=np.linalg.eigh(C); keep=w>1e-9*w.max(); T=V[:,keep]/np.sqrt(w[keep]); nul=V[:,~keep]
    leak=np.abs(A@nul).max() if nul.size else 0
    return np.linalg.eigvalsh(T.T@A@T)[-1],leak
def build(D,pair=True):
    def ev(x):  # columns: (a dofs, b dofs) -> z at new-coordinate x ; also a
        a=B(x-(D/2 if pair else D)); b=B(x-D)
        return np.hstack([2*a,-b]) , np.hstack([a,0*b])
    xj=np.concatenate([quad(k,k+1)[0] for k in range(N)]); mj=np.tile(gw,N)
    Zj,Aj=ev(xj); xi=xj+D; Zi,Ai=ev(xi); Mold=Zi.T@(mj[:,None]*Zi)
    pieces=[]
    for k in range(N):   # new cell k = [k,k+D] (old k-1) + [k+D,k+1] (old k)
        if D>0:
            for (l,r,o) in [(k,k+D,k-1),(k+D,k+1,k)]: pieces.append((k,o%N)+quad(l,r))
        else: pieces.append((k,k)+quad(k,k+1))
    Ks=[]
    for side in (0,1):
        for k in range(N):
            c=k+.5+(D if side==0 else 0); X=[];W=[];
            q=(xi[k*G:(k+1)*G],mj[k*G:(k+1)*G]) if side==0 else (xj[k*G:(k+1)*G],-mj[k*G:(k+1)*G])
            X.append(q[0]);W.append(q[1])
            for (n,o,x,w) in pieces:
                if (o if side==0 else n)==k:
                    X.append(x);W.append(-w if side==0 else w)
            X=np.concatenate(X);W=np.concatenate(W); X=c+np.mod(X-c+N/2,N)-N/2
            cells=[(k+s)%N for s in(-2,-1,0,1,2)]; idx=np.concatenate([np.arange(j*G,(j+1)*G) for j in cells])
            xp=c+np.mod(xj[idx]-c+N/2,N)-N/2; wp=mj[idx]
            V=np.vander((xp-c),m+1,increasing=True); L=np.linalg.cholesky(V.T@(wp[:,None]*V)); Q=np.linalg.solve(L,V.T).T
            QX=np.linalg.solve(L,np.vander(X-c,m+1,increasing=True).T).T
            Ks.append((X,W,idx,wp,Q,QX))
    return ev,Zj,Aj,mj,Mold,Ks
def run(D,pair=True,theta=None):
    ev,Zj,Aj,mj,Mold,Ks=build(D,pair); n=Zj.shape[1]; R=Zj.copy(); mus=[];gs=[];leak=0
    if not pair: # single space: z = b only
        S=np.vstack([np.zeros((2*N,2*N)),np.eye(2*N)])
    else: S=np.eye(n)
    for X,W,idx,wp,Q,QX in Ks:
        zX=ev(X)[0]@S; zP=Zj[idx]@S; aP=Aj[idx]@S
        cz=Q.T@(wp[:,None]*zP); ca=Q.T@(wp[:,None]*aP); rP=zP-Q@cz; raP=aP-Q@ca; rX=zX-QX@cz
        Cz=rP.T@(wp[:,None]*rP); Ca=raP.T@(wp[:,None]*raP)
        q1=-rX.T@(W[:,None]*rX); l=QX.T@(W[:,None]*rX); den=Cz+Ca
        a1,k1=maxgen((q1+q1.T)/2,den); a2,k2=maxgen(l.T@l,den); leak=max(leak,k1,k2)
        mus.append(max(0,a1,np.sqrt(max(a2,0)))); gs.append((idx,wp,Q,QX,W,X,Cz,Ca))
    th=2*np.array(mus) if theta is None else theta
    R=Zj@S
    for (idx,wp,Q,QX,W,X,Cz,Ca) in gs:
        zX=ev(X)[0]@S; zb=(Q[:,:1].T@(wp[:,None]*(Zj[idx]@S)))*Q[0,0]
        co=QX.T@(W[:,None]*zX)-(QX.T@W)[:,None]@zb
        R[idx]+=Q@co
    T=np.zeros_like(R); pt=np.zeros(len(mj))
    for t,(idx,wp,Q,QX,W,X,Cz,Ca) in zip(th,gs):
        pt[idx]+=t; T[idx]+=t*(R[idx]-Q@(Q.T@(wp[:,None]*R[idx])))
    R=R-T; Dl=R.T@(mj[:,None]*R)-S.T@Mold@S
    return np.array(mus),pt.max(),(Dl+Dl.T)/2,gs,leak
if __name__=='__main__':
    for D in (0.,.04,.02,.01,.005):
        mz,cl,Dl,gs,lk=run(D); m1,cl1,D1,_,lk1=run(D,False)
        A=sum(x*g[7] for x,g in zip(mz,gs)); mx=lambda M:np.linalg.eigvalsh(M)[-1]
        dl2=run(D,True,2*m1)[2]; A1=sum(x*g[7] for x,g in zip(m1,gs))
        eff=lambda Dl,A:maxgen(Dl,A+1e-30*np.eye(len(A)))[0] if D>0 else 0
        print('D',D,'mu %.3e muz %.3e ratio %.2f'%(m1.max(),mz.max(),mz.max()/max(m1.max(),1e-300)),'sum th: %.2e / %.2e'%(cl1,cl),
          '| single %.1e'%mx(D1),'| raw %.2e'%mx(Dl),'1.39: %.1e'%mx(Dl-1.39*A),'.01: %.1e'%mx(Dl-.01*A),'| th=2mu 1.39muz: %.1e'%mx(dl2-1.39*A),'leak %.0e %.0e'%(lk,lk1))
