import numpy as np, mpmath as mp
rng=np.random.default_rng(3); nm=lambda X:np.linalg.norm(X,2)
def build(A,B,C,D): G=A.T @ A; return B @ C.T+D @ (A.T-G @ C.T)
w=[0,0]; over=0; cnt=0
for k in range(300):
    n=rng.integers(3,9); a,b=n+rng.integers(1,8),n+rng.integers(0,8); A=rng.normal(size=(a,n)); G=A.T @ A
    L=np.linalg.cholesky(G); U=np.linalg.qr(rng.normal(size=(n,n)))[0]; ev=rng.uniform(0,.9,n); ev[:rng.integers(1,n)]=0
    H=L @ (U @ np.diag(1-ev) @ U.T) @ L.T; O=np.linalg.qr(rng.normal(size=(b,n)))[0]; B=O @ np.linalg.cholesky(H).T; N=G-H
    PA=A @ np.linalg.solve(G,A.T); PB=O @ O.T; F=(np.eye(a)-PA) @ rng.normal(size=(a,n)); D=B @ np.linalg.inv(H)+(np.eye(b)-PB) @ rng.normal(size=(b,n))
    t1=np.sqrt((1-ev.max())/(2*nm(F)**2*nm(N)+1e-300)); X=nm((np.eye(b)-PB) @ D @ G @ F.T); t2=1/np.sqrt(2)/X if X>1e-12 else np.inf; t=min(t1,t2,1e3)
    Q=build(A,B,A @ np.linalg.inv(G)+t*F,D); w=[max(w[0],nm(Q @ A-B)/nm(B)),max(w[1],nm(Q)-1)]; over+=nm(build(A,B,A @ np.linalg.inv(G)+5*t*F,D))>1+1e-6
print('L1 QA-B %.1e  max|Q|-1 %.1e   L2 over %d/300'%(w[0],w[1],over))
mp.mp.dps=60
def Bsp(p,x,d=0):   # 台 [0,p+1]
    return sum((-1)**i*mp.binomial(p+1,i)*((x-i)**(p-d) if x>i else 0) for i in range(p+2))/mp.factorial(p-d)
def gauss(q): 
    P=mp.polyroots(mp.taylor(lambda x:mp.legendre(q,x),0,q)[::-1],maxsteps=200,extraprec=200); return [((x+1)/2,1/((1-x**2)*mp.diff(lambda t:mp.legendre(q,t),x)**2)) for x in map(mp.re,P)]
for p in (1,3,5):
    g=gauss(p+1); out=[]
    for dl in ('0.05','0.025','0.0125'):
        dl=mp.mpf(dl); m=0
        for th in [mp.mpf('0.05')]+[mp.pi*j/8 for j in range(1,9)]:
            E=lambda x:sum(Bsp(p,x+k)*mp.expj(-k*th) for k in range(p+1))
            n=sum(w_*(abs(E(x-0+dl))**2-abs(E(x))**2) for x,w_ in g) if 0 else sum(w_*abs(E(x+dl))**2 for x,w_ in g)-sum(w_*abs(E(x))**2 for x,w_ in g)
            beta=mp.re(sum(Bsp(p,mp.mpf(k))*mp.expj(-(k-mp.mpf(p+1)/2)*th) for k in range(1,p+1))) if p%2 else 0; s=2-2*mp.cos(th)
            m=max(m,abs(n/(-2*(-1)**((p+1)//2)*s**((p+1)//2)*dl**(p+1)/mp.factorial(p+1))/beta-1))
        out.append(float(m/dl))
    print('L3 p',p,'dev/delta',['%.3g'%x for x in out],'gauss min gap ok',float(min(1-x for x,_ in g)))
n=60; x0=np.array([.5-.5/np.sqrt(3),.5+.5/np.sqrt(3)]); 
def V(d): 
    M=np.zeros((2*n,n)); 
    for c in range(n):
        for j,x in enumerate(x0+d): M[2*c+j,c]=1-x; M[2*c+j,(c+1)%n]=x
    return M/np.sqrt(2)
for d in (.2,.01):
    A,B=V(d),V(0); G=A.T @ A
    def left(M):  # 係数 c_j を、左右のセル 4 点から最小ノルムで
        C=np.zeros_like(M)
        for j in range(n): r=[2*((j-1)%n),2*((j-1)%n)+1,2*j,2*j+1]; cs=[(j-1)%n,j,(j+1)%n]; C[np.ix_(r,[j])]=np.linalg.pinv(M[np.ix_(r,cs)]).T[:,[1]]
        return C
    C0,D=left(A),left(B); ev=np.linalg.eigvalsh(G); lo,hi=ev[0],ev[-1]
    for m in range(0,9):
        # 1-x p(x)=T_{m+1}((hi+lo-2x)/(hi-lo))/T_{m+1}(..0)
        T=[np.eye(n),((hi+lo)*np.eye(n)-2*G)/(hi-lo)]; t=[1,(hi+lo)/(hi-lo)]
        for k in range(m): T.append(2*T[1] @ T[-1]-T[-2]); t.append(2*t[1]*t[-1]-t[-2])
        S=T[m+1]/t[m+1]; C=A @ np.linalg.solve(G,np.eye(n)-S)+C0 @ S; Q=build(A,B,C,D); i,j=np.nonzero(abs(Q)>1e-13); dd=abs(i//2-j//2); wd=np.minimum(dd,n-dd).max()
        if nm(Q)<=1+1e-10: break
    print('L4 d',d,'m',m,'|Q|-1 %.1e QA-B %.1e'%(nm(Q)-1,nm(Q @ A-B)),'half width',wd)
