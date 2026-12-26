import numpy as np,sys,time
def build(N,r,lump=False):
    h=1.0/N; rho=np.array([1.0 if (k<N//2) else r for k in range(N)])   # セル k=[k h,(k+1)h] の ρ
    M=np.zeros((N,N));K=np.zeros((N,N));F=np.zeros(N)
    for k in range(N):
        i,j=k,(k+1)%N
        Me=rho[k]*h/6*np.array([[2,1],[1,2]]); Ke=rho[k]/h*np.array([[1,-1],[-1,1]])  # μ=ρν,ν=1
        for a,ia in enumerate((i,j)):
            F[ia]+=h/2
            for b_,ib in enumerate((i,j)): M[ia,ib]+=Me[a,b_];K[ia,ib]+=Ke[a,b_]
    if lump: M=np.diag(M.sum(1))
    return M,K,F,rho
def eig(N,r,lump=False):
    M,K,F,rho=build(N,r,lump); L=np.linalg.cholesky(M); Li=np.linalg.inv(L)
    S=Li @ K@Li.T; lam,W=np.linalg.eigh((S+S.T)/2); V=Li.T @ W
    bh=V.T @ F      # b̂=VᵀM b=VᵀF
    return lam,V,bh
def err(lam,V,bh,T,m,nodes_far=None):
    tau=T/m; x=lam*tau; ok=lam>1e-9*lam.max()
    psi=np.zeros_like(x); xo=x[ok]; psi[ok]=(-np.expm1(-xo))/xo-(1+np.exp(-xo))/2
    # 大域の誤差（モードごと）：(1−e^{−λT})/(1−q)·(−τψβ) ＝ 和の形（q^n の和）
    q=np.exp(-x); fac=np.zeros_like(x); fac[ok]=(-np.expm1(-lam[ok]*T))/(-np.expm1(-x[ok]))
    # 1 歩の誤差 −βτψ を、n 歩の伝播 Σ q^j で足す
    e=-bh*tau*psi*fac*ok
    en=V @ e
    return np.sqrt(np.sum(e**2)),np.abs(en).max(),en
def slope(a,b,xa,xb): return np.log(b/a)/np.log(xb/xa)
if __name__=='__main__':
    T=0.1
    # 道具の行：r=1 で丸め
    lam,V,bh=eig(32,1.0); print("道具 t1 r=1 N=32 m=16：L2=%.1e 最大=%.1e"%err(lam,V,bh,T,16)[:2])
    # 1 歩ずつの積との一致（N=32,r=10）
    lam,V,bh=eig(32,10.0); m=16;tau=T/m; z=np.zeros(32)
    zh=np.zeros(len(lam)); 
    for _ in range(m): zh=np.exp(-lam*tau/2*0)  if False else zh
    xh=np.zeros(len(lam)); q=np.exp(-lam*tau)
    for _ in range(m): xh=xh+tau*bh/2; xh=q*xh; xh=xh+tau*bh/2
    ok=lam>1e-9*lam.max(); ex=np.where(ok,bh/np.where(ok,lam,1)*(1-np.exp(-lam*T)),bh*T)
    d=xh-ex; d[~ok]=0
    print("道具 t3 1 歩ずつの積と閉じた式の差：%.2e"%np.abs(np.sqrt(np.sum(d**2))-err(lam,V,bh,T,m)[0]))
    for lump in (False,True):
        N=int(sys.argv[1]) if len(sys.argv)>1 else 512; r=10.0
        lam,V,bh=eig(N,r,lump); h=1/N; far=np.array([min(abs((i*h)%1),abs((i*h)%1-1),abs((i*h)%1-.5))>=1/8 for i in range(N)])
        res=[]
        for m in (16,32,64,128,256,512):
            e2,em,en=err(lam,V,bh,T,m); res.append((m,e2,em,np.abs(en[far]).max()))
            print("[lump=%s] N=%d r=%g m=%d ντ/h²=%.0f：L2=%.3e 最大=%.3e 遠い所の最大=%.3e"%(lump,N,r,m,T*N*N/m,e2,em,res[-1][3]),flush=True)
        for a,b in zip(res[:-1],res[1:]):
            print("   傾き m %d→%d：L2 %.2f 最大 %.2f 遠い所 %.2f"%(a[0],b[0],-slope(a[1],b[1],a[0],b[0]),-slope(a[2],b[2],a[0],b[0]),-slope(a[3],b[3],a[0],b[0])))
