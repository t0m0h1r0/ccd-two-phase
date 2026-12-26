import numpy as np, scipy.linalg as sl
r=np.random.default_rng(11);viol=0;mxr=0;tight=0;N=0
for t in range(4000):
    nr=r.integers(8,20);nc=r.integers(5,12);nrow=r.integers(1,nc-1)
    W=r.standard_normal((nr,nc))*np.logspace(0,-r.integers(0,6),nc)[None,:]   # 列の質量の差
    n=r.integers(-3,4,size=nc);n[n==0]=1
    p=r.integers(0,nc)
    # 整数の零ベクトル Σ n_j W_j=0：列 p を従属に置き換える
    W[:,p]=-(W @ n-W[:,p]*n[p])/n[p]
    A0=r.standard_normal((nr,nr));M=A0 @ A0.T+0.1*np.eye(nr)
    Ct=r.standard_normal((nrow,nr))
    keep=[j for j in range(nc) if j!=p]
    Wt=W[:,keep];mj=np.einsum('ij,ij->j',Wt,M @ Wt);mp=W[:,p] @ M@W[:,p]
    S=np.diag(1/np.sqrt(mj));Gh=S @ Wt.T @ M@Wt @ S
    A=Ct @ Wt @ S;sig=np.linalg.svd(A,compute_uv=False).min()
    Zc=sl.null_space(A);lam=np.linalg.eigvalsh(Zc.T @ Gh @ Zc).min()
    tp=np.linalg.norm(Ct @ W[:,p]);lmax=np.linalg.eigvalsh(Gh).max()
    num=n[p]**2*(np.sqrt(mp)+np.sqrt(lmax)*tp/sig)**2;den=(n[keep]**2*mj).sum()-n[p]**2*tp**2/sig**2
    if den<=0: continue
    N+=1;ub=num/den;mxr=max(mxr,lam/ub)
    if lam>ub*(1+1e-9): viol+=1
    if lam>0.5*ub: tight+=1
print("有効",N,"違反",viol,"最大 λ/上界",mxr,"上界の半分以上",tight)
