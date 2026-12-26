# C：#482 B 7887490074：D 7887000450 の (ii-T)「一体の TR-BDF2 は動く部分空間でエネルギーが増える例が在る」の反証。線形・M=I・粘性 a(y,v)=yᵀAv（A 対称正定値）の小さい模型（n=12・部分空間 k=6）。M2 ではない・D の台本は見ていない。
import numpy as np
rng=np.random.default_rng(21)
n,k=12,6; gam=2-np.sqrt(2)
def rsub(Q0=None,ang=None):
    Q,_=np.linalg.qr(rng.standard_normal((n,n)));
    if Q0 is None: return Q[:,:k]
    S=rng.standard_normal((n,n)); S=(S-S.T)/np.sqrt(n)
    w,V=np.linalg.eigh(1j*S); 
    from numpy.linalg import eig
    # exp(ang S)：反対称の指数（固有分解）
    E=(V*np.exp(-1j*ang*w)) @ V.conj().T; return (E.real) @ Q0
def gal(Q,lhsM,rhs):      # Q の空間で  Qᵀ lhsM Q q = Qᵀ rhs ，関数＝Q q
    return Q @ np.linalg.solve(Q.T @ lhsM @ Q,Q.T @ rhs)
def trbdf2(A,y0,Q0,Qg,Q1,tau):
    I=np.eye(n)
    # 段 1（台形）：⟨yg−y0,v⟩+(γτ/2)[a(yg,v)+a(y0,v)]=0 ∀v∈Kγ
    yg=gal(Qg,I+gam*tau/2*A,y0-gam*tau/2*A @ y0)
    # 段 2（BDF2）：y1∈K1：y1+((1−γ)/(2−γ))τ A y1 = (1/(γ(2−γ)))yg−((1−γ)²/(γ(2−γ)))y0 の Galerkin
    rhs=yg/(gam*(2-gam))-(1-gam)**2/(gam*(2-gam))*y0
    return gal(Q1,I+(1-gam)/(2-gam)*tau*A,rhs)
def iiM(A,y0,Q0,Qm,Q1,tau):
    I=np.eye(n); ym=gal(Qm,I+tau/2*A,y0); return Q1 @ (Q1.T @ (2*ym-y0))
def count(mode,tau,ntr=5000,ang=None):
    inc=0;mx=0.0;ex={}
    for _ in range(ntr):
        B=rng.standard_normal((n,n)); Q,_=np.linalg.qr(B); lam=np.exp(rng.uniform(-3,3,n)); A=(Q*lam) @ Q.T   # 固有値 e^{−3}〜e^{3}
        Q0=rsub(); 
        if ang is None: Qg,Q1=rsub(),rsub()
        else: Qg=rsub(Q0,ang*0.5); Q1=rsub(Q0,ang)
        y0=Q0 @ rng.standard_normal(k); y0/=np.linalg.norm(y0)
        y1=(trbdf2 if mode=='T' else iiM)(A,y0,Q0,Qg,Q1,tau)
        g=y1 @ y1-1.0
        if g>1e-12: inc+=1; mx=max(mx,g)
    return inc,mx
print("道具の行：部分空間が全て同じ（止まった）時、TR-BDF2 は縮小（‖y1‖≤‖y0‖）か：")
for tau in (0.1,1,10):
    mxn=-1
    for _ in range(500):
        B=rng.standard_normal((n,n)); Q,_=np.linalg.qr(B); lam=np.exp(rng.uniform(-3,3,n)); A=(Q*lam) @ Q.T; Q0=rsub()
        y0=Q0 @ rng.standard_normal(k); y0/=np.linalg.norm(y0); y1=trbdf2(A,y0,Q0,Q0,Q0,tau); mxn=max(mxn,np.linalg.norm(y1))
    print("  τ=%g：最大 ‖y1‖/‖y0‖=%.5f（≤1 なら合格）"%(tau,mxn))
print("独立な部分空間 K0・Kγ・K1（5000 通り）：‖y1‖>‖y0‖ になった数と、最大の増加（‖y1‖²−1）")
for tau in (0.1,1,10,100):
    r=count('T',tau); m=count('M',tau); print("  τ=%g：TR-BDF2 %d/5000（最大増加 %.2e）／(ii-M) %d/5000（最大増加 %.2e）"%(tau,r[0],r[1],m[0],m[1]),flush=True)
print("近い部分空間（角 ang：K1=exp(ang S)K0・Kγ=exp(ang/2 S)K0、5000 通り）")
for ang in (0.1,0.01):
    for tau in (1,10):
        r=count('T',tau,ang=ang); m=count('M',tau,ang=ang); print("  角=%g τ=%g：TR-BDF2 %d/5000（最大 %.2e）／(ii-M) %d/5000（最大 %.2e）"%(ang,tau,r[0],r[1],m[0],m[1]),flush=True)
