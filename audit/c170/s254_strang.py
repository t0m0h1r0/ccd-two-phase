# C：#482 B 7886594304：外部の Strang の 2 式と τ=h の 2×2 の独立の反証。小さい行列の代数・数（方式なし）。
import numpy as np
rng=np.random.default_rng(3)
def expm(X):
    w,V=np.linalg.eig(X); return ((V*np.exp(w)) @ np.linalg.inv(V)).real
def comm(X,Y): return X @ Y-Y @ X
print("(1) Strang 局所の先頭：e^{τA/2}e^{τB}e^{τA/2}−e^{τ(A+B)} の τ³ の係数 −1/24([A,[A,B]]+2[B,[A,B]]) （乱数 6×6）")
n=6
A=rng.standard_normal((n,n)); B=rng.standard_normal((n,n)); A/=np.linalg.norm(A,2); B/=np.linalg.norm(B,2)
L3=-(comm(A,comm(A,B))+2*comm(B,comm(A,B)))/24
for tau in (0.2,0.1,0.05,0.025):
    S=expm(tau*A/2) @ expm(tau*B) @ expm(tau*A/2); E=expm(tau*(A+B))
    d=S-E; print("  τ=%.3f：‖S−E−τ³·先頭‖/‖τ³·先頭‖=%.3e（τ³ の係数の相対差。τ ごとに半分程度に下がれば O(τ⁴) の残り）"%(tau,np.linalg.norm(d-tau**3*L3)/np.linalg.norm(tau**3*L3)))
print("  離散を替えた行：n=3・12 でも同じ")
for n in (3,12):
    A=rng.standard_normal((n,n)); B=rng.standard_normal((n,n)); A/=np.linalg.norm(A,2); B/=np.linalg.norm(B,2)
    L3=-(comm(A,comm(A,B))+2*comm(B,comm(A,B)))/24; tau=0.05
    d=expm(tau*A/2) @ expm(tau*B) @ expm(tau*A/2)-expm(tau*(A+B)); print("   n=%d τ=0.05 相対差=%.2e"%(n,np.linalg.norm(d-tau**3*L3)/np.linalg.norm(tau**3*L3)))
print("(2) 固定の P：Pe^{τL}P−e^{τPLP}P = τ²/2·PL(I−P)LP+O(τ³)（P は直交射影・L 乱数）")
n=8;k=3
Q,_=np.linalg.qr(rng.standard_normal((n,n))); P=Q[:,:k] @ Q[:,:k].T; L=rng.standard_normal((n,n))/np.sqrt(n)
for tau in (0.2,0.1,0.05,0.025):
    d=P @ expm(tau*L) @ P-expm(tau*P @ L@P) @ P; t2=tau**2/2*P @ L@(np.eye(n)-P) @ L@P
    print("  τ=%.3f：‖d−τ²項‖/‖τ²項‖=%.3e"%(tau,np.linalg.norm(d-t2)/np.linalg.norm(t2)))
print("(3) τ=h の 2×2：A=[[0,−1],[1,0]]・B=diag(0,−h⁻²)・Strang e^{τA/2}e^{τB}e^{τA/2}，T=1，u0=(1,0)，厳密＝expm(T(A+B))")
def run(h,tau,T=1.0):
    m=int(round(T/tau)); R=expm(tau*np.array([[0,-1],[1,0]])/2); D=np.diag([1.0,np.exp(-tau/h**2)]); S=R @ D@R
    u=np.array([1.0,0.0])
    for _ in range(m): u=S @ u
    ex=expm(m*tau*np.array([[0,-1],[1,-1/h**2]])) @ np.array([1.0,0.0]); return np.linalg.norm(u-ex),np.linalg.norm(u-np.array([1,0])),np.linalg.norm(ex-np.array([1,0]))
for name,f in (("τ=h",lambda h:h),("τ=h²",lambda h:h*h),("τ=h^1.5",lambda h:h**1.5)):
    prev=None
    for h in (1/8,1/16,1/32,1/64,1/128):
        t=f(h)
        if 1.0/t!=round(1.0/t) : t=1.0/round(1.0/t)
        e,_,_=run(h,t)
        print("  %s h=1/%d τ=%.5f：大域誤差=%.3e%s"%(name,round(1/h),t,e,"" if prev is None else "  傾き(h)=%.2f"%(np.log(prev/e)/np.log(2)*-1 if False else np.log(e/prev)/np.log(0.5)*-1*-1)))
        prev=e
