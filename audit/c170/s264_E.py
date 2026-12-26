# C：#482 B 7887563142（予備→主）：E の時間の段の下書き（7886560904・7887017906）の行の既知の答えの照合。小さい行列（方式なし）。
import numpy as np
def expm(X):
    w,V=np.linalg.eig(X); return ((V*np.exp(w)) @ np.linalg.inv(V)).real
print("(1) B2 の μ>0：u'=−c u−ω²η、η'=u。B2＝力は η^n・界面は (u^n+u^{n+1})/2。不安定になる最初の z=ωΔt と z²/(cΔt)")
def rho(z,cdt,damp):
    # 単位 ω=1・Δt=z：u'=−c u−η, η'=u。c=cdt/z
    dt=z; c=cdt/dt
    # u^{n+1}=u^n−dt(c·u*)−dt η^n（u*：陰 ＝u^{n+1}／陽 ＝u^n）、η^{n+1}=η^n+dt(u^n+u^{n+1})/2
    if damp=='imp':   # u1(1+dt c)=u0−dt η0
        a=1/(1+dt*c); M_u=np.array([a,-dt*a]); 
    else:             # u1=u0(1−dt c)−dt η0
        M_u=np.array([1-dt*c,-dt])
    M_e=np.array([dt/2*(1+M_u[0]),1+dt/2*M_u[1]])
    return np.max(np.abs(np.linalg.eigvals(np.array([M_u,M_e]))))
for cdt in (0.05,0.2,0.5,1.0):
    row=[]
    for damp in ('imp','exp'):
        zs=np.linspace(0.01,3,30000); r=[rho(z,cdt,damp) for z in zs]
        bad=[z for z,v in zip(zs,r) if v>1+1e-9]; z0=bad[0] if bad else np.nan
        row.append("%s：z*=%.4f z*²/(cΔt)=%.3f"%(damp,z0,z0**2/cdt))
    print("  cΔt=%g  "%cdt+"  ".join(row),flush=True)
print("(2) Tm5：A=回転・B=diag(0,−h⁻²)（2×2）、h=1/16、T=1。τ を細かくした時の大域の傾き（Strang・順序入れ替え・Lie）と τ‖B‖")
def rot(a): return np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])
h=1/16; Bm=np.diag([0,-1/h**2]); Am=np.array([[0,-1],[1,0]]); u0=np.array([1.0,0.0]); T=1.0
ex=expm(T*(Am+Bm)) @ u0
def sol(tau,scheme):
    m=int(round(T/tau)); R2=expm(tau*Am/2); RB=expm(tau*Bm); Ra=expm(tau*Am); u=u0.copy()
    for _ in range(m):
        if scheme=='strangA': u=R2 @ (RB @ (R2 @ u))
        elif scheme=='strangB': u=expm(tau*Bm/2) @ (Ra @ (expm(tau*Bm/2) @ u))
        else: u=RB @ (Ra @ u)
    return np.linalg.norm(u-ex)
taus=[1/2**k for k in range(3,19)]
for sch in ('strangA','strangB','lie'):
    e=[sol(t,sch) for t in taus]
    print("  %s："%sch+" ".join("τ=2^-%d(τ‖B‖=%.2g)e=%.1e s=%.2f"%(k,t/h**2,ee,(np.log(e[i-1]/ee)/np.log(2) if i>0 else 0)) for i,(k,t,ee) in enumerate(zip(range(3,19),taus,e)) if k in (4,6,8,10,12,14,16,18)),flush=True)
print("(3) X3：模型 X（3×3：A=[[0,−1,−1],[1,0,0],[1,0,0]]・B=diag(0,0,−h⁻²)）・τ=h・T=1・台形（中点の型 CN）：硬い成分の初期値 0 と −0.5")
A=np.array([[0,-1,-1],[1,0,0],[1,0,0.0]])
for s0 in (0.0,-0.5):
    out=[]
    for N in (8,16,32,64,128,256):
        h=1.0/N; tau=h; Bm=np.diag([0,0,-1/h**2]); L=A+Bm; u=np.array([1,.3,s0]); ex=expm(1.0*L) @ u
        # 台形：(I−τL/2)u1=(I+τL/2)u0
        P=np.linalg.solve(np.eye(3)-tau/2*L,np.eye(3)+tau/2*L); v=u.copy()
        for _ in range(N): v=P @ v
        out.append(np.linalg.norm(v-ex))
    print("  硬い成分の初期値 %.1f：誤差 %s 傾き(最後の 2 組)=%.2f"%(s0,"/".join("%.2e"%e for e in out),np.log(out[-2]/out[-1])/np.log(2)))
