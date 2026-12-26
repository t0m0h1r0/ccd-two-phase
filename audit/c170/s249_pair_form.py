# C：D 7885230433 3 節「対の形」の恒等式（面積・正味の力・エネルギー）の独立の照らし。自前の実装：周期なスプライン曲線 X(σ)=Σ c_j φ̃(σ−j)・乗数 μ_m=φ̃(σ−m−δ)・B ċ=[C_n u;C_t ū]。CCD の結果ではない。
import sys,io,contextlib
sys.path.insert(0,'.')
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import s202_thin_film_exact as E
E.N=64
P0={c:np.array([float(v) for v in E.phi_cell(0,c%64)]) for c in range(-3,3)}
def dpoly(p): return np.array([k*p[k] for k in range(1,len(p))]) if len(p)>1 else np.array([0.0])
D0={c:dpoly(p) for c,p in P0.items()}
GX,GW=np.polynomial.legendre.leggauss(14)
def phi(s,der=0):
    s=np.asarray(s,float); k=np.floor(s).astype(int); t=s-k; out=np.zeros_like(s)
    for c,p in (P0 if der==0 else D0).items():
        m=(k==c)
        if m.any(): out[m]=np.polynomial.polynomial.polyval(t[m],p)
    return out
def phip(s,NG,der=0):          # 周期 NG の φ̃(s−j) の和の代わり：単一の基底を返す（呼ぶ側で j をずらす）
    return phi(s,der)
def per(s,j,NG,der=0):          # φ̃(σ−j)（周期 NG の最近い像だけを足す。台は 6）
    tot=np.zeros_like(np.asarray(s,float))
    for k in (-1,0,1): tot=tot+phi(np.asarray(s,float)-j-k*NG,der)
    return tot
def build(NG,c,dn,dt,kind='S'):
    """B(c) と，右辺を作る関数を返す。σ∈[0,NG)。区間 [k,k+1] ごとに Gauss。"""
    ks=np.arange(NG)
    sig=np.concatenate([ (k+0.5)+0.5*GX for k in ks]); wt=np.concatenate([0.5*GW for k in ks])
    Phi=np.array([per(sig,j,NG) for j in range(NG)]);   dPhi=np.array([per(sig,j,NG,1) for j in range(NG)])
    X=c.T @ Phi if c.shape[1]==2 else None                # (2,nsig)
    Xp=c.T @ dPhi
    Nv=np.vstack([Xp[1],-Xp[0]])                         # 法線（|X'| 倍）
    def mult(m,d):
        return per(sig,m+d,NG)
    Mn=np.array([mult(m,dn) for m in range(NG)]); Mt=np.array([mult(m,dt) for m in range(NG)])
    B=np.zeros((2*NG,2*NG))
    for m in range(NG):
        for j in range(NG):
            B[m,2*j:2*j+2]=[np.sum(wt*Mn[m]*Phi[j]*Nv[0]),np.sum(wt*Mn[m]*Phi[j]*Nv[1])]
            B[NG+m,2*j:2*j+2]=[np.sum(wt*Mt[m]*Phi[j]*Xp[0]),np.sum(wt*Mt[m]*Phi[j]*Xp[1])]
    return dict(B=B,sig=sig,wt=wt,Phi=Phi,dPhi=dPhi,X=X,Xp=Xp,Nv=Nv,Mn=Mn,Mt=Mt,NG=NG)
def rhs(G,u):             # u：(2,nsig) の速度（曲線上の点）
    NG=G['NG']; wt=G['wt']
    rn=np.array([np.sum(wt*G['Mn'][m]*(u[0]*G['Nv'][0]+u[1]*G['Nv'][1])) for m in range(NG)])
    rt=np.array([np.sum(wt*G['Mt'][m]*(u[0]*G['Xp'][0]+u[1]*G['Xp'][1])) for m in range(NG)])
    return np.concatenate([rn,rt])
def circle(NG,R,eps):
    j=np.arange(NG); th=2*np.pi*(j+eps*NG/(2*np.pi)*np.sin(2*np.pi*j/NG))/NG
    return np.stack([R*np.cos(th),R*np.sin(th)],1)
import os
DN=float(os.environ.get('DN','0.5')); DT=float(os.environ.get('DT','0.0'))
if __name__=='__main__':
    print('乗数のずれ (δn,δt)=(%s,%s)'%(DN,DT))
    for NG in (16,32):
        for eps in (0.0,0.17,0.3):
            c=circle(NG,NG/8,eps)
            G=build(NG,c,DN,DT)
            B=G['B']; sv=np.linalg.svd(B,compute_uv=False)
            # (2) 一様 e：K e = e
            e=np.array([0.7,-0.4]); u=np.tile(e[:,None],(1,len(G['sig'])))
            cd=np.linalg.solve(B,rhs(G,u)).reshape(NG,2)
            ke=np.abs(cd-e).max()
            # (1) 面積：発散 0 の滑らかな場 ψ=sin(.3x)cos(.2y)+…
            x,y=G['X'][0],G['X'][1]
            ux= 0.2*np.sin(0.3*x)*(-np.sin(0.2*y)) + 0.1*np.cos(0.15*y)*0.0   # ψ=sin(0.3x)cos(0.2y)：u=∂yψ,v=−∂xψ
            ux=-0.2*np.sin(0.3*x)*np.sin(0.2*y); vy=-0.3*np.cos(0.3*x)*np.cos(0.2*y)
            uu=np.vstack([ux,vy])
            cd2=np.linalg.solve(B,rhs(G,uu)).reshape(NG,2)
            Xd=cd2.T @ G['Phi']
            dA=np.sum(G['wt']*(Xd[0]*G['Nv'][0]+Xd[1]*G['Nv'][1]))
            Aref=np.sum(G['wt']*(uu[0]*G['Nv'][0]+uu[1]*G['Nv'][1]))
            scale=np.sum(G['wt']*(abs(uu[0]*G['Nv'][0]+uu[1]*G['Nv'][1])))
            # (3) 長さの微分の整合（有限差分と ∂|Γ|/∂c·ċ）
            def length(cc):
                g=build_len(cc,NG); return g
            def build_len(cc,NG):
                Xp=cc.T @ G['dPhi']; return np.sum(G['wt']*np.hypot(Xp[0],Xp[1]))
            h=1e-6; Lp=length(c+h*cd2); Lm=length(c-h*cd2)
            dLfd=(Lp-Lm)/(2*h)
            Xp0=G['Xp']; tau=Xp0/np.hypot(Xp0[0],Xp0[1])
            dL=np.zeros((NG,2))
            for j in range(NG):
                dL[j]=[np.sum(G['wt']*tau[0]*G['dPhi'][j]),np.sum(G['wt']*tau[1]*G['dPhi'][j])]
            dLan=np.sum(dL*cd2)
            dLe=np.sum(dL*np.tile(e,(NG,1)))
            print("N_Γ=%d ε=%.2f：B の特異値 最小/最大=%.2e/%.2e・|ċ−e|最大=%.1e・dA/dt=%.1e（∮u·N の規模 %.1e・同じ量 %.1e）・d|Γ|/dt 有限差分 %.6e 解析 %.6e 差 %.1e・並進で d|Γ|=%.1e"%(NG,eps,sv.min(),sv.max(),ke,dA,scale,Aref,dLfd,dLan,abs(dLfd-dLan),dLe),flush=True)
