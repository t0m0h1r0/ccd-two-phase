# B その 176 の C：2 安定な局所の切断 L_F の監査（定義の再現）と、3 の |H_F|²≤4V_FD_ω の定数。方式：CCD（ライブラリの内部の 2 行）の局所基底 φ̃_j（有限ステンシル・有理数）・一定密度（ρ=1）・窓 ω=[a,b]（n セル）。
# L_F w：係数 c'_j=c_j（j≤a+2）・c'_j=0（j≥b−2）・自由な c'_j（j=a+3..b−3：n−5 個）を窓の ρ-ノルム ‖L_Fw‖_ω が最小になるように選ぶ。
import numpy as np, sys, io, contextlib
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    import s202_thin_film_exact as E
from numpy.polynomial.legendre import leggauss
G8,W8=leggauss(8); xg=0.5*(G8+1); wg=0.5*W8
def phi_vals(j,c):
    poly=E.phi_cell(j%E.N,c); return np.array([sum(float(co)*t**p for p,co in enumerate(poly)) for t in xg])
def setup(n,a=8):
    cells=list(range(a,a+n)); js=list(range(a-4,a+n+4))
    Phi={j:np.concatenate([phi_vals(j,c) for c in cells]) for j in js}
    w=np.tile(wg,n)
    return js,Phi,w,cells
def analysis(n,a=8):
    js,Phi,w,cells=setup(n,a); b=a+n
    Left=[j for j in js if j<=a+2]; Free=[j for j in js if a+3<=j<=b-3]; Right=[j for j in js if j>=b-2]
    nq=len(w); P=lambda J:np.array([Phi[j] for j in J]).T if J else np.zeros((nq,0))
    PL,PF,PR=P(Left),P(Free),P(Right)
    # w=PL cL+PF cF+PR cR（任意）。L_Fw=PL cL+PF c'：c' は ‖PL cL+PF c'‖_ω 最小 ⇒ c'=−(PFᵀWPF)⁻¹PFᵀW PL cL
    Wm=np.diag(w); 
    if PF.shape[1]>0:
        Cf=-np.linalg.solve(PF.T @ Wm @ PF,PF.T @ Wm @ PL)
        LF=PL+PF @ Cf        # L_Fw の窓の値の cL への写像（nq×len(Left)）
    else: LF=PL
    # w の窓の ρ-ノルム：w=PL cL+PF cF+PR cR・分母は cF,cR を最小化した商ノルム：W_ω=ΣL（cL に対する最小）
    Pall=np.hstack([PF,PR]); 
    X=-np.linalg.lstsq(np.sqrt(w)[:,None]*Pall,np.sqrt(w)[:,None]*PL,rcond=1e-14)[0]
    Wmin=PL+Pall @ X            # 分母を最小にする w の窓の値
    # 左の指示関数 I_L：窓の中で面の左（x<a+n/2）のセルで 1・右で 0
    xm=np.concatenate([[c+t for t in xg] for c in cells]); IL=(xm<a+n/2).astype(float)
    # V_ω（窓に完全に入る基底）：Free の φ̃_j
    out={}
    M1=lambda A,B: A.T @ (w[:,None]*B)
    # (a) sup ‖L_Fw‖²/‖w‖²（w の分母は最小化）
    A=M1(LF,LF); B=M1(Wmin,Wmin); ev=np.linalg.eigvals(np.linalg.solve(B+1e-14*np.eye(B.shape[0])*np.trace(B)/B.shape[0],A)); out['LF']=np.max(ev.real)
    # (b) sup ‖L_Fw−I_Lw‖²/‖w‖²：w の窓の値＝Wmin（w の左の部分の値は cL で決まる）
    K=LF-IL[:,None]*Wmin; out['kern']=np.max(np.linalg.eigvals(np.linalg.solve(B+1e-14*np.eye(B.shape[0])*np.trace(B)/B.shape[0],M1(K,K))).real)
    # (c) |H|²/(V D)=2·sup‖(I−P_{Vω})kernel‖²/‖w‖²（e は V_ω に直交な任意の関数：窓の中）
    if PF.shape[1]>0:
        Pr=np.eye(nq)-np.sqrt(w)[:,None]*PF @ np.linalg.solve(PF.T @ Wm @ PF,PF.T)*np.sqrt(w)[None,:]   # 重みつき直交射影（√w 空間）
        Kw=np.sqrt(w)[:,None]*K; Kproj=Pr @ Kw
        out['H']=2*np.max(np.linalg.eigvals(np.linalg.solve(B+1e-14*np.eye(B.shape[0])*np.trace(B)/B.shape[0],Kproj.T @ Kproj)).real)
    else: out['H']=2*out['kern']
    return out
if __name__=='__main__':
    print("n：sup‖L_Fw‖²/‖w‖²（B：16.96・3.56・1.78・1.30・1.06・1.01）｜sup‖L_Fw−I_Lw‖²/‖w‖²｜|H_F|²/(V_FD_ω) の sup（=2·sup‖(I−P_{Vω})kernel‖²/‖w‖²：B の定数 4 と比べる）")
    for n in range(5,13):
        o=analysis(n); print(" n=%d：%.4f｜%.4f｜%.4f"%(n,o['LF'],o['kern'],o['H']))

def accumulated(n,kappa,a=8,eps=1e-14):
    """面が窓の右（Γ の κ セル目）：kernel=L_Fw−w（T 上）・−w（Γ の左の κ セル）。V_ω は窓に完全に入る φ̃_j。"""
    ncell=n+kappa; cells=list(range(a,a+ncell)); js=list(range(a-4,a+ncell+4)); b=a+n
    Phi={j:np.concatenate([phi_vals(j,c) for c in cells]) for j in js}; w=np.tile(wg,ncell)
    Left=[j for j in js if j<=a+2]; FreeT=[j for j in js if a+3<=j<=b-3]; Rest=[j for j in js if j>=a+3]
    P=lambda J:np.array([Phi[j] for j in J]).T if J else np.zeros((len(w),0))
    PL,PF,PRest=P(Left),P(FreeT),P(Rest); Wm=np.diag(w)
    Cf=-np.linalg.solve(PF.T @ Wm @ PF,PF.T @ Wm @ PL) if PF.shape[1]>0 else np.zeros((0,PL.shape[1]))
    LF=PL+(PF @ Cf if PF.shape[1]>0 else 0)
    inT=np.concatenate([np.ones(n*8),np.zeros(kappa*8)]).astype(bool)
    LF=np.where(inT[:,None],LF,0.0)             # Γ の側は L_Fw=0
    X=-np.linalg.lstsq(np.sqrt(w)[:,None]*PRest,np.sqrt(w)[:,None]*PL,rcond=1e-14)[0]; Wmin=PL+PRest @ X
    K=LF-Wmin                                    # T 上：L_Fw−w・Γ の左：−w（L_F=0 から）
    Vin=[j for j in js if a+3<=j<=a+ncell-3]; PV=P(Vin)
    Pr=np.eye(len(w))-np.sqrt(w)[:,None]*PV @ np.linalg.solve(PV.T @ Wm @ PV,PV.T)*np.sqrt(w)[None,:]
    B=Wmin.T @ (w[:,None]*Wmin); Kw=np.sqrt(w)[:,None]*K; Kp=Pr @ Kw
    reg=eps*np.trace(B)/B.shape[0]
    return 2*np.max(np.linalg.eigvals(np.linalg.solve(B+reg*np.eye(B.shape[0]),Kp.T @ Kp)).real), np.max(np.linalg.eigvals(np.linalg.solve(B+reg*np.eye(B.shape[0]),Kw.T @ Kw)).real)
if __name__=='__main__':
    print("Γ 内の累積（面が T の右の κ セル目）：|H_F|²/(V_ωD_ω) の sup（ω＝T∪Γ の左 κ セル：B の定数 4 と比べる）｜参考 ‖kernel‖²/‖w‖²")
    for n in (7,8):
        print(" n=%d："%n+"  ".join("κ=%d：%.3f(‖K‖²%.2f)"%(k,*accumulated(n,k)) for k in range(0,7)))

def cutpos(n,p,a=8,eps=1e-14):
    """T の中の面の位置：T の最初の p セルが面の左（I_L=1）"""
    js,Phi,w,cells=setup(n,a); b=a+n
    Left=[j for j in js if j<=a+2]; Free=[j for j in js if a+3<=j<=b-3]; Rest=[j for j in js if j>=a+3]
    P=lambda J:np.array([Phi[j] for j in J]).T if J else np.zeros((len(w),0))
    PL,PF,PR=P(Left),P(Free),P(Rest); Wm=np.diag(w)
    Cf=-np.linalg.solve(PF.T @ Wm @ PF,PF.T @ Wm @ PL) if PF.shape[1]>0 else np.zeros((0,PL.shape[1])); LF=PL+(PF @ Cf if PF.shape[1]>0 else 0)
    X=-np.linalg.lstsq(np.sqrt(w)[:,None]*PR,np.sqrt(w)[:,None]*PL,rcond=1e-14)[0]; Wmin=PL+PR @ X
    IL=np.concatenate([np.ones(p*8),np.zeros((n-p)*8)])
    K=LF-IL[:,None]*Wmin
    Pr=np.eye(len(w))-np.sqrt(w)[:,None]*PF @ np.linalg.solve(PF.T @ Wm @ PF,PF.T)*np.sqrt(w)[None,:]
    B=Wmin.T @ (w[:,None]*Wmin); Kp=Pr @ (np.sqrt(w)[:,None]*K); reg=eps*np.trace(B)/B.shape[0]
    return 2*np.max(np.linalg.eigvals(np.linalg.solve(B+reg*np.eye(B.shape[0]),Kp.T @ Kp)).real)
if __name__=='__main__':
    print("面の位置 p（T の左 p セルが面の左）：|H_F|²/(V_FD_ω) の sup")
    for n in (6,7,8,9):
        v=[cutpos(n,p) for p in range(0,n+1)]
        print(" n=%d：%s｜最大 %.3f（p=%d）"%(n," ".join("%.3f"%x for x in v),max(v),int(np.argmax(v))))
