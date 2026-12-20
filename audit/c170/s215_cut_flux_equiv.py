# 2 の既存の流束との同値：切断 L_F（n=7・窓の ρ-最小ノルムの延長）で作った核 L_Fv−I_Lv の流束 F_alt と、既存の核（Σ_{j≤i}v_j−I_jv：台 [−2,3] の外を 0）の流束 F^E の差。遠い面（i=1,2,16,17,28,29：窓が界面の関数の台の外）。N=32・s213 と同じ 1 段。
import numpy as np, sys, io, contextlib, os
os.environ['OMP_NUM_THREADS']='1'
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    import s213_energy_flux as S13
    import s208_worst_field as W8
    import s214_cut_audit as A14
N=W8.N; delta=0.4; X0,Y0=7.8,0.726*N
def run(r,KW):
    X1,Y1=X0+delta,Y0+delta; sp=W8.get_sp()
    cuts=list(range(N))+[j+0.5 for j in range(N)]+[X1,Y1]
    pts,wts,mids=W8.pieces(cuts)
    rho=np.array([r if (X1%N<=mm%N<Y1%N) else 1.0 for mm in mids]); idx=np.floor(pts+0.5).astype(int)%N; wr=wts*rho
    Vn=np.array([sp.psi(x) for x in pts]); phit=Vn@sp.Q
    I=np.zeros((len(pts),N)); I[np.arange(len(pts)),idx]=1.0
    encl=[]
    for s in (X1,Y1):
        for k in (1,2,3): encl.append(np.array([S13.Psi_k(x,s,k,phit[q]) for q,x in enumerate(pts)]))
    B=np.column_stack([phit[:,j] for j in range(N)]+encl)
    f0=lambda x:1+0.5*np.sin(2*np.pi*KW*x/N)+0.25*np.cos(4*np.pi*KW*x/N)
    fq=np.array([f0(x-delta)+5.0*sp.bfun(x,X1,1)+2.0*sp.bfun(x,Y1,2) for x in pts])
    W=np.sqrt(wr); c=np.linalg.lstsq(B*W[:,None],fq*W,rcond=1e-14)[0]; v=B@c; e=v-fq; rq=rho*e
    vj=np.zeros((N,len(pts)))
    for j in range(N): vj[j]=c[j]*phit[:,j]
    for t,s in enumerate((X1,Y1)):
        js=int(np.floor(s+0.5))%N
        for k in range(3): vj[js]+=c[N+3*t+k]*B[:,N+3*t+k]
    res=[]
    n=7
    for i in (1,2,16,17,28,29):
        # 既存の核（台 [−2,3]）
        e_=np.zeros(len(pts))
        for j in range(i-8,i+1): e_+= vj[j%N]-I[:,j%N]*v
        d=((pts-i)%N); d=np.where(d>N/2,d-N,d); e_=np.where((d>=-2)&(d<=3),e_,0.0); F_old=np.sum(wts*e_*rq)
        # 切断：T=セル a..a+6（a=i−3）・面は T の左 4 セルの右（p=4）
        a=i-3; cellsT=[(a+k)%N for k in range(n)]
        # T 内の φ̃_j（j=a−4..a+n+3）の値（窓の準積分点）と ρ=1 を仮定
        mask=(((pts-a)%N)<=7.0)          # T＝エルミートの要素 [a,a+7]（節点の単位）
        # 係数：c_j（j≤a+2 を固定）・自由 j=a+3..a+4：窓の ρ-最小ノルム
        Left=[(a+t)%N for t in range(-4,3)]; Free=[(a+3)%N,(a+4)%N]
        PL=phit[mask][:,Left]; PF=phit[mask][:,Free]; wm=wr[mask]
        cL=c[Left]; cF=-np.linalg.solve(PF.T@(wm[:,None]*PF),PF.T@(wm*(PL@cL)))
        LFv=PL@cL+PF@cF            # T 上の L_Fv（Left の係数 c_j は j≤a+2：a−4..a+2 のみ。a−4 より左は T に寄与しない）
        IL=(((pts[mask]-a)%N)<3.5).astype(float)       # 面は x=i+½＝a+3.5：左が I_L=1
        K=LFv-IL*v[mask]
        F_alt=np.sum(wts[mask]*K*rq[mask])
        res.append((i,F_old,F_alt,abs(F_old-F_alt)))
    return res
for r,KW in ((1e3,4),(1e3,8),(1e6,8)):
    out=run(r,KW)
    print("r=%g KW=%d："%(r,KW)+"  ".join("i=%d：F_old=%.4e F_alt=%.4e 差=%.1e"%o for o in out))
