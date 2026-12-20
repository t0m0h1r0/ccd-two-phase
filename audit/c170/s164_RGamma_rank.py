# 順 4：案 C の R_Γ の階数・情報量。方式：配置の形（案 A の行の族 q=5〔s163〕で点の値 w から jets を作り、五次エルミートの再構築を固定のセルで積分した Q）。CCD の結果ではなく行の族＋エルミート再構築の性質。
# q = Q w（固定のセル積分 q_i=∫_{C_i} ρ u dx：セル C_i=[(i-½)h,(i+½)h]）：R_Γ＝Q⁻¹（点が N 個＝セルが N 個・正方）。‖R_Γ‖ の一様な有界＝σ_min(Q_n) の下界（Q_n＝行を質量 m_i で割った物）。
import numpy as np, sys, io, contextlib
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    import s161_ccd_galerkin_twophase as S
    import s163_replace_rows as R
from numpy.polynomial.legendre import leggauss
xg,wg=leggauss(6)
def Qmat(N,d,r,qrow=5,nyq_only=False):
    h=1/N; A,B,xs=R.build(N,d,qrow); Z=-np.linalg.solve(A,B)
    M=N; Psi=np.zeros((3*M,M)); Psi[0::3]=np.eye(M); Psi[1::3]=Z[0::2]/h; Psi[2::3]=Z[1::2]/h**2
    ist=N//4; s=xs[ist]; edge2=(3*N//4-0.5)*h      # 重い相：s から edge2 まで（edge2 は 2 つめの界面＝セルの境界）
    Q=np.zeros((M,3*M)); mass=np.zeros(M)
    brk=lambda a,b:sorted(set([a,b]+[v for v in (s,edge2) if a<v<b]))
    for e in range(M):
        a=xs[e]; b=xs[(e+1)%M]+(1.0 if e==M-1 else 0.0)
        # セルの境界・密度の跳びで要素を分割
        cuts=[a,b]+[ (i-0.5)*h for i in range(-1,N+2) if a<(i-0.5)*h<b ]+[v for v in (s,edge2) if a<v<b]
        cuts=sorted(set(cuts))
        for lo,hi in zip(cuts[:-1],cuts[1:]):
            mid=0.5*(lo+hi); cell=int(np.floor(mid/h+0.5))%N
            rho=r if (s<=mid<edge2) else 1.0
            xq=0.5*(hi-lo)*xg+mid; wq=0.5*(hi-lo)*wg
            Phi,_,L=S.basis_at(np.append(xs,xs[0]+1.0)[:M+1] if False else xs,e,xq%1.0 if False else xq)
            Phi=Phi
            cols=[3*e,3*e+1,3*e+2,3*((e+1)%M),3*((e+1)%M)+1,3*((e+1)%M)+2]
            Q[cell,cols]+=rho*np.dot(wq,Phi); mass[cell]+=rho*(hi-lo)
    return np.dot(Q,Psi),mass,xs
if __name__=='__main__':
    N=16; h=1/N
    # 既知の答え：滑らかな場の点の値 w=f(xs) → q が厳密なセル積分に一致するか（r=1・d=0.2）
    f=lambda x:1+0.5*np.sin(2*np.pi*x)+0.25*np.cos(4*np.pi*x)
    F=lambda x:x+0.5*(-np.cos(2*np.pi*x))/(2*np.pi)+0.25*np.sin(4*np.pi*x)/(4*np.pi)
    Qm,m,xs=Qmat(N,0.2,1.0); q=np.dot(Qm,f(xs)); ex=np.array([F((i+0.5)*h)-F((i-0.5)*h) for i in range(N)])
    print("既知の答え：Q f(xs) と厳密な積分の最大差 %.2e"%np.abs(q-ex).max())
    print("N=16：σ_min(Q_n)（Q_n＝Q の行を質量で割る）・条件数・最小の特異ベクトルの交互の符号成分・(−1)^i への応答（相対）：")
    for qrow in (5,):
        for r in (1,10,1000):
            line=[]
            for d in (0.0,0.1,0.25,0.4,0.4999,-0.4999):
                Qm,m,xs=Qmat(N,d,r,qrow); Qn=Qm/m[:,None]; U_,s_,Vt=np.linalg.svd(Qn)
                alt=((-1.0)**np.arange(N)); resp=np.linalg.norm(np.dot(Qn,alt))/np.linalg.norm(alt)
                vmin=Vt[-1]; nyq=abs(np.dot(vmin,alt))/np.linalg.norm(alt)/np.linalg.norm(vmin)
                line.append("d=%+.4f σ_min=%.3f cond=%.2f (−1)ⁱ 応答=%.3f 最小ベクトルの交互成分=%.2f"%(d,s_[-1],s_[0]/s_[-1],resp,nyq))
            print(" r=%g："%r); [print("   "+l) for l in line]
    print("σ_min の N 依存（d=0.4999・r=1・10・1000）：")
    for r in (1,10,1000):
        v=[]
        for n in (16,32,64):
            Qm,m,xs=Qmat(n,0.4999,r); Qn=Qm/m[:,None]; v.append(np.linalg.svd(Qn,compute_uv=False)[-1])
        print("  r=%g：N=16・32・64：%s"%(r," ".join("%.3f"%x for x in v)))
