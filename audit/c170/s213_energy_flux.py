# その 175：2 局所のエネルギーの収支 ΔE_i=F^E_{i−½}−F^E_{i+½}−D_i（D_i=½∫_{K_i}ρe²≥0・e=v−f）・3 運動量の流束の上界（|η^p|≤1・|F^p_F|²≤2m_ωD_ω・Σ|F^p_F|²/m_ω≤2LΔE・L=5）・4 速度のシフトの共変の独立の検算。
# 方式：CCD（ライブラリの内部の 2 行）の局所基底 φ̃_j=R_hQe_j＋局所化した界面関数 Ψ_k（直接の式：x<s で −Σ_{x_j≥s}a_kφ̃_j・x≥s で +Σ_{x_j<s}a_kφ̃_j）。N=32・X=7.8→8.2（CFL 0.4・節点 8 を越える）・r=1e3・1e6・3 つの場。v=Pf（ρ_{n+1}-L² 射影）。分解 v_j=c_jφ̃_j（＋界面関数 Ψ_k は界面を含むセル j_s に割り当て）。
import numpy as np, sys, io, contextlib, os
os.environ['OMP_NUM_THREADS']='1'
from multiprocessing import Pool
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    import s208_worst_field as W8
N=W8.N; delta=0.4; X0,Y0=7.8,0.726*N
def ak(k,d): return d if k==1 else (d*d/2-4/15 if k==2 else d**3/6-4/15*d)
def Psi_k(x,s,k,phit_row):
    """直接の式の Ψ_k(x)（h=1）。phit_row：その点での φ̃_j(x)（j=0..N−1）"""
    dx=((x-s+N/2)%N)-N/2
    tot=0.0
    for j in range(N):
        d=((j-s+N/2)%N)-N/2
        if abs(d)>6: continue
        if dx<0:
            if d>=0: tot-=ak(k,d)*phit_row[j]
        else:
            if d<0: tot+=ak(k,d)*phit_row[j]
    return tot
def run(a):
    r,KW,U=a; X1,Y1=X0+delta,Y0+delta; sp=W8.get_sp(); m=3
    cuts=list(range(N))+[j+0.5 for j in range(N)]+[X1,Y1]
    pts,wts,mids=W8.pieces(cuts)
    rho=np.array([r if (X1%N<=mm%N<Y1%N) else 1.0 for mm in mids]); idx=np.floor(pts+0.5).astype(int)%N; wr=wts*rho
    Vn=np.array([sp.psi(x) for x in pts]); phit=Vn@sp.Q                  # φ̃_j(x_q)
    I=np.zeros((len(pts),N)); I[np.arange(len(pts)),idx]=1.0
    cols=[phit[:,j] for j in range(N)]; encl=[]
    for s in (X1,Y1):
        for k in (1,2,3): encl.append(np.array([Psi_k(x,s,k,phit[q]) for q,x in enumerate(pts)]))
    B=np.column_stack(cols+encl)             # (nq,N+6)
    f0=lambda x:1+0.5*np.sin(2*np.pi*KW*x/N)+0.25*np.cos(4*np.pi*KW*x/N)
    fq=np.array([f0(x-delta)+5.0*sp.bfun(x,X1,1)+2.0*sp.bfun(x,Y1,2) for x in pts])+U
    # 射影（定数 U を含む：定数は Σφ̃_j=1 で V に入る）
    W=np.sqrt(wr); c=np.linalg.lstsq(B*W[:,None],fq*W,rcond=1e-14)[0]; v=B@c; e=v-fq; rq=rho*e
    mi=np.array([np.sum(wr[idx==i]) for i in range(N)])
    # 分解 v_j：j<N は c_jφ̃_j・界面関数は界面を含むセル js に割り当て
    vj=np.zeros((N,len(pts))); 
    for j in range(N): vj[j]=c[j]*phit[:,j]
    for t,s in enumerate((X1,Y1)):
        js=int(np.floor(s+0.5))%N
        for k in range(3): vj[js]+=c[N+3*t+k]*encl[3*t+k]
    # 核（窓つき）：η^E_{i+½}=Σ_{j=i−8}^{i}(v_j−I_jv)・η^p_{i+½}=Σ(φ̃_j−I_j)（符号は s189 と同じ：F=∫ηr で δP_i=F_{i−½}−F_{i+½}）
    def kern(i,which,Uoff=0.0):
        e_=np.zeros(len(pts))
        for j in range(i-8,i+1):
            jj=j%N
            if which=='E': e_+= vj[jj]+Uoff*phit[:,jj]-I[:,jj]*(v+Uoff)
            else: e_+= phit[:,jj]-I[:,jj]
        return e_
    FE=np.array([np.sum(wts*kern(i,'E')*rq) for i in range(N)]); Fp=np.array([np.sum(wts*kern(i,'p')*rq) for i in range(N)])
    # 窓の外の寄与の確認：窓の幅（i−8..i）の外側（x が窓の遠方）で kern が 0 でないか（窓の端の打ち切り）→ 台の外を 0 にして計算し直す：支持 [i−5,i+6]（セル単位）
    def supp_kern(i,which):
        e_=kern(i,which); d=((pts-i)%N); d=np.where(d>N/2,d-N,d); return np.where((d>=-6)&(d<=6.5),e_,0.0)
    def supp_p(i):
        e_=kern(i,'p'); d=((pts-i)%N); d=np.where(d>N/2,d-N,d); return np.where((d>=-2)&(d<=3),e_,0.0)
    Fp_m=np.array([np.sum(wts*supp_p(i)*rq) for i in range(N)]); resP_m=np.abs(dP_tmp:=np.array([np.sum((wr*e)[idx==i]) for i in range(N)])-(np.roll(Fp_m,1)-Fp_m)).max()
    # η^E の実際の台：窓 j=i−12..i・|d|≤9 で非零（|η|>1e-12·max|η|）の範囲
    def kernE_wide(i):
        e_=np.zeros(len(pts))
        for j in range(i-12,i+1):
            jj=j%N; e_+= vj[jj]-I[:,jj]*v
        d=((pts-i)%N); d=np.where(d>N/2,d-N,d); return np.where(np.abs(d)<=9,e_,0.0),d
    suppE={}
    for i in (16,2,7,8,23,24):
        ee,d=kernE_wide(i); nz=np.abs(ee)>1e-11*max(np.abs(ee).max(),1e-300); suppE[i]=(d[nz].min()-0.0,d[nz].max())
    FE_l=np.array([np.sum(wts*supp_kern(i,'E')*rq) for i in range(N)]); Fp_l=np.array([np.sum(wts*supp_kern(i,'p')*rq) for i in range(N)])
    # 局所のエネルギー：ΔE_i=½∫_{K_i}ρ(v²−f²)・D_i=½∫_{K_i}ρe²
    dE=np.array([0.5*np.sum((wr*(v**2-fq**2))[idx==i]) for i in range(N)]); D=np.array([0.5*np.sum((wr*e**2)[idx==i]) for i in range(N)])
    resE=dE-(np.roll(FE,1)-FE-D); resEl=dE-(np.roll(FE_l,1)-FE_l-D)
    dP=np.array([np.sum((wr*e)[idx==i]) for i in range(N)]); resP=dP-(np.roll(Fp,1)-Fp)
    scale=np.max(rho)*np.sum(wts*fq**2)       # ρ_max‖f‖²（B の線の尺度：ρ_max‖f‖²_ρ ではなく ρ_max·∫f² の意味で近似：下で ‖f‖²_ρ も併記）
    nf2=np.sum(wr*fq**2)
    # |η^p|≤1・支持・L
    ep=np.array([kern(i,'p') for i in range(N)]); etamax=np.abs(ep).max()
    cov=np.zeros(len(pts))
    for i in range(N):
        d=((pts-i)%N); d=np.where(d>N/2,d-N,d); cov+=((d>=-2)&(d<=3)).astype(float)
    # F^p の上界：ω＝supp η^p_{i+½}（5 セル）上の m_ω・D_ω
    bound=[];ratio=[]
    for i in range(N):
        d=((pts-i)%N); d=np.where(d>N/2,d-N,d); mk=(d>=-2)&(d<=3)
        mw=np.sum(wr[mk]); Dw=0.5*np.sum((wr*e**2)[mk]); b=np.sqrt(mw*2*Dw); bound.append(b); ratio.append(abs(Fp_m[i])/b if b>0 else 0)
    bound=np.array(bound); ratio=np.array(ratio)
    Sum=np.sum(Fp_m**2/np.array([np.sum(wr[(((pts-i)%N)>=N-2)|(((pts-i)%N)<=3)]) for i in range(N)])); dEtot=np.sum(D); Lmax=cov.max()
    return dict(r=r,KW=KW,U=U,resE=np.abs(resE).max(),resEl=np.abs(resEl).max(),resP=np.abs(resP).max(),nf2=nf2,scale=scale,dEmax=np.abs(dE).max(),Dmin=D.min(),Dtot=dEtot,
                FEmax=np.abs(FE).max(),Fpmax=np.abs(Fp_m).max(),resP_m=resP_m,suppE=suppE,etamax=etamax,Lcov=(cov.min(),cov.max()),ratio_max=ratio.max(),sumbound=Sum,rhs=2*Lmax*dEtot,FE=FE_l,Fp=Fp_m)
if __name__=='__main__':
    jobs=[(r,KW,0.0) for r in (1e3,1e6) for KW in (1,4,8)]+[(r,KW,U) for r in (1e3,) for KW in (4,8) for U in (0.7,-2.0)]
    with Pool(10) as p: res=p.map(run,jobs,chunksize=1)
    base={(o['r'],o['KW']):o for o in res if o['U']==0.0}
    with open('s213_energy_flux.out','w') as f:
        for o in res:
            if o['U']==0.0:
                f.write("r=%g KW=%d｜2 エネルギー：max|ΔE_i−(F^E_{i−½}−F^E_{i+½}−D_i)|=%.3e（窓の外を 0：%.3e・max|ΔE|=%.3e・ρ_max‖f‖²比 %.1e）・min D_i=%.2e（≥0）・ΣD=%.4e｜3 運動量：max|η^p|=%.6f（≤1）・各点の覆う面の数 L=%s・max|F^p|/√(2m_ωD_ω)=%.3f・Σ|F^p|²/m_ω=%.3e≤2LΣD=%.3e（比 %.3f）・δP の収支の残差（台 [−2,3] のマスク）%.2e（ρ_max‖f‖² 比 %.1e）｜η^E の台（面 i=16・2・7・8・23・24 の d=x−x_i の範囲）%s\n"%(o['r'],o['KW'],o['resE'],o['resEl'],o['dEmax'],o['resEl']/o['scale'],o['Dmin'],o['Dtot'],o['etamax'],o['Lcov'],o['ratio_max'],o['sumbound'],o['rhs'],o['sumbound']/o['rhs'],o['resP_m'],o['resP_m']/o['scale'],o['suppE']))
            else:
                b=base[(o['r'],o['KW'])]
                f.write("r=%g KW=%d U=%+.1f｜4 シフト：max|F^{E′}−(F^E+UF^p)|=%.3e（|U||F^p|max=%.3e：相対 %.1e）・max|F^{p′}−F^p|=%.3e・D の差 %.3e\n"%(o['r'],o['KW'],o['U'],np.abs(o['FE']-(b['FE']+o['U']*b['Fp'])).max(),abs(o['U'])*b['Fpmax'],np.abs(o['FE']-(b['FE']+o['U']*b['Fp'])).max()/(abs(o['U'])*b['Fpmax']),np.abs(o['Fp']-b['Fp']).max(),abs(o['Dtot']-b['Dtot'])))
    print("done")
