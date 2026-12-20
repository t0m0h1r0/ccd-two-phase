# 順 1'：(a) 門 G_T ≤ Π g_n と (d) K_test=(K−Kᵀ)/2+Ṁ/2（K=N+UC）の診断。s185 の複製（Amat に K_test の選択・Π g の積を追加）。元：順 1：P4 の判定の試験 B（U=v・固定の物理時間：界面が 0.25 進む）。方式：配置の形（ライブラリの CCD の内部 2 行＋挿入点とその両隣の P4 の行）の jet・五次エルミート・ガレルキン（試験＝試行）・二相（2 界面）。CCD の結果ではなく P4 挿入の試作。
# 小さい行列：RK4 の 1 段を行列にして ①②④ を出す：M u̇=−(N+UC)u（A(t)=−M⁻¹(N+UC)）・通過は M-直交射影（行列 Π：u_new=M_a⁻¹Q u）。
import numpy as np, sys, io, contextlib
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    import s161_ccd_galerkin_twophase as S
from scipy.linalg import sqrtm, eigh
U=1.0
import os
GAP=os.environ.get('GAP','euler'); KTEST=os.environ.get('KTEST','0')=='1'; DELF=float(os.environ.get('DELF','1e-6'))
CAPF=float(os.environ.get('CAPF','1.5')); GEOF=float(os.environ.get('GEOF','0.5'))
def crossing_matrix(geo,tc,eps):
    sb=S.system_nonN(geo,tc-eps); sa=S.system_nonN(geo,tc+eps)
    xs_b,Psi_b,Mb=sb['xs'],sb['Psi'],sb['M']; xs_a,Psi_a,Ma,rho_a=sa['xs'],sa['Psi'],sa['M'],sa['rho']
    M=len(xs_a); Q=np.zeros((M,len(xs_b)))
    for e in range(M):
        jj=(e+1)%M; a0=xs_a[e]; a1=a0+((xs_a[jj]-xs_a[e])%1.0)
        cuts=[a0,a1]+[xb+sh for xb in xs_b for sh in (0.0,1.0) if a0<xb+sh<a1]    # b の節点で要素を分割（u_h^b は b の節点で滑らかさが落ちる）
        cuts=sorted(set(cuts))
        for lo,hi in zip(cuts[:-1],cuts[1:]):
            xq=0.5*(hi-lo)*(S.G8)+0.5*(hi+lo); w=0.5*(hi-lo)*S.W8
            Phi_a,idx_a=S.hermite_eval(xs_a,e,Psi_a,xq%1.0 if False else xq); psi_a=np.dot(Phi_a,Psi_a[idx_a,:])
            psib=np.zeros((len(xq),len(xs_b)))
            for qi,xqq in enumerate(xq):
                eb=(np.searchsorted(xs_b,xqq%1.0,side='right')-1)%len(xs_b)
                Phi_b,idx_b=S.hermite_eval(xs_b,eb,Psi_b,np.array([xqq%1.0]))
                psib[qi]=np.dot(Phi_b[0],Psi_b[idx_b,:])
            Q+=rho_a[e]*np.einsum('q,qk,qj->kj',w,psi_a,psib)
    return np.linalg.solve(Ma,Q),Mb,Ma
def msqrt(M):
    w,V=eigh(0.5*(M+M.T)); return (V*np.sqrt(np.maximum(w,1e-300))) @ V.T, (V/np.sqrt(np.maximum(w,1e-300))) @ V.T
def mnorm_gain(P,Mto,Mfrom):
    S1,_=msqrt(Mto); _,S2inv=msqrt(Mfrom); return np.linalg.norm(S1 @ P @ S2inv,2)
def run(N,r,dtf=0.05,T=0.25,theta0=0.5,verbose=False):
    h=1.0/N; k=N//4; k2=(3*N)//4; X0=[k*h+theta0*h,k2*h+0.1*h]; geo=S.Geo(N,r,X0)
    # 通過の時刻：各界面が節点を越える時刻（0<t≤T）
    tcs=[]
    for X in X0:
        j=int(np.ceil(X/h+1e-12)); 
        while (j*h-X)/U<=T+1e-12: tcs.append(((j*h-X)/U)); j+=1
    import os; tcs=sorted(tcs); eps=float(os.environ.get('EPSF','1e-5'))*h
    xs,ids,v,ins,rho=geo.build(0.0); u=S.f(xs); u0=u.copy()
    M0,C0,N0,_,_,_,_=S.system(geo,0.0); one=np.ones(len(u))
    mass0=one @ M0 @ one; P0=one @ M0 @ u; E0=0.5*u @ M0 @ u
    logprod=0.0; cls={'通常':0.0,'通過の直前':0.0,'通過':0.0,'隙間':0.0,'通過の直後':0.0}; tlast=None; t=0.0; Pfull=np.eye(len(u)); gmax=1.0; gcross=1.0; ident=0.0; nstep=0; Mcur=M0; idcheck=[]
    def Amat(tt,side=0):
        if side: tt=tt
        Mm,C,Nm,_,_,_,_=S.system(geo,tt); K=Nm+U*C
        if KTEST:
            dl=DELF*h; Md=(S.system_nonN(geo,tt+dl)['M']-S.system_nonN(geo,tt-dl)['M'])/(2*dl); K=0.5*(K-K.T)+0.5*Md
        return np.linalg.solve(Mm,-K),Mm,C,Nm
    events=[(tc,'c') for tc in tcs]+[(T,'e')]; ci=0
    for (te,kind) in events:
        tend=te-(eps if kind=='c' else 0.0)
        while t<tend-1e-15:
            A1,M1,C1,N1=Amat(t+(eps if (ci>0 and abs(t-tcs[ci-1]-eps)<1e-12) else 0.0)) if False else Amat(t)
            sp=np.abs(np.linalg.eigvals(A1)).max(); rem=tend-t
            d=min(dtf*h,CAPF/max(sp,1e-9),rem)
            if kind=='c' and rem>2*eps: d=min(d,GEOF*rem)          # 通過の直前は幾何的に縮める（M(t) が θ→0 で急変する）
            if tlast is not None: d=min(d,max(GEOF*(t-tlast),2*eps))   # 通過の直後は幾何的に伸ばす
            d=min(d,rem)
            A2,M2,_,_=Amat(t+d/2); A3,M3,_,_=Amat(t+d)
            I=np.eye(len(u)); K1=A1; K2=A2 @ (I+d/2*K1); K3=A2 @ (I+d/2*K2); K4=A3 @ (I+d*K3)
            Pst=I+d/6*(K1+2*K2+2*K3+K4)
            g=mnorm_gain(Pst,M3,M1); gmax=max(gmax,g); logprod+=np.log(g)
            near_next=(kind=='c' and (tend-t)<0.06*h); near_last=(tlast is not None and (t-tlast)<0.06*h)
            cls['通過の直前' if near_next else ('通過の直後' if near_last else '通常')]+=np.log(g)
            if verbose and g>1+1e-6: print('  step t/h=%.5f d/h=%.3e g=%.4f sp*h=%.1f'%(t/h,d/h,g,sp*h))
            if nstep%max(1,int(0.05/(dtf*h)/ (1)))==0 and len(idcheck)<8:
                dl=1e-6*h; Mp=S.system_nonN(geo,t+dl)['M']; Mm_=S.system_nonN(geo,t-dl)['M']; Md=(Mp-Mm_)/(2*dl)
                R=Md-(N1+N1.T)-U*(C1+C1.T); idcheck.append(np.abs(R).max()/max(np.abs(Md).max(),1e-300))
            u=Pst @ u; Pfull=Pst @ Pfull; t+=d; nstep+=1
        if kind=='c':
            Pi,Mb,Ma=crossing_matrix(geo,te,eps)
            gc=mnorm_gain(Pi,Ma,Mb); gcross=max(gcross,gc); logprod+=np.log(gc); cls['通過']+=np.log(gc); u=Pi @ u; Pfull=Pi @ Pfull
            Ag,Mg,_,_=Amat(te+eps); Eg=(np.eye(len(u))+2*eps*Ag) if GAP=='euler' else (np.eye(len(u)) if GAP=='none' else np.linalg.solve(np.eye(len(u))-eps*Ag,np.eye(len(u))+eps*Ag))          # 通過の隙間（tc−ε→tc+ε・2ε）の時間を前進オイラー 1 段で進める（飛ばすと N 個の通過で全体 ≈2ε·(N/2) の時間がずれる）
            lg_=np.log(mnorm_gain(Eg,Mg,Ma)); logprod+=lg_; cls['隙間']+=lg_; u=Eg @ u; Pfull=Eg @ Pfull; t=te+eps; tlast=te; ci+=1
    MT,CT,NT,xsT,_,_,rhoT=S.system(geo,T)
    uex=S.f((xsT-U*T)%1.0)       # 厳密解：u(x,T)=f(x−UT)（界面の点の位置の値も同じ式）
    err=np.abs(u-uex); near=np.zeros(len(u),bool)
    for Xc in X0:
        Xt=(Xc+U*T)%1.0; near|=np.minimum(np.abs(xsT-Xt),1-np.abs(xsT-Xt))<=2*h
    GT=mnorm_gain(Pfull,MT,M0)
    # 定数場への影響：u0=1 の厳密な発展（Pfull@1）
    drift=np.abs(Pfull @ np.ones(len(u))-1).max()
    return dict(cls=cls,logprod=logprod,drift=drift,N=N,r=r,dtf=dtf,ncross=len(tcs),nstep=nstep,err=err.max(),errnear=err[near].max(),GT=GT,gstep=gmax,gcross=gcross,ident=max(idcheck) if idcheck else np.nan,
                dm=(np.ones(len(u)) @ MT @ np.ones(len(u))-mass0)/mass0,dP=(np.ones(len(u)) @ MT @ u-P0)/abs(P0),dE=(0.5*u @ MT @ u-E0)/E0)
if __name__=='__main__':
    N=int(sys.argv[1]); r=float(sys.argv[2]); dtf=float(sys.argv[3]) if len(sys.argv)>3 else 0.05
    d=run(N,r,dtf)
    print("K_test=%s δ=%gh Π g=%.8f（log %.3e）G_T=%.8f 門 G_T≤Πg：%s｜定数場 u0=1 の最大のずれ %.2e"%(KTEST,DELF,np.exp(d['logprod']),d['logprod'],d['GT'],d['GT']<=np.exp(d['logprod'])*(1+1e-9),d['drift']))
    print("   log Π g の内訳（区間別）："+"・".join("%s %.3e（%.0f%%）"%(k_,v_,100*v_/d['logprod'] if d['logprod'] else 0) for k_,v_ in d['cls'].items()))
    print("N=%d r=%g Δt=%gh：通過 %d 回・段 %d｜err=%.3e 界面の近く %.3e｜G_T=%.12f g_step 最大=%.12f g_cross 最大=%.12f｜恒等式の残差(相対)=%.2e｜Δmass=%.1e ΔP=%.2e ΔE=%.3e"%(d['N'],d['r'],d['dtf'],d['ncross'],d['nstep'],d['err'],d['errnear'],d['GT'],d['gstep'],d['gcross'],d['ident'],d['dm'],d['dP'],d['dE']))
