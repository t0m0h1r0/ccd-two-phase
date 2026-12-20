# C：ノート 181 の 11 節の 4(d)・(c の境界の流束）・(e) と 6（J₁ の符号・尺度・二重の計上）の監査。numpy（倍精度）＋有理数の恒等式。
import numpy as np, sys
def circ_W(N):
    # W=(4C+11I)[4(2C²+20C+23I)]⁻¹（周期）
    Sh=np.roll(np.eye(N),-1,axis=1)   # (Sx)_i=x_{i+1}
    C=(Sh+Sh.T)/2; I=np.eye(N)
    return (4*C+11*I) @ np.linalg.inv(4*(2*C @ C+20*C+23*I))
def setup(N,alpha,muA,muB,x0=0.0):
    """点 x_i=(i−α)h，h=1/N。μ=μ_A（0<x<½）・μ_B（½<x<1）。第 1 界面 x=0 は点 −1 と 0 の間で、左（μ_B 側）の割合 α。第 2 界面 x=½。"""
    h=1.0/N; x=(np.arange(N)-alpha)*h
    mu=lambda y: np.where((np.mod(y,1.0)>0)&(np.mod(y,1.0)<0.5),muA,muB)
    return h,x,mu
def face_data(N,alpha,muA,muB):
    h,x,mu=setup(N,alpha,muA,muB)
    # 面 f=i+½ は点 i と i+1 の間（i=0..N−1，周期）。区間 [x_i,x_{i+1}] の J₀,J₁（面の中心から）を区分一定の μ で厳密に積分
    J0=np.zeros(N);J1=np.zeros(N);J2=np.zeros(N);xf=np.zeros(N)
    for i in range(N):
        a=x[i]; b=a+h; xc=(a+b)/2; xf[i]=xc
        # 区間内の界面の位置（0,½,1 の倍数）
        cuts=[a]+[c for c in (np.floor(a*2)/2+0.5,np.floor(a*2)/2+1.0) if a<c<b]+[b]
        for l,r in zip(cuts[:-1],cuts[1:]):
            m=float(mu(np.array([(l+r)/2]))[0]); 
            J0[i]+=(r-l)/m; J1[i]+=((r-xc)**2-(l-xc)**2)/2/m; J2[i]+=((r-xc)**3-(l-xc)**3)/3/m
    m_f=h/J0
    return h,x,xf,J0,J1,J2,m_f
def ops(N,alpha,muA,muB):
    h,x,xf,J0,J1,J2,m_f=face_data(N,alpha,muA,muB)
    B=np.zeros((N,N))
    for i in range(N): B[i,i]=-1; B[i,(i+1)%N]=1
    K0=B.T @ np.diag(m_f/h) @ B       # (1/h)·BᵀMB…（h=1 の無次元の K₀ に h を掛けて物理の剛性にする：K₀_phys=BᵀMB/h）
    # 無次元：K₀=BᵀM_fB（m_f/ h をここで物理に）。W_Γ は無次元の W と d_i=1/max(m)（物理の m を使う）
    Mf=np.diag(m_f)
    K0u=B.T @ Mf @ B                     # 無次元の K₀（m_f は物理の粘度）
    mm=np.array([max(m_f[(i-1)%N],m_f[i]) for i in range(N)])   # 点 i の両隣の面：i−½=面 i−1・i+½=面 i
    d=1.0/mm
    W=circ_W(N); Wg=W*np.minimum.outer(d,d)
    Kg=K0u+K0u @ Wg @ K0u
    return dict(h=h,x=x,xf=xf,J0=J0,J1=J1,B=B,Mf=Mf,K0=K0u,Wg=Wg,Kg=Kg,d=d,W=W,m_f=m_f)
# ---- (a) 一定粘度
o=ops(32,0.25,3.0,3.0); W=o['W']; L0=o['B'].T @ o['B']
print("(a) 一定粘度 μ=3：K_Γ−μ(L₀+L₀WL₀) の最大|成分|=",np.abs(o['Kg']-3*(L0+L0 @ W @ L0)).max())
# ---- (b)(c)(e) 半正定値・零空間・K₀≼K_Γ≼(12/5)K₀
for (N,alpha,r) in ((64,0.25,10),(64,0.25,1000),(64,0.7,1000),(128,0.05,1e3)):
    o=ops(N,alpha,1.0,float(r)); K0=o['K0']; Kg=o['Kg']
    # 定数の核を除いて：K₀ の正の固有空間
    ev,U=np.linalg.eigh(K0); keep=ev>1e-12*ev.max(); Uk=U[:,keep]/np.sqrt(ev[keep])
    Mw=Uk.T @ Kg @ Uk; Mw=(Mw+Mw.T)/2; lam=np.linalg.eigvalsh(Mw)
    print("(e) N=%d α=%.2f r=%g：K_Γ の最小固有値=%.2e・|K_Γ1|=%.1e・λ(K_Γ,K₀) の範囲 [%.6f, %.6f]（線 [1, 2.4]）"%(N,alpha,r,np.linalg.eigvalsh((Kg+Kg.T)/2).min(),np.abs(Kg @ np.ones(N)).max(),lam.min(),lam.max()))
# ---- (d) 共有の面の流束
o=ops(64,0.25,1.0,1000.0); B=o['B'];Mf=o['Mf'];K0=o['K0'];Wg=o['Wg'];Kg=o['Kg']
rng=np.random.default_rng(0); u=rng.standard_normal(64)
F=Mf @ B @ u+Mf @ B @ Wg @ K0 @ u
print("(d) K_Γu−BᵀF の最大|成分|=",np.abs(Kg @ u-B.T @ F).max()," ・ΣK_Γu（保存）=",abs((Kg @ u).sum())," ・流束の和の差：Σ_i(F_{i−½}−F_{i+½})=",abs((B.T @ F).sum()))
# ---- (c) 一定応力のアフィン周期：μu'=1。u_tot(x)=∫₀^x dy/μ(y)（周期部 ũ=u_tot−Λx）
for (N,alpha,r) in ((64,0.25,10),(64,0.25,1000)):
    o=ops(N,alpha,1.0,float(r)); h=o['h'];x=o['x']
    mu=lambda y: np.where((np.mod(y,1.0)>0)&(np.mod(y,1.0)<0.5),1.0,float(r))
    def U(y):  # u_tot(y)=∫_0^y 1/μ（0≤y<1 を区分で）、周期の足し上げ
        y=np.asarray(y,float); n=np.floor(y); f=y-n; Lam=0.5/1.0+0.5/r
        base=np.where(f<=0.5,f/1.0,0.5+(f-0.5)/r); return n*Lam+base
    Lam=0.5+0.5/r
    ut=U(x)                         # 拡張した（アフィン周期の）u_tot；x_i=(i−α)h は −αh<0 から
    ut=ut-ut.mean()
    # 周期部 ũ_i=u_tot(x_i)−Λ x_i ... 周期の作用素 K は ũ に作用。ここでは N 点の拡張：u_ext が 1 周期 [0,N) の点列で u_{i+N}=u_i+Λ
    # 面 f=i+½ の差：Bu_ext（i=N−1 の面は u_ext[N]−u_ext[N−1]=u_ext[0]+Λ−u_ext[N−1]）
    ue=U(x)
    Bu_ext=np.array([ (ue[(i+1)%N]+(Lam if i==N-1 else 0.0))-ue[i] for i in range(N)])
    F0=o['m_f']*Bu_ext
    print("(c) N=%d α=%.2f r=%g：拡張した差（アフィンの境界の流束を含む）での m_f Bu の最小・最大＝%.12f・%.12f（μu′=1 なら 1）"%(N,alpha,r,F0.min(),F0.max()))
    # ũ_i=u_tot(x_i)−Λx_i（周期）。アフィン部 Λx の拡張した差は全ての面で Λh：a=K₀(Λx)=Λh·Bᵀm_f（面の粘度の差だけ＝界面の面の周りに局在）
    ut_per=ue-Lam*x
    a_=Lam*o['h']*(o['B'].T @ o['m_f'])
    K0u=o['K0'] @ ut_per; Kgu=o['Kg'] @ ut_per
    g=-a_
    print("   K₀ũ−(−a) の最大=%.2e（a=K₀(Λx) の局在：非零の節点数 %d）"%(np.abs(K0u-g).max(),int((np.abs(a_)>1e-12*np.abs(a_).max()).sum())))
    tail=o['K0'] @ o['Wg'] @ g
    print("   K_Γũ−(g+K₀W_Γg) の最大=%.2e（拡張した差で組んだ右辺なら厳密に成る）・K_Γũ−g（局所の境界の項 g だけを右辺にした場合の残り）の最大=%.2e・|g|max=%.3g・|K₀W_Γg| の最大=%.3g（非零の節点数 %d）"%(np.abs(Kgu-(g+tail)).max(),np.abs(Kgu-g).max(),np.abs(g).max(),np.abs(tail).max(),int((np.abs(tail)>1e-10*np.abs(tail).max()).sum())))
# ---- 6 J₁
print("---- 6 ----")
for N in (64,):
    for alpha in (0.25,0.7):
        o=ops(N,alpha,1.0,1000.0); h=o['h']; J0=o['J0'];J1=o['J1']
        i=int(np.argmax(np.abs(J1)))
        # 界面を含む区間：左の相の割合は面の左端から（左=μ_B(1000)，右=μ_A(1)：第 1 界面 x=0）
        a_left=alpha  # 第 1 界面：区間の左側（x<0）が μ_B で長さ αh
        pred=h**2*a_left*(1-a_left)*(1/1.0-1/1000.0)/2   # 左 μ_A'=μ_B=1000, 右=1：(1/μ_右−1/μ_左)
        print("N=%d α=%.2f：数値の J₁（界面の区間）=%.6e・B の式 h²α(1−α)(1/μ_右−1/μ_左)/2=%.6e（左=μ_B：1000，右=1）"%(N,alpha,J1[i],pred))
# ---- 6 二重の計上：試験 2（u=sin(4πx)/(4πμ)）の節点の残差 r=(Ku)/h²−f（f=4π sin 4πx）
print("---- 6 二重の計上：試験 2 の節点の残差（界面の近く＝界面から 3 点以内の最大｜遠く＝その外の最大）----")
def test2(N,alpha,r):
    o=ops(N,alpha,1.0,float(r)); h=o['h']; x=o['x']
    mu=lambda y: np.where((np.mod(y,1.0)>0)&(np.mod(y,1.0)<0.5),1.0,float(r))
    u=np.sin(4*np.pi*x)/(4*np.pi*mu(x)); f=4*np.pi*np.sin(4*np.pi*x)
    ff=4*np.pi*np.sin(4*np.pi*o['xf'])
    J0,J1,B,m=o['J0'],o['J1'],o['B'],o['m_f']
    corr=B.T @ (m*J1*ff)                       # Bᵀ[m J₁ f_f]（補正した流束 m(Δu+J₁f_f) の追加分）
    res={}
    res['K0']=(o['K0'] @ u)/h**2-f
    res['K0+J1']=(o['K0'] @ u+corr)/h**2-f
    res['KG']=(o['Kg'] @ u)/h**2-f
    res['KG+J1']=(o['Kg'] @ u+corr)/h**2-f
    # 界面の近く：第 1 界面 x=0（点 0 の近く）・第 2 界面 x=½（点 N/2 の近く）
    idx=np.arange(N); near=np.zeros(N,bool)
    for c in (0,N//2):
        near|=np.minimum((idx-c)%N,(c-idx)%N)<=3
    return {k:(np.abs(v[near]).max(),np.abs(v[~near]).max()) for k,v in res.items()}
for r in (10,1000):
    prev=None
    print("r=%g，α=0.25："%r)
    for N in (32,64,128,256):
        t=test2(N,0.25,r)
        line="  N=%3d  "%N+"  ".join("%s: %.2e|%.2e"%(k,a,b) for k,(a,b) in t.items())
        if prev: line+="  【近くの次数 K0=%.2f K0+J1=%.2f KG=%.2f KG+J1=%.2f】"%tuple(np.log2(prev[k][0]/t[k][0]) for k in t)
        print(line); prev=t
print("---- 6 節点ごと：第 1 界面（x=0）の周りの ρ=K₀ の残差・e=K_Γ−K₀ の寄与・Δ=J₁ 補正の寄与（N=128，r=1000，α=0.25，各 /h²−f の単位）----")
N=128;r=1000;alpha=0.25
o=ops(N,alpha,1.0,float(r)); h=o['h']; x=o['x']
mu=lambda y: np.where((np.mod(y,1.0)>0)&(np.mod(y,1.0)<0.5),1.0,float(r))
u=np.sin(4*np.pi*x)/(4*np.pi*mu(x)); f=4*np.pi*np.sin(4*np.pi*x); ff=4*np.pi*np.sin(4*np.pi*o['xf'])
rho=(o['K0'] @ u)/h**2-f; e=((o['Kg']-o['K0']) @ u)/h**2; D=(o['B'].T @ (o['m_f']*o['J1']*ff))/h**2
for i in list(range(N-4,N))+list(range(0,5)):
    print("  節点 %4d (x=%+.4f)：ρ=%+.4e  e=%+.4e  Δ=%+.4e  ρ+Δ=%+.4e  ρ+e=%+.4e  ρ+e+Δ=%+.4e"%(i,(x[i]+0.5)%1-0.5,rho[i],e[i],D[i],rho[i]+D[i],rho[i]+e[i],rho[i]+e[i]+D[i]))
print("---- 6 試験 3（f が界面で非零）：u=[1−cos 4πx+sin 4πx]/(4πμ)，f=4π(sin 4πx−cos 4πx)，r=1000，α=0.25 ----")
def test3(N,alpha,r):
    o=ops(N,alpha,1.0,float(r)); h=o['h']; x=o['x']
    mu=lambda y: np.where((np.mod(y,1.0)>0)&(np.mod(y,1.0)<0.5),1.0,float(r))
    u=(1-np.cos(4*np.pi*x)+np.sin(4*np.pi*x))/(4*np.pi*mu(x))
    F=lambda y:4*np.pi*(np.sin(4*np.pi*y)-np.cos(4*np.pi*y))
    f=F(x); ff=F(o['xf']); B,m,J1=o['B'],o['m_f'],o['J1']
    corr=B.T @ (m*J1*ff)
    idx=np.arange(N); near=np.zeros(N,bool)
    for c in (0,N//2): near|=np.minimum((idx-c)%N,(c-idx)%N)<=3
    res={'K0':(o['K0'] @ u)/h**2-f,'K0+J1':(o['K0'] @ u+corr)/h**2-f,'KG':(o['Kg'] @ u)/h**2-f,'KG+J1':(o['Kg'] @ u+corr)/h**2-f}
    return {k:(np.abs(v[near]).max(),np.abs(v[~near]).max()) for k,v in res.items()}
prev=None
for N in (32,64,128,256):
    t=test3(N,0.25,1000)
    line="  N=%3d  "%N+"  ".join("%s: %.2e|%.2e"%(k,a,b) for k,(a,b) in t.items())
    if prev: line+="  【近くの次数 "+" ".join("%s=%.2f"%(k,np.log2(prev[k][0]/t[k][0])) for k in t)+"】"
    print(line); prev=t
print("---- 6 補正を内側の K₀u にも入れる：K_Γ^c u = v+K₀W_Γv，v=K₀u+Bᵀ[m J₁ f_f]（試験 3・試験 2，r=1000）----")
def testc(N,alpha,r,which):
    o=ops(N,alpha,1.0,float(r)); h=o['h']; x=o['x']
    mu=lambda y: np.where((np.mod(y,1.0)>0)&(np.mod(y,1.0)<0.5),1.0,float(r))
    if which==3:
        u=(1-np.cos(4*np.pi*x)+np.sin(4*np.pi*x))/(4*np.pi*mu(x)); F=lambda y:4*np.pi*(np.sin(4*np.pi*y)-np.cos(4*np.pi*y))
    else:
        u=np.sin(4*np.pi*x)/(4*np.pi*mu(x)); F=lambda y:4*np.pi*np.sin(4*np.pi*y)
    f=F(x); ff=F(o['xf']); B,m,J1=o['B'],o['m_f'],o['J1']
    corr=B.T @ (m*J1*ff); v=o['K0'] @ u+corr
    kc=v+o['K0'] @ o['Wg'] @ v
    idx=np.arange(N); near=np.zeros(N,bool)
    for c in (0,N//2): near|=np.minimum((idx-c)%N,(c-idx)%N)<=3
    rr=kc/h**2-f
    return np.abs(rr[near]).max(),np.abs(rr[~near]).max()
for which in (3,2):
    prev=None
    for N in (32,64,128,256):
        a,b=testc(N,0.25,1000,which)
        print("  試験 %d N=%3d K_Γ^c：近く %.2e｜遠く %.2e%s"%(which,N,a,b,("  【近くの次数 %.2f・遠くの次数 %.2f】"%(np.log2(prev[0]/a),np.log2(prev[1]/b)) if prev else "")))
        prev=(a,b)
