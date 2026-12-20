# C：その 183（変分型の曲率）の 1〜5 の独立の代数・数値（周期・h=1 の環）。CCD の内部の結合の 2 行から作用素を自分で組む。
import numpy as np, sympy as sp
np.set_printoptions(linewidth=200)
# ---------- (1) 記号の恒等式
c=sp.symbols('c'); q=2*c**2+20*c+23
d1sq=81*(1-c**2)*(c+4)**2/q**2; r2=15*(1-c)**4/q**2; mD2=3*(1-c)*(19+11*c)/q
print("(1) −D̂₂−(|D̂₁|²+R̂²) =",sp.simplify(mD2-d1sq-r2))
def ops(N):
    th=2*np.pi*np.arange(N)/N; cc=np.cos(th); ss=np.sin(th); qq=2*cc**2+20*cc+23
    d1=1j*9*ss*(cc+4)/qq; d2=-3*(1-cc)*(19+11*cc)/qq; R=np.sqrt(15)*(1-cc)**2/qq
    F=lambda s,x: np.real(np.fft.ifft(np.reshape(s,(-1,)+(1,)*(np.ndim(x)-1))*np.fft.fft(x,axis=0),axis=0))
    return th,cc,ss,qq,d1,d2,R,F
# ---------- ライブラリの結合の 2 行から D₁,D₂ を直に作る（記号 d1,d2 と同じか）
N=24
S=np.roll(np.eye(N),1,axis=1)   # (Sx)_i=x_{i+1}
I=np.eye(N); C=(S+S.T)/2; Dd=(S-S.T)/2
A=np.block([[I+7*C/8,-Dd/8],[9*Dd/4,I-C/4]]); B=np.vstack([15*Dd/8,6*(C-I)])
X=np.linalg.solve(A,B)          # u→(v;w)
D1m=X[:N]; D2m=X[N:]
th,cc,ss,qq,d1,d2,R,F=ops(N)
def circ_from_symbol(s):
    return np.real(np.fft.ifft(s[:,None]*np.fft.fft(np.eye(N),axis=0),axis=0))
print("   ライブラリの行から作った D₁−記号の D₁ =",np.abs(D1m-circ_from_symbol(d1)).max(),"・D₂ の差=",np.abs(D2m-circ_from_symbol(d2)).max())
Rm=circ_from_symbol(R); print("   R の対称性：",np.abs(Rm-Rm.T).max(),"・R1=",np.abs(Rm @ np.ones(N)).max(),"・D₁ᵀ+D₁=",np.abs(D1m+D1m.T).max())
print("   −D₂−(D₁ᵀD₁+RᵀR)（行列）=",np.abs(-D2m-(D1m.T @ D1m+Rm.T @ Rm)).max())
Dp=D1m+Rm; Dm=D1m-Rm
# ---------- (1) 勾配・線形化
rng=np.random.default_rng(1)
phi=lambda s:np.sqrt(1+s*s); g=lambda s:s/np.sqrt(1+s*s)
def E(f): return 0.5*np.sum(phi(Dp @ f)+phi(Dm @ f))
def kappa(f):
    p=Dp @ f; m=Dm @ f; a=(g(p)+g(m))/2; b=(g(p)-g(m))/2
    return D1m @ a-Rm @ b, a, b
f=rng.standard_normal(N)
kap,a,b=kappa(f)
fd=np.array([(E(f+1e-6*e)-E(f-1e-6*e))/2e-6 for e in np.eye(N)])
print("(1) ∇E の有限差分 −(−κ) の最大差=",np.abs(fd+kap).max()," （κ=−∇E/(σh)）")
f=1e-3*rng.standard_normal(N); kap,_,_=kappa(f); print("   線形化：κ−D₂f の相対=",np.abs(kap-D2m @ f).max()/np.abs(D2m @ f).max())
# 次数：滑らかな固定の形
print("   滑らかな固定の形 f=A sin(2πx)，A=0.1（h=1/N）での ‖Rf‖∞（h³ に比例するか）と E の ± の補正：")
for N2 in (16,32,64,128):
    th2,cc2,ss2,qq2,d12,d22,R2,F2=ops(N2); h2=1.0/N2; x=np.arange(N2)*h2
    f2=0.1*np.sin(2*np.pi*x)
    Rf=F2(R2/h2,f2); p=F2(d12/h2+R2/h2,f2); m=F2(d12/h2-R2/h2,f2); p0=F2(d12/h2,f2)
    Epm=0.5*h2*np.sum(phi(p)+phi(m)); E0=h2*np.sum(phi(p0))
    print("     N=%3d  ‖Rf‖∞=%.3e  E_±−E_(D₁のみ)=%.3e"%(N2,np.abs(Rf).max(),Epm-E0))
# ---------- (2) hRf の復元・転置の解
N=32
S=np.roll(np.eye(N),1,axis=1); I=np.eye(N); C=(S+S.T)/2; Dd=(S-S.T)/2; L=2*I-S-S.T
A=np.block([[I+7*C/8,-Dd/8],[9*Dd/4,I-C/4]]); B=np.vstack([15*Dd/8,6*(C-I)])
th,cc,ss,qq,d1,d2,R,F=ops(N)
Rm=np.real(np.fft.ifft(R[:,None]*np.fft.fft(np.eye(N),axis=0),axis=0)); D1m=np.real(np.fft.ifft(d1[:,None]*np.fft.fft(np.eye(N),axis=0),axis=0))
f=rng.standard_normal(N); vw=np.linalg.solve(A,B @ f); w=vw[N:]
hRf=np.sqrt(15)*(-11*L @ f/45-(29*I+4*C) @ w/135)
print("(2) hRf の復元の残差=",np.abs(hRf-Rm @ f).max())
Dp=D1m+Rm; Dm=D1m-Rm
p=Dp @ f; m=Dm @ f; a=(g(p)+g(m))/2; b=(g(p)-g(m))/2
kd=D1m @ a-Rm @ b
rhs=np.concatenate([a,-np.sqrt(15)*(29*I+4*C) @ b/135])
y=np.linalg.solve(A.T,rhs)
kt=-(B.T @ y-11*np.sqrt(15)*L @ b/45)
print("   転置の解の κ−直の κ の残差=",np.abs(kt-kd).max())
# ---------- (3) 共有の流束
Q=(2*C @ C+20*C+23*I)/45
print("(3) Q−(I−4L/15+L²/90) =",np.abs(Q-(I-4*L/15+L @ L/90)).max())
hk=kd
Phi=(I+S) @ (C+4*I) @ a/10+(S-I) @ (np.sqrt(15)*L @ b/180-(4*I/15-L/90) @ hk)
print("   (I−S⁻¹)Φ−hκ の残差=",np.abs((I-S.T) @ Phi-hk).max(),"・Σκ=",abs(kd.sum()))
# Φ の局所性：κ を含む（暗黙）か
Phi_loc=(I+S) @ (C+4*I) @ a/10+(S-I) @ (np.sqrt(15)*L @ b/180)
print("   Φ の κ の項の大きさ（相対）=",np.abs((S-I) @ ((4*I/15-L/90) @ hk)).max()/np.abs(Phi).max())
# ---------- (4) 水平の並進の反例
def eta(Nn,A_,ph):
    th,cc,ss,qq,d1,d2,R,F=ops(Nn)
    j=np.arange(Nn); f=A_*np.sin(np.pi*j/2+ph)
    D1f=F(d1,f); Rf=F(R,f); p=D1f+Rf; m=D1f-Rf
    a=(g(p)+g(m))/2; b=(g(p)-g(m))/2
    kap=F(d1,a)-F(R,b)
    return abs(kap @ D1f)/np.sum(np.abs(kap)), f, kap, D1f
print("(4) ηx（A=1/2，φ=π/8）N=16,32,64,128：",[round(eta(Nn,0.5,np.pi/8)[0],5) for Nn in (16,32,64,128)])
# E の展開
for A_ in (0.05,0.1,0.2):
    Nn=64; th,cc,ss,qq,d1,d2,R,F=ops(Nn); j=np.arange(Nn); ph=np.pi/8
    f=A_*np.sin(np.pi*j/2+ph); D1f=F(d1,f); Rf=F(R,f)
    Enum=0.5*np.sum(phi(D1f+Rf)+phi(D1f-Rf))/Nn
    beta=A_*np.sqrt(-d2[Nn//4].real); al=np.arctan(np.sqrt(15)/36)
    Eser=1+beta**2/4-beta**4*(3+np.cos(4*ph)*np.cos(4*al))/64
    print("   A=%.2f：β=%.4f  E/(σNh) 数値=%.10f  展開=%.10f  差=%.2e（β⁶=%.2e）"%(A_,beta,Enum,Eser,Enum-Eser,beta**6))
print("   位相 φ=0 と π/8 の E の差（A=0.2，N=64）=",end=" ")
def Eof(A_,ph,Nn=64):
    th,cc,ss,qq,d1,d2,R,F=ops(Nn); j=np.arange(Nn); f=A_*np.sin(np.pi*j/2+ph); D1f=F(d1,f); Rf=F(R,f)
    return 0.5*np.sum(phi(D1f+Rf)+phi(D1f-Rf))/Nn
print(Eof(0.2,0.0)-Eof(0.2,np.pi/8))
print("   滑らかな形 f=A sin(2πj/N)（A=1/2，h=1）の ηx（N=32,64,128）：",[round((lambda Nn:(lambda ff:(lambda th,cc,ss,qq,d1,d2,R,F:(lambda D1f,Rf:(lambda a,b:abs((F(d1,a)-F(R,b)) @ D1f)/np.sum(np.abs(F(d1,a)-F(R,b))))( (g(D1f+Rf)+g(D1f-Rf))/2,(g(D1f+Rf)-g(D1f-Rf))/2))(F(d1,ff),F(R,ff)))(*ops(Nn)))(0.5*np.sin(2*np.pi*np.arange(Nn)/Nn)))(Nn),5) for Nn in (32,64,128)])
# ---------- (4b) 滑らかな固定の形（非対称）の ηx（h=1/N・物理の座標）
print("(4b) 滑らかな固定の形 f(x)=0.1[sin2πx+0.5 sin(4πx+1)]・ηx（N=32,64,128,256）：")
def eta_phys(Nn):
    th,cc,ss,qq,d1,d2,R,F=ops(Nn); h=1.0/Nn; x=np.arange(Nn)*h
    f=0.1*(np.sin(2*np.pi*x)+0.5*np.sin(4*np.pi*x+1))
    D1f=F(d1/h,f); Rf=F(R/h,f); p=D1f+Rf; m=D1f-Rf
    a=(g(p)+g(m))/2; b=(g(p)-g(m))/2; kap=F(d1/h,a)-F(R/h,b)
    return abs(kap @ D1f)/np.sum(np.abs(kap))
print("    ",[float("%.3e"%eta_phys(Nn)) for Nn in (32,64,128,256)])
# ---------- (5) パラメトリック
def parts(Nn):
    th,cc,ss,qq,d1,d2,R,F=ops(Nn); return d1,R,F
def Epar(X,d1,R,F):
    Dp=F(d1+R,X); Dm=F(d1-R,X)
    return 0.5*np.sum(np.linalg.norm(Dp,axis=1)+np.linalg.norm(Dm,axis=1))
def Fpar(X,d1,R,F):
    Dp=F(d1+R,X); Dm=F(d1-R,X)
    tp=Dp/np.linalg.norm(Dp,axis=1)[:,None]; tm=Dm/np.linalg.norm(Dm,axis=1)[:,None]
    a=(tp+tm)/2; b=(tp-tm)/2
    return F(d1,a)-F(R,b)            # =−∇E
def area(X,d1,R,F):
    DX=F(d1,X); return 0.5*np.sum(X[:,0]*DX[:,1]-X[:,1]*DX[:,0])
Nn=32; d1,R,F=parts(Nn)
rng=np.random.default_rng(5)
t=2*np.pi*np.arange(Nn)/Nn
X=np.stack([np.cos(t)*(1+0.1*np.cos(3*t)),np.sin(t)*(1+0.1*np.sin(2*t))],1)+0.01*rng.standard_normal((Nn,2))
Fv=Fpar(X,d1,R,F)
fd=np.zeros_like(X)
for i in range(Nn):
    for k in range(2):
        e=np.zeros_like(X); e[i,k]=1e-6
        fd[i,k]=(Epar(X+e,d1,R,F)-Epar(X-e,d1,R,F))/2e-6
print("(5) F+∇E の有限差分の最大差=",np.abs(Fv+fd).max()," ・ΣF=",np.abs(Fv.sum(axis=0)).max()," ・ΣX×F=",abs(np.sum(X[:,0]*Fv[:,1]-X[:,1]*Fv[:,0])))
# 一様な円と非等間隔の円：gL=κ*gV
def circle(Nn,pert=0.0):
    t=2*np.pi*np.arange(Nn)/Nn+pert*np.sin(2*np.pi*np.arange(Nn)/Nn*3)
    return np.stack([np.cos(t),np.sin(t)],1)
for Nn in (32,64):
    d1,R,F=parts(Nn)
    for pert in (0.0,0.02,0.1):
        X=circle(Nn,pert)
        gL=np.zeros_like(X); gV=np.zeros_like(X)
        for i in range(Nn):
            for k in range(2):
                e=np.zeros_like(X); e[i,k]=1e-6
                gL[i,k]=(Epar(X+e,d1,R,F)-Epar(X-e,d1,R,F))/2e-6
                gV[i,k]=(area(X+e,d1,R,F)-area(X-e,d1,R,F))/2e-6
        ks=np.sum(gL*gV)/np.sum(gV*gV)       # 最良の κ*
        r=gL-ks*gV
        print("   N=%2d 円の周期の乱れ %.2f：κ*=%.5f（1/R=1）・‖gL−κ*gV‖/‖gL‖=%.3e"%(Nn,pert,ks,np.linalg.norm(r)/np.linalg.norm(gL)))
print("(5b) 非等間隔：点の位置の乱数のゆらぎ（間隔の割合 j）：")
for Nn in (32,64):
    d1,R,F=parts(Nn)
    for jit in (0.05,0.2):
        rg=np.random.default_rng(11)
        t=2*np.pi*(np.arange(Nn)+jit*rg.uniform(-1,1,Nn))/Nn
        X=np.stack([np.cos(t),np.sin(t)],1)
        gL=np.zeros_like(X); gV=np.zeros_like(X)
        for i in range(Nn):
            for k in range(2):
                e=np.zeros_like(X); e[i,k]=1e-6
                gL[i,k]=(Epar(X+e,d1,R,F)-Epar(X-e,d1,R,F))/2e-6
                gV[i,k]=(area(X+e,d1,R,F)-area(X-e,d1,R,F))/2e-6
        ks=np.sum(gL*gV)/np.sum(gV*gV); r=gL-ks*gV
        print("   N=%2d ゆらぎ %.2f：κ*=%.4f・‖gL−κ*gV‖/‖gL‖=%.3e"%(Nn,jit,ks,np.linalg.norm(r)/np.linalg.norm(gL)))
