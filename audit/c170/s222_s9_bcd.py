# C：9 節の (b) 補正つきの結合の 2 行の恒等式・(c) 内部で δv=0 を満たす局所の R の可否・(d) 三次の障害
import sympy as sp, numpy as np
rng=np.random.default_rng(1)
# ---------- (b) 環 N=20 で厳密な有理数の恒等式（H・R・z は乱数。H は対角＋1 つの 3×3 の塊）
N=20
def circ(coefs):   # coefs: {shift:value}，(Sx)_i=x_{i+1}
    M=sp.zeros(N,N)
    for k,v in coefs.items():
        for i in range(N): M[i,(i+k)%N]+=v
    return M
R_=sp.Rational
Q=circ({-2:R_(1,90),-1:R_(20,90),0:R_(48,90),1:R_(20,90),2:R_(1,90)})
P=circ({2:R_(1,20),1:R_(2,5),-1:-R_(2,5),-2:-R_(1,20)})
Z=circ({2:R_(11,60),1:R_(4,15),0:-R_(9,10),-1:R_(4,15),-2:R_(11,60)})
Cc=(circ({1:1})+circ({-1:1}))/2; Dd=(circ({1:1})-circ({-1:1}))/2; I=sp.eye(N)
Lm=-R_(2,15)*(14*I+Cc)*Dd; Fm=[3*(4*I+Cc)/8, 3*Dd/4]
A=sp.Matrix(sp.BlockMatrix([[I+7*Cc/8,-Dd/8],[9*Dd/4,I-Cc/4]]))
Bm=sp.Matrix(sp.BlockMatrix([[15*Dd/8],[6*(Cc-I)]]))
Fb=sp.Matrix(sp.BlockMatrix([[Fm[0]],[Fm[1]]]))
rho=[R_(rng.integers(1,9)) for _ in range(N)]
H=sp.diag(*rho)
for p in range(3):
    for q in range(3):
        H[5+p,5+q]+=R_(int(rng.integers(-3,4)),10)
# H が正定値でなくても恒等式は代数（可逆なら成る）
assert H.det()!=0
Rg=sp.zeros(N,N)
for i in range(3,10):
    for j in range(3,10): Rg[i,j]=R_(int(rng.integers(-5,6)),7)
z=sp.Matrix([R_(int(rng.integers(-9,10)),3) for _ in range(N)])
u=Q*z; J=Q*H-H*Q
dv=H.inv()*Q.inv()*Rg*z
vG=P*z+dv; wG=Z*z+Lm*dv
lhs=A*sp.Matrix.vstack(vG,wG)+Fb*H.inv()*J*vG
rhs=Bm*u+Fb*H.inv()*(Rg+J*P)*z
print("(b) 恒等式の残差（厳密）=",max(abs(x) for x in (lhs-rhs)))
# J・FH⁻¹J の支持
def supp(M): 
    rows=[i for i in range(M.shape[0]) if any(M[i,j]!=0 for j in range(M.shape[1]))]; cols=[j for j in range(M.shape[1]) if any(M[i,j]!=0 for i in range(M.shape[0]))]
    return (min(rows),max(rows),min(cols),max(cols))
print("   J=QH−HQ の支持（塊は節点 5〜7・対角の ρ は一様でない乱数）：",supp(J))
rho1=[R_(1)]*8+[R_(3)]*12   # 1 つの界面だけ（ρ が 8 と 9 の間で跳ぶ）
H1=sp.diag(*rho1); J1=Q*H1-H1*Q
print("   1 つの跳びだけの J の支持（跳びは 7|8）：",supp(J1)," FH⁻¹J の支持：",supp(Fb*H1.inv()*J1))
# δv の支持：H⁻¹Q⁻¹ R z は (Q⁻¹ が密) 一般に全域
print("   δv の非零の節点数（N=20・Rg は節点 3〜9）：",sum(1 for x in dv if x!=0),"/",N)
print("   J1 の非零の行：",sorted({i for i in range(N) for j in range(N) if J1[i,j]!=0})," ・FH⁻¹J1 の非零の行（上の半分＝v の式・下＝w の式）：",sorted({i%N for i in range(2*N) for j in range(N) if (Fb*H1.inv()*J1)[i,j]!=0}))
# 塊の H（3×3）の場合：J の非零の行
Hb=sp.diag(*([R_(1)]*N))
for p in range(3):
    for q in range(3): Hb[8+p,8+q]+=R_(1,3)*(1 if p==q else R_(1,5))
Jb=Q*Hb-Hb*Q
print("   3×3 の塊（節点 8〜10）だけの J の非零の行：",sorted({i for i in range(N) for j in range(N) if Jb[i,j]!=0}))

# ---------- (c) δv が局所（有限の台）になる R の可否：y=Rz が Q の記号の 4 根で消える ⇔ ζ_kᵀR=0
from numpy.linalg import lstsq, svd
Sq=sp.symbols('S'); 
cs=np.roots([2,20,23]); roots=[]
for c in cs: roots+=list(np.roots([1,-2*c,1]))
roots=[float(np.real(r)) for r in roots]; print("(c) Q の記号の根 S：",roots)
def Efun(tv,N=60):
    n=N; idx=np.arange(-(n//2),n//2+1); n=len(idx)
    Qm=np.zeros((n,n));Pm=np.zeros((n,n))
    for i in range(n):
        for k,v in {-2:1,-1:20,0:48,1:20,2:1}.items():
            if 0<=i+k<n: Qm[i,i+k]=v/90
        for k,v in {-2:-1,-1:-8,1:8,2:1}.items():
            if 0<=i+k<n: Pm[i,i+k]=v/20
    t=tv
    m=[0,t*(1-t)/2,t*(1-t)*(1-2*t)/6,-t**2*(1-t)**2/4,t*(t-1)*(2*t-1)*(3*t**2-3*t-1)/30]
    Vi=np.linalg.inv(np.array([[1,0,0],[1,1,1],[1,2,4]],float))
    def Tof(t):
        mm=[0,t*(1-t)/2,t*(1-t)*(1-2*t)/6,-t**2*(1-t)**2/4,t*(t-1)*(2*t-1)*(3*t**2-3*t-1)/30]
        return Vi.T @ np.array([[mm[i+j] for j in range(3)] for i in range(3)]) @ Vi
    hh=1e-5; T=Tof(t); dT=(Tof(t+hh)-Tof(t-hh))/(2*hh)
    z0=int(np.where(idx==0)[0][0]); H=np.eye(n); Hd=np.zeros((n,n))
    for i,k in enumerate(idx): H[i,i]=1.0+(1 if k>=1 else (t if k==0 else 0))*1.0
    Hd[z0,z0]=-1.0
    for p in range(3):
        for q in range(3): H[z0+p,z0+q]+=T[p,q]; Hd[z0+p,z0+q]+=-dT[p,q]
    E=Qm.T @ Hd @ Qm-(Qm.T @ H @ Pm+Pm.T @ H @ Qm)
    return idx,E
for tv in (0.5,0.125):
    idx,E=Efun(tv)
    for lo,hi in ((-2,4),(-3,5),(-4,6),(-6,8),(-8,10)):
        B=[i for i in range(len(idx)) if lo<=idx[i]<=hi]; m=len(B); x=idx[B].astype(float)
        EB=E[np.ix_(B,B)]
        # 未知 R (m×m)：式 R+Rᵀ=E_B・R W₂=0（W は 1,x,x²−8/15）・ζ_kᵀR=0
        Wb=np.stack([np.ones(m),x,x**2-8/15],1)
        rows=[];rhs=[]
        for i in range(m):
            for j in range(i,m):
                r=np.zeros((m,m)); r[i,j]+=1; r[j,i]+=1
                rows.append(r.ravel()); rhs.append(EB[i,j])
        for c in range(3):
            for i in range(m):
                r=np.zeros((m,m)); r[i,:]=Wb[:,c]; rows.append(r.ravel()); rhs.append(0.0)
        base=len(rows)
        res={}
        for use_zeta in (False,True):
            rr=list(rows); rh=list(rhs)
            if use_zeta:
                for S in roots:
                    zeta=S**x
                    for j in range(m):
                        r=np.zeros((m,m)); r[:,j]=zeta/np.max(np.abs(zeta)); rr.append(r.ravel()); rh.append(0.0)
            Mt=np.array(rr); bt=np.array(rh)
            sol,rs,rk,sv=lstsq(Mt,bt,rcond=None)
            res[use_zeta]=np.linalg.norm(Mt @ sol-bt)
        print("   t=%.3f 塊 [%d,%d]（%d 節点）：ζ なしの最小残差=%.2e・ζ（4 根）つき=%.2e"%(tv,lo,hi,m,res[False],res[True]))
# ---------- (d) 三次の障害
t,s=sp.symbols('t s')
Nn=21; idx=list(range(-10,11)); n=len(idx)
Qs=sp.zeros(n,n);Ps=sp.zeros(n,n)
for i in range(n):
    for k,v in {-2:1,-1:20,0:48,1:20,2:1}.items():
        if 0<=i+k<n: Qs[i,i+k]=sp.Rational(v,90)
    for k,v in {-2:-1,-1:-8,1:8,2:1}.items():
        if 0<=i+k<n: Ps[i,i+k]=sp.Rational(v,20)
z0=idx.index(0)
def build(Tm=None,cells=0):
    H=sp.eye(n); Hd=sp.zeros(n,n)
    for i,k in enumerate(idx): H[i,i]=1+(1 if k>=1 else (t if k==0 else 0))
    Hd[z0,z0]=-1
    return H,Hd
H0,Hd0=build()
E0=Qs.T*Hd0*Qs-(Qs.T*H0*Ps+Ps.T*H0*Qs)
# 動く三次 p_s=(x−s)³ の節点の値 u と z=Q⁻¹u（窓の中の内部の節点で評価：解析の z 座標 x³−(8/5)x を使う）
zc=lambda k:(k-s)**3-sp.Rational(8,5)*(k-s)       # z of (x−s)^3 : z座標は (x−s) の多項式として x³−8/5x を平行移動
zs=sp.Matrix([zc(k) for k in idx])
# 内部（|k|≤6）に限った成分で評価（E0 は節点 −2..2 の周りだけ非零）
rows=[i for i,k in enumerate(idx) if abs(k)<=7]
val=sp.expand((zs[rows,:].T*E0[rows,rows]*zs[rows,:])[0].subs(t,sp.Rational(1,2)-s))
print("(d) z_sᵀE₀z_s（t=½−s）=",sp.factor(val) if False else sp.collect(val,s))
print("    ∫_{−½}^{½} =",sp.integrate(val,(s,-sp.Rational(1,2),sp.Rational(1,2))))
# (d-2) 補正の寄与が全微分であること：zᵀE_T z = d/ds[uᵀT(s)u]・T(0)=T(1)=0 ⇒ 通過の積分は 0
a_=t*(1-t)/2; b_=t*(1-t)*(1-2*t)/6
mm=[0,t*(1-t)/2,t*(1-t)*(1-2*t)/6,-t**2*(1-t)**2/4,t*(t-1)*(2*t-1)*(3*t**2-3*t-1)/30]
Cm=sp.Matrix(3,3,lambda i,j:mm[i+j]); Vm=sp.Matrix([[1,0,0],[1,1,1],[1,2,4]]); T3=sp.simplify(Vm.inv().T*Cm*Vm.inv())
T2=sp.Matrix([[b_-2*a_,a_-b_],[a_-b_,b_]])
for nm,T,cells in (("2 点",T2,2),("3 点",T3,3)):
    Tf=sp.zeros(n,n)
    for p in range(cells):
        for q in range(cells): Tf[z0+p,z0+q]=T[p,q]
    dTdt=Tf.diff(t)
    ET=Qs.T*(-dTdt)*Qs-(Qs.T*Tf*Ps+Ps.T*Tf*Qs)
    u=Qs*zs      # 窓の端の誤差を避けて内部の行で評価
    us=sp.Matrix([(k-s)**3 for k in idx])
    lhs=sp.expand((zs[rows,:].T*ET[rows,rows]*zs[rows,:])[0].subs(t,sp.Rational(1,2)-s))
    q=(us[rows,:].T*Tf[rows,rows]*us[rows,:])[0].subs(t,sp.Rational(1,2)-s)
    rhs=sp.expand(sp.diff(q,s))
    print("(d) %s：zᵀE_Tz − d/ds[uᵀTu] ="%nm,sp.simplify(lhs-rhs)," ・T(t=0),T(t=1) の最大成分：",max(abs(x) for x in T.subs(t,0)),max(abs(x) for x in T.subs(t,1)))
    print("    ∫_{−½}^{½} zᵀE_Γz ds =",sp.integrate(sp.expand(val+lhs),(s,-sp.Rational(1,2),sp.Rational(1,2))))
