# 順 1（C）：界面関数の厳密な局所化 χ̂_k=b_k−J_hb_k（J_hf=Σ_i(L_hf)(x_i)φ̃_i・L_h=I−(4/15)h²∂²+(17/450)h⁴∂⁴・φ̃_i=R_hQe_i）。方式：CCD（ライブラリの内部の 2 行・係数そのまま）＋五次エルミート。
import numpy as np, sys, io, contextlib
from fractions import Fraction as F
from math import factorial
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    from s190_exception12_1d import Space, build, quad_points, bern
# --- (a) 厳密な有理数：ライブラリの行は単項式 x^0..x^6 に厳密（x^7 は非零）・Q・D₁Q・D₂Q の有限ステンシルが行を満たす
def rows_resid(u,z1,z2,i):
    r1=z1[i]+F(7,16)*(z1[i+1]+z1[i-1])+F(1,16)*(z2[i-1]-z2[i+1])-F(15,16)*(u[i+1]-u[i-1])
    r2=z2[i]-F(1,8)*(z2[i+1]+z2[i-1])+F(9,8)*(z1[i+1]-z1[i-1])-3*(u[i+1]-2*u[i]+u[i-1])
    return r1,r2
xs=list(range(-12,13)); out=[]
for k in range(0,9):
    u={x:F(x)**k for x in xs}; z1={x:F(k)*F(x)**(k-1) if k>=1 else F(0) for x in xs}; z2={x:F(k*(k-1))*F(x)**(k-2) if k>=2 else F(0) for x in xs}
    mx=max(max(abs(a),abs(b)) for a,b in (rows_resid(u,z1,z2,i) for i in range(-8,9)))
    out.append("x^%d：%s"%(k,"0" if mx==0 else "%s"%mx))
print("(a) ライブラリの行を単項式の厳密な jet に当てた残差（有理数・i=−8..8 の最大）：",", ".join(out))
Qs={-2:F(1,90),-1:F(20,90),0:F(48,90),1:F(20,90),2:F(1,90)}
z1s={-2:F(1,20),-1:F(2,5),0:F(0),1:F(-2,5),2:F(-1,20)}      # (hD₁Q e_0)_j
z2s={-2:F(11,60),-1:F(4,15),0:F(-9,10),1:F(4,15),2:F(11,60)}  # (h²D₂Q e_0)_j
U={j:Qs.get(j,F(0)) for j in range(-8,9)}; Z1={j:z1s.get(j,F(0)) for j in range(-8,9)}; Z2={j:z2s.get(j,F(0)) for j in range(-8,9)}
mx=max(max(abs(a),abs(b)) for a,b in (rows_resid(U,Z1,Z2,i) for i in range(-6,7)))
print("    Q・hD₁Q・h²D₂Q の有限ステンシルが行を満たす残差（有理数・i=−6..6）：",mx,"（0 なら有限ステンシルの jet が厳密に CCD の解）")
# --- (b) 数値：J_h と χ̂ の支持
N=32; sp=Space(N)
def Lh_b(k,s,x,conv):
    """L_hb_k(x)（h=1）：b=f(ξ)・ξ=((x−s)/N) mod 1（conv='right'：ξ∈[0,1)・'left'：ξ∈(0,1]）"""
    xi=((x-s)/N)%1.0
    if conv=='left' and abs(xi)<1e-14: xi=1.0
    n=k+1
    def f(m):   # d^m f/dξ^m = −B_{n−m}(ξ)/(n−m)!（m≤n）
        return -bern(n-m,xi)/factorial(n-m) if m<=n else 0.0
    return f(0)-(4/15)*f(2)/N**2+(17/450)*f(4)/N**4
def chi_new_fun(k,s,conv):
    nodes=np.arange(N,dtype=float); Lb=np.array([Lh_b(k,s,x,conv) for x in nodes]); Sb=np.array([sp.bfun(x,s,k) for x in nodes])
    a=sp.Q@Lb          # Q S_h L_h b
    return Lb,a,Sb
def chi_new(x,k,s,conv,cache={}):
    key=(k,s,conv)
    if key not in cache: cache[key]=chi_new_fun(k,s,conv)
    Lb,a,Sb=cache[key]
    return sp.bfun(x,s,k)-sp.psi(x)@a
def support(k,s,conv,old=False):
    grid=np.arange(0,N,1/16)+1/32
    vals=np.array([ (sp.chi(x,s,k) if old else chi_new(x,k,s,conv)) for x in grid]); mxv=np.abs(vals).max(); bmax=max(abs(sp.bfun(x,s,k)) for x in grid)
    nz=np.abs(vals)>1e-13*bmax;  cells=sorted(set(int(np.floor(x)) for x in grid[nz])); return cells,mxv,np.abs(vals[~nz]).max() if (~nz).any() else 0
print("(b) χ̂_k の支持（セル＝[x_j,x_{j+1}] の j）：N=%d・界面 s・規約（節点が s に一致する時の片側）"%N)
for name,s in (("一般 s=10.37",10.37),("一致 s=10",10.0),("一致−1e-7",10.0-1e-7),("一致+1e-7",10.0+1e-7)):
    for conv in ("right","left"):
        row=[]
        for k in (1,2,3):
            cells,mxv,out=support(k,s,conv); row.append("k=%d：セル %d..%d（%d 個）max|χ̂|=%.2e 外の最大 %.1e"%(k,min(cells),max(cells),len(cells),mxv,out))
        print("   %s・%s：%s"%(name,conv,"｜".join(row)))
cells,mxv,out=support(1,10.37,"right",old=True); print("   （旧 χ=b−R_hS_hb の支持：セル %d..%d（%d 個）・外の最大 %.1e）"%(min(cells),max(cells),len(cells),out))

# --- (c) 新旧の拡大した空間の一致と射影の結果の一致（N=32・r=1e3・m=3・界面 X=7.584・Y=23.232・一般）
from scipy.linalg import lstsq
X,Y,r=0.237*N,0.726*N,1e3
sp2,pts,wts,rho,Psi,Cn,M,G1,G2,hv=build(N,X,Y,r,0)       # m=0：節点の基底のみ（Psi・pts・wts・rho を使う）
def cols(kind):
    cs=[]
    for (s) in (X,Y):
        for k in (1,2,3):
            if kind=='old': cs.append(np.array([sp.chi(x,s,k) for x in pts]))
            else: cs.append(np.array([chi_new(x,k,s,'right') for x in pts]))
    return np.array(cs).T
Co=cols('old'); Cn_=cols('new')
f=lambda x:1+0.5*np.sin(2*np.pi*x/N)+0.25*np.cos(4*np.pi*x/N)
target=np.array([f(x) for x in pts])+5.0*np.array([sp.bfun(x,X,1) for x in pts])+2.0*np.array([sp.bfun(x,Y,2) for x in pts])   # 折れのある場
def project(C_):
    V=np.hstack([Psi,C_]); W=np.sqrt(wts*rho); sol=np.linalg.lstsq(V*W[:,None],target*W,rcond=1e-14)[0]; return V@sol,sol
uo,so=project(Co); un,sn=project(Cn_)
print("(c) 射影の結果 u_h（ρ-重みの L² 射影・折れのある場）の新旧の差：最大 %.2e（|u_h|max=%.3f）→ 相対 %.2e"%(np.abs(uo-un).max(),np.abs(uo).max(),np.abs(uo-un).max()/np.abs(uo).max()))
# 空間の一致：旧の列の新の空間への射影の残差
Vn=np.hstack([Psi,Cn_]); W=np.sqrt(wts*rho); Pn=np.linalg.lstsq(Vn*W[:,None],Co*W[:,None],rcond=1e-14)[0]; res=np.abs(Vn@Pn-Co).max()/np.abs(Co).max()
Vo=np.hstack([Psi,Co]); Po=np.linalg.lstsq(Vo*W[:,None],Cn_*W[:,None],rcond=1e-14)[0]; res2=np.abs(Vo@Po-Cn_).max()/np.abs(Cn_).max()
print("    空間の一致：旧の χ を新の空間で表した残差（相対）%.1e・新の χ̂ を旧の空間で %.1e"%(res,res2))
# 係数の意味の変換 u'=u+a(Q S_h L_h b − S_h b)（a は χ の係数・旧の a_old を新に）
nodes=np.arange(N,dtype=float); a_old=so[N:]; u_old=so[:N]
du=np.zeros(N); j=0
for s in (X,Y):
    for k in (1,2,3):
        Lb,aa,Sb=chi_new_fun(k,s,'right'); du+=a_old[j]*(aa-Sb); j+=1
print("    変換 u'=u+a(QS_hL_hb−S_hb)：新の節点係数との差 最大 %.2e・a の差 最大 %.2e（|u|max=%.2f）"%(np.abs(sn[:N]-(u_old+du)).max(),np.abs(sn[N:]-a_old).max(),np.abs(u_old).max()))
print("    |a|max=%.3e（a の差の相対 %.1e）"%(np.abs(a_old).max(),np.abs(sn[N:]-a_old).max()/np.abs(a_old).max()))
