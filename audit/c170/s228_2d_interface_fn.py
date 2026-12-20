# C：2 次元の V_h^Γ の定義の確かめ（式の検算だけ）：Ψ_k=b_k(n·x−s)−J^{2D}b_k の (i) 多項式の再現 (ii) 帯への局所化 (iii) 平らな界面で 1⊗Ψ^{1D}
import sys,io,contextlib,math
sys.path.insert(0,'.')
from fractions import Fraction as F
import numpy as np, sympy as sp
with contextlib.redirect_stdout(io.StringIO()):
    import s202_thin_film_exact as E
E.N=64
# φ̃_i(x) の評価（浮動小数点）：セル c の多項式（t=x−c）
cache={}
def phi_poly(i,c):
    key=(i,c)
    if key not in cache: cache[key]=[float(v) for v in E.phi_cell(i%64,c%64)]
    return cache[key]
def phi(i,x):
    c=math.floor(x); t=x-c
    if abs(i-(c+0.5))>3.6: return 0.0   # 支持 [i−3,i+3]
    p=phi_poly(i,c) if False else phi_poly(i,c)
    # 周期 64 の最短差で評価するため c を i に近い像に：
    off=((c-i+32)%64)-32
    p=phi_poly(0,off)   # φ̃_0 のセル off 上の多項式
    return sum(co*t**k for k,co in enumerate(p))
lam={0:1.0,2:-4/15,4:17/450}
x,y=sp.symbols('x y')
def make(nvec,s,k,amp=None):
    nx,ny=nvec
    nu=nx*x+ny*y-s
    P=nu**k/sp.factorial(k)
    if amp is not None: P=P*amp
    # L_x L_y P を記号で（偶数階の 0,2,4）
    LP=0
    for a,la in lam.items():
        for b,lb in lam.items():
            LP+=la*lb*sp.diff(P,x,a,y,b)
    f=sp.lambdify((x,y),LP,'numpy'); Pf=sp.lambdify((x,y),P,'numpy')
    return f,Pf
def Psi(nvec,s,k,X,Y,amp=None,R=14):
    f,Pf=make(nvec,s,k,amp)
    nx,ny=nvec
    # J^{2D}b_k の点 (X,Y)：節点 (i,j) の ν_ij>0 の側だけの (L P)(x_ij)φ̃_iφ̃_j。ν_ij=0（結び）は + 側に入れる
    tot=0.0
    for i in range(int(X)-4,int(X)+5):
        for j in range(int(Y)-4,int(Y)+5):
            if nx*i+ny*j-s>=0:
                w=phi(i,X)*phi(j,Y)
                if w!=0.0: tot+=f(float(i),float(j))*w
    bk=Pf(X,Y) if nx*X+ny*Y-s>=0 else 0.0
    return bk-tot
al=np.radians(30); n=(np.sin(al),np.cos(al)); s=0.37+16*n[1]
print("n=(%.4f,%.4f)・‖n‖₁=%.4f・帯の半幅 3‖n‖₁h=%.3f"%(n[0],n[1],abs(n[0])+abs(n[1]),3*(abs(n[0])+abs(n[1]))))
rng=np.random.default_rng(3)
for k in (1,2,3):
    inb=[];outb=[]
    for _ in range(400):
        X=rng.uniform(12,20); Y=rng.uniform(12,20)
        nu=n[0]*X+n[1]*Y-s
        v=abs(Psi(n,s,k,X,Y))
        (inb if abs(nu)<3*(abs(n[0])+abs(n[1])) else outb).append((abs(nu),v))
    print("k=%d：帯の外（%d 点）の最大|Ψ|=%.2e・帯の中（%d 点）の最大|Ψ|=%.2e・帯の外の最小|ν|=%.2f"%(k,len(outb),max(v for _,v in outb),len(inb),max(v for _,v in inb),min(a for a,_ in outb)))
# (iii) 平らな界面：n=(0,1)・Ψ^{2D}=1⊗Ψ^{1D}（x に依らない）
n0=(0.0,1.0); s0=17.3
vals=[Psi(n0,s0,2,X,14.9+0.1*q) for X in (13.1,15.7,18.2) for q in range(0,5)]
print("(iii) 平らな界面 k=2：x を変えた時の Ψ の最大の差=",max(abs(Psi(n0,s0,2,13.1,Y)-Psi(n0,s0,2,18.2,Y)) for Y in np.linspace(14.5,20,23)))
# 一般の点の交差の跳び（結び）：k=2 の結び値 c_2=−4/15，k=4 の c_4=λ4(nx⁴+ny⁴)+λ2²nx²ny²
nx_,ny_=n
print("結びの跳び c_k(n)：c_2=%.6f（=−4/15=%.6f）・c_3=0（奇数）・c_4=%.6f"%(lam[2]*(nx_**2+ny_**2),-4/15,lam[4]*(nx_**4+ny_**4)+lam[2]**2*nx_**2*ny_**2))
# 振幅が x の基底 φ̃_i(x)（斜めで正確に局所化しない例）：帯の外の尾
def Psi_amp(nvec,s,k,X,Y,i0):
    # b_k(ν)φ̃_{i0}(x) − J^{2D}[b_kφ̃_{i0}]：J の節点値は (L_x L_y)(b_k φ̃_i0)(x_ij)（φ̃_i0 は区分 5 次：微分を解析的に）
    # 数値微分で近似（階 2,4 を中心差分の 7 点公式で）
    return None
print("done")
