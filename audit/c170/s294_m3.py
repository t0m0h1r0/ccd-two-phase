import numpy as np, sys
from s249_pair_form import phi
def dphi(s,h=1e-6):  # 中心差分ではなく解析：phi の多項式の導関数
    from s249_pair_form import phi as ph
    return ph(s,1)
W=16;K=range(-3,W+3)
def S(i,x): return phi(x-i)
def dS(i,x): return phi(x-i,1)
def tau(B,x):   # τ_B = Σ_{k≥B} φ̃_k'
    return sum(dS(k,x) for k in K if k>=B)
def tm(a,x): return 1.0+0*x if a==('c',) else None
# T の張る空間：{φ̃_k'}∪{1}
def Tfun(k,x): return np.ones_like(x) if k=='c' else dS(k,x)
Tk=['c']+[k for k in K]
def run(iface,A,B,ng=24,seed=1):
    # 格子：セル W×W、サブセル ng×ng の中点
    xs=(np.arange(W*ng)+.5)/ng;X,Y=np.meshgrid(xs,xs,indexing='ij');w=1.0/ng**2
    mask=iface(X,Y)
    xf=A+.5
    g=(X<=xf)*tau(B,Y)
    Sx=[S(i,X[:,0]) for i in range(-3,W+3)];idx=[(i,k) for i in range(-3,W+3) for k in Tk]
    # 基底の値（相の内）
    cols=[];dcols=[]
    for (i,k) in idx:
        cols.append((S(i,X)*Tfun(k,Y))[mask]);dcols.append((dS(i,X)*Tfun(k,Y))[mask])
    M=np.array(cols).T;dM=np.array(dcols).T
    gm=g[mask]
    coef,res,rk,sv=np.linalg.lstsq(M*np.sqrt(w),gm*np.sqrt(w),rcond=1e-10)
    dPg=dM @ coef
    rng=np.random.default_rng(seed)
    # 圧力 p∈T⊗T（ランダムな係数）
    ca=rng.standard_normal((len(Tk),len(Tk)))
    def pf(x,y): return sum(ca[a,b]*Tfun(Tk[a],x)*Tfun(Tk[b],y) for a in range(len(Tk)) for b in range(len(Tk)))
    # 位置 p：格子上
    # 速さのため p を粗く評価：p を ng 格子上の mask 内
    P=np.zeros_like(X)
    for a in range(len(Tk)):
        fa=Tfun(Tk[a],X[:,0])
        for b in range(len(Tk)):
            P+=ca[a,b]*np.outer(fa,Tfun(Tk[b],Y[0,:]))
    term1=np.sum(P[mask]*dPg)*w
    # 線 x=xf の相の内の部分：∫ p(xf,y)τ_B(y)dy
    yy=xs;inside=iface(np.full_like(yy,xf),yy)
    pl=sum(ca[a,b]*Tfun(Tk[a],np.full_like(yy,xf))*Tfun(Tk[b],yy) for a in range(len(Tk)) for b in range(len(Tk)))
    term2=np.sum((pl*tau(B,yy))[inside])/ng
    return term1+term2,term1,term2,np.sqrt(np.sum(P[mask]**2)*w), np.abs(g[mask]-M @ coef).max(), inside.sum()
print("F_f=(p,∂_x P_V g)_α+∫_{x=x_f∩α}p τ_B dy（g=1[x≤x_f]τ_B(y)・相の外の面）：道具の行＝相の内の面（g が V に入る）では 0")
vert=lambda X,Y:X<8.375
# 道具の行：g∈V（面が相の外・垂直の界面）
for A,B in ():
    r=run(vert,A,B);print("垂直界面（相 x<8.375）・面 A=%d B=%d（相の外）：F=%.2e（p のノルム %.2f）・g の当てはめ残差 %.1e・線の内の点 %d"%(A,B,r[0],r[3],r[4],r[5]))
horiz=lambda X,Y:Y<8.375
for A,B in ():
    r=run(horiz,A,B);print("水平界面（相 y<8.375）・x の面 A=%d B=%d（相の外の行）：F=%.3e（項 %.3e %.3e・p のノルム %.2f）・g 残差 %.1e・線の内 %d"%(A,B,r[0],r[1],r[2],r[3],r[4],r[5]))
tilt=lambda X,Y:X<8.375+0.6*(Y-8.0)
for A,B in ():
    xf=A+.5
    r=run(tilt,A,B);print("傾き 0.6・A=%d B=%d：F=%.3e（項 %.3e %.3e・p %.2f）g 残差 %.1e 線の内 %d"%(A,B,r[0],r[1],r[2],r[3],r[4],r[5]))
print("格子の細かさ ng での収束（水平 A=8 B=9／傾き A=10 B=12）")
for ng in (24,48,96):
    a=run(horiz,8,9,ng=ng)[0];b=run(tilt,10,12,ng=ng)[0];c=run(tilt,9,10,ng=ng)[0]
    print(" ng=%d：水平 %.4e  傾き(10,12) %.4e  傾き(9,10) %.4e"%(ng,a,b,c),flush=True)
