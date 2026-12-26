import numpy as np
from numpy.polynomial.legendre import leggauss
def B3(x):
    x=np.asarray(x,float); o=np.zeros_like(x)
    m=(x>=0)&(x<1); o[m]=x[m]**3/6
    m=(x>=1)&(x<2); u=x[m]-1; o[m]=(-3*u**3+3*u**2+3*u+1)/6
    m=(x>=2)&(x<3); u=x[m]-2; o[m]=(3*u**3-6*u**2+4)/6
    m=(x>=3)&(x<4); u=4-x[m]; o[m]=u**3/6
    return o
def dB3(x,h=1e-6): return (B3(x+h)-B3(x-h))/(2*h)
Nper=24   # 周期
def basis(xpts,shift,dflag=False):   # 点 x（旧い配置）での φ_j(Φx)=B3(x+shift−j+...) の値：周期 Nper
    cols=[]
    for j in range(Nper):
        v=np.zeros_like(xpts)
        for k in (-1,0,1): v+=(dB3 if dflag else B3)(xpts+shift-j+k*Nper)
        cols.append(v)
    return np.array(cols).T
def run(kq,mix,c=3.37,Lp=9.21,s=0.43,tau=0.5,mu=0.05,seed=0):
    # 相：x∈[c,c+Lp)（旧い配置）。写像：並進 Φ₁x=x+s/2（中点）、x+s（終点）。細分の線：基底の節（整数−shift）の全部
    rng=np.random.default_rng(seed)
    cuts=set([c,c+Lp])
    for sh in (0.0,s/2,s):
        for j in range(-6,Nper+8):
            xx=j-sh
            if c<xx<c+Lp: cuts.add(xx)
    cuts=sorted(cuts)
    def quad(k):
        g,w=leggauss(k); X=[];Wt=[]
        for a,b in zip(cuts[:-1],cuts[1:]):
            X+=list((a+b)/2+(b-a)/2*g); Wt+=list((b-a)/2*w)
        return np.array(X),np.array(Wt)
    X,W=quad(kq); X2,W2=quad(mix) if mix else (X,W)
    sup=lambda sh,Xp: [j for j in range(Nper) if np.abs(basis(Xp,sh)[:,j]).max()>0]
    def mats(Xp,Wp):
        P=[basis(Xp,sh) for sh in (0.0,s/2,s)]; D=basis(Xp,s/2,True)
        return P,D
    P,D=mats(X,W); Pm_,Dm_=mats(X2,W2)
    # 使う基底：相と正の測度で交わる物だけ（点の値が全部 0 の列は除く）
    keep=[ [j for j in range(Nper) if np.abs(Pi_[:,j]).max()>1e-14] for Pi_ in P]
    Pk=[P[i][:,keep[i]] for i in range(3)]
    Dk=D[:,keep[1]]
    M=lambda A,B_,Wv:A.T @ (Wv[:,None]*B_)
    M0=M(Pk[0],Pk[0],W);Mm=M(Pk[1],Pk[1],W);M1=M(Pk[2],Pk[2],W)
    # 混ぜ：G は別の求積（mix 点）で作る（共通でない場合）
    Pk2=[Pm_[i][:,keep[i]] for i in range(3)]
    Gm0=M(Pk2[1],Pk2[0],W2); G1m=M(Pk2[2],Pk2[1],W2); G10=M(Pk2[2],Pk2[0],W2)
    V=2*mu*M(Dk,Dk,W)
    a0=rng.standard_normal(len(keep[0]))
    b=np.linalg.solve(Mm+tau/2*V,Gm0 @ a0)
    a1=np.linalg.solve(M1,2*G1m @ b-G10 @ a0)
    E0=0.5*a0 @ M0 @ a0; E1=0.5*a1 @ M1 @ a1; a_=b @ V@b
    return (E1-E0+tau*a_)/E0
for kq,mix,name in ((6,None,"共通・6 点"),(2,None,"共通・2 点（粗い）"),(1,None,"共通・1 点（非常に粗い）"),(6,2,"混ぜ（M は 6 点・G は 2 点）"),(3,1,"混ぜ（M は 3 点・G は 1 点）")):
    r=[run(kq,mix,seed=sd) for sd in range(6)]
    print("%-22s (E₁−E₀+τa)/E₀：最大 %.2e 最小 %.2e"%(name,max(r),min(r)))
# 歩の継ぎ目：終点の E₁（この歩の細分・点）と次の歩の E₀（次の歩の細分・点）が同じ物か
print("継ぎ目の食い違い：同じ関数の ‖·‖² を、歩ごとの細分（線＝格子の線・半歩・全歩の並進）で k 点の Gauss で作った物の、厳密（k=20）との相対差")
c=3.37;Lp=9.21;s=0.43
def energy(a_keep_fn,kq,c0,sh_list):
    cuts=set([c0,c0+Lp])
    for sh in sh_list:
        for j in range(-6,Nper+8):
            xx=j-sh
            if c0<xx<c0+Lp: cuts.add(xx)
    cuts=sorted(cuts); g,w=leggauss(kq); X=[];Wt=[]
    for a,b in zip(cuts[:-1],cuts[1:]):
        X+=list((a+b)/2+(b-a)/2*g); Wt+=list((b-a)/2*w)
    X=np.array(X);Wt=np.array(Wt); f=a_keep_fn(X); return np.sum(Wt*f*f)
rng=np.random.default_rng(1); coef=rng.standard_normal(Nper)
f=lambda X:basis(X,0.0) @ coef
ex=energy(f,20,c+s,(0,))
for kq in (1,2,3,4,6):
    e1=energy(f,kq,c+s,(0.0,))              # 次の歩の旧い配置（細分は 0・半歩・全歩）
    e2=energy(f,kq,c+s,(0.0,s/2,s))
    print("  k=%d：格子の線だけの細分 %.1e／3 時刻の細分 %.1e"%(kq,abs(e1-ex)/ex,abs(e2-ex)/ex))
