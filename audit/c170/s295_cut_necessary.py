import numpy as np
def solve(vol,edges,r,mode):
    n=len(vol);m=len(edges);D=np.zeros((n,m));l=np.array([e[2] for e in edges])
    for k,(a,b,L) in enumerate(edges): D[a,k]=1;D[b,k]=-1     # 面 k の流束：a から b へ（a の発散 +）
    W=l*0+1.0 if mode=='I' else 1.0/l
    Winv=1.0/W
    A=D @ (Winv[:,None]*D.T)
    lam=np.linalg.lstsq(A,r,rcond=1e-14)[0]
    Phi=Winv*(D.T @ lam)
    return Phi/l, np.abs(D @ Phi-r).max()
def mk(vol,r_raw):
    r=np.array(r_raw,float)*np.array(vol);big=int(np.argmax(vol));r[big]-=r.sum();return r
print("最大の流束密度 max_f|Φ_f|/ℓ_f（r は体積×O(1) の乱数の密度＋最大のセルで和 0 に補正）。W=I と W=1/ℓ")
g=np.random.default_rng(4).standard_normal(8)
for eps in (1e-1,1e-2,1e-3,1e-4,1e-5):
    out=[]
    # (i) 単独の極小の切れたセル T：A–T–B（面は ε の長さ）と、A–B の大きい面
    vol=[1.0,eps,1.0];edges=[(0,1,eps),(1,2,eps),(0,2,1.0)];r=mk(vol,g[:3])
    for mode in ('I','1/l'): out.append(solve(vol,edges,r,mode)[0].__abs__().max())
    # (ii) 極小の面 1 枚でつながる配置：S（体積 1）と R（体積 2）が長さ ε の面 1 枚
    vol=[1.0,2.0];edges=[(0,1,eps)];r=mk(vol,g[3:5])
    for mode in ('I','1/l'): out.append(solve(vol,edges,r,mode)[0].__abs__().max())
    # (iii) 大小 2 つの道の並列：T–A を長さ 1 と長さ ε の 2 つの面でつなぐ。T の体積 ε
    vol=[1.0,eps,1.0];edges=[(0,1,1.0),(0,1,eps),(0,2,1.0)];r=mk(vol,g[5:8])
    for mode in ('I','1/l'): out.append(solve(vol,edges,r,mode)[0].__abs__().max())
    # (iv) 斜めの界面が格子の点に近づく：三角形の切れ端 Y（脚 ε と sε・体積 s ε²/2）が P（長さ ε の面）と Q（長さ sε の面）に接し、P,Q は大きい（体積 1）で長さ 1 の面でつながる
    s=0.5;vol=[1.0,1.0,s*eps**2/2];edges=[(0,1,1.0),(2,0,eps),(2,1,s*eps)];r=mk(vol,g[0:3]*0+np.array([0.7,-0.3,1.1]))
    for mode in ('I','1/l'): out.append(solve(vol,edges,r,mode)[0].__abs__().max())
    print("ε=%.0e：(i) I %.2e・1/ℓ %.2e ｜(ii) I %.2e・1/ℓ %.2e ｜(iii) I %.2e・1/ℓ %.2e ｜(iv) I %.2e・1/ℓ %.2e"%((eps,)+tuple(out)))
print("\n(iii') 大きい 2 つのセル A,B が長さ 1 の面と長さ ε の面の 2 本の並列でつながる（A から B へ O(1) の流れが要る）")
for eps in (1e-1,1e-3,1e-5):
    vol=[1.0,1.0];edges=[(0,1,1.0),(0,1,eps)];r=np.array([0.5,-0.5])
    print(" ε=%.0e：W=I 密度 %.2e／W=1/ℓ 密度 %.2e"%(eps,solve(vol,edges,r,'I')[0].__abs__().max(),solve(vol,edges,r,'1/l')[0].__abs__().max()))
# 必要条件が十分でもある事の確認：LP の最小の C* と部分集合の割合 max_S |Σ_S r|/Σ_∂S ℓ
from scipy.optimize import linprog
import itertools
def cstar_lp(n,edges,r):
    m=len(edges);D=np.zeros((n,m))
    for k,(a,b,L) in enumerate(edges): D[a,k]=1;D[b,k]=-1
    l=np.array([e[2] for e in edges])
    # 変数 Φ(m), C ： min C s.t. DΦ=r, -Cℓ ≤ Φ ≤ Cℓ
    c=np.zeros(m+1);c[-1]=1
    Aeq=np.hstack([D,np.zeros((n,1))]);Aub=np.vstack([np.hstack([np.eye(m),-l[:,None]]),np.hstack([-np.eye(m),-l[:,None]])])
    res=linprog(c,A_ub=Aub,b_ub=np.zeros(2*m),A_eq=Aeq,b_eq=r,bounds=[(None,None)]*m+[(0,None)])
    return res.x[-1] if res.success else np.nan
def cstar_cut(n,edges,r):
    best=0
    for mask in range(1,2**n-1):
        S={i for i in range(n) if mask>>i&1}
        cap=sum(L for a,b,L in edges if (a in S)!=(b in S))
        sr=abs(sum(r[i] for i in S))
        best=max(best,sr/cap if cap>0 else (np.inf if sr>1e-12 else 0))
    return best
rg=np.random.default_rng(9);worst=0;cnt=0
for t in range(300):
    n=rg.integers(3,8);edges=[]
    for i in range(1,n): edges.append((int(rg.integers(0,i)),i,float(10**rg.uniform(-4,0))))   # 木（連結）
    for _ in range(rg.integers(0,6)):
        a,b=rg.choice(n,2,replace=False);edges.append((int(a),int(b),float(10**rg.uniform(-4,0))))
    r=rg.standard_normal(n);r-=r.mean()
    a=cstar_lp(n,edges,r);b=cstar_cut(n,edges,r);worst=max(worst,abs(a-b)/max(b,1e-30));cnt+=1
print("LP の最小の C* と min-cut の比（部分集合で max |Σ_S r|/Σ_∂S ℓ）：%d 本・最大の相対差 %.1e"%(cnt,worst))
rg=np.random.default_rng(9);rat={'I':[],'1/l':[]}
for t in range(300):
    n=rg.integers(3,8);edges=[]
    for i in range(1,n): edges.append((int(rg.integers(0,i)),i,float(10**rg.uniform(-4,0))))
    for _ in range(rg.integers(0,6)):
        a,b=rg.choice(n,2,replace=False);edges.append((int(a),int(b),float(10**rg.uniform(-4,0))))
    vol=np.ones(n);r=rg.standard_normal(n);r-=r.mean();Cs=cstar_cut(n,edges,r)
    for mode in rat: rat[mode].append(np.abs(solve(vol,edges,r,mode)[0]).max()/Cs)
for mode in rat: print("max 密度/C*：W=%s 中央値 %.2f・最大 %.2e"%(mode,np.median(rat[mode]),max(rat[mode])))
