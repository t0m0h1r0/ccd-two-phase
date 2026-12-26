# C：s258 の有限差分の丸め（cond×1e-16/d）を避け、x0 についての解析微分で Pz' を作る。同じ主張（3 節）。
import numpy as np
exec(open('s257_pass.py').read().split("f=lambda")[0])
def dbs(i,x):
    t=x-i; out=np.zeros_like(x)
    m=(t>=0)&(t<1); out[m]=t[m]**2/2
    m=(t>=1)&(t<2); u=t[m]-1; out[m]=(-9*u**2+6*u+3)/6
    m=(t>=2)&(t<3); u=t[m]-2; out[m]=(9*u**2-12*u)/6
    m=(t>=3)&(t<4); u=4-t[m]; out[m]=-u**2/2
    return out
GX,GW=np.polynomial.legendre.leggauss(10)
f=lambda x: np.sin(1.3*x)+0.1*x**2+np.cos(0.4*x); W=1.37; V=1.0
def run(N,off=0.37,ftest=f):
    h=1.0/N; x0=off*h
    k0=int(np.floor(-x0/h))-4; k1=int(np.ceil((W-x0)/h))+1
    idx=[k for k in range(k0,k1+1) if (k*h+x0<W) and ((k+4)*h+x0>0)]
    knots=sorted(set([0.0,W]+[x0+k*h for k in range(k0-1,k1+6) if 0<x0+k*h<W])); xs=[];ws=[]
    for a,b in zip(knots[:-1],knots[1:]): xs.append(0.5*(b+a)+0.5*(b-a)*GX); ws.append(0.5*(b-a)*GW)
    x=np.concatenate(xs); w=np.concatenate(ws)
    Bm=np.array([bs(0,(x-x0)/h-k) for k in idx]); dBm=np.array([dbs(0,(x-x0)/h-k)/h for k in idx])
    G=(Bm*w) @ Bm.T; b=(Bm*w) @ ftest(x); c=np.linalg.solve(G,b); z=c @ Bm; r=ftest(x)-z
    # d/dx0（格子が +V 動く：x0→x0+V t）：B_i(x−x0)' wrt x0 = −B_i'(x−x0)
    dG=-(dBm*w) @ Bm.T-(Bm*w) @ dBm.T; dG=dG  # 領域の端が固定なので，求積点は動かない：∫ d/dx0 (B_iB_j) dx（端の項は上の積分に含まれる：被積分が端で連続でなくても領域は固定）
    db=-(dBm*w) @ ftest(x); dc=np.linalg.solve(G,db-dG @ c)
    zd=dc @ Bm-c @ dBm       # z'(t)
    Pzd=np.linalg.solve(G,(Bm*w) @ zd) @ Bm
    n2=lambda v,m=None: np.sqrt(np.sum(w*v*v*(1 if m is None else m)))
    band=(x<4*h)|(x>W-4*h)
    return h,n2(Pzd),n2(Pzd,~band),n2(Pzd,band),n2(r,band),n2(r),n2(zd),Pzd,x,w
print("N  | ‖Pz'‖ | 内部 | 帯 | ‖r‖_帯 | ‖Pz'‖h/(V‖r‖_帯) | ‖r‖全体 | ‖z'‖")
rows=[]
for N in (16,32,64,128,256):
    h,A,Ai,Ab,rb,rt,zn,_,_,_=run(N); rows.append((N,A,Ai,Ab,rb,rt))
    print("%d | %.3e | %.3e | %.3e | %.3e | %.3f | %.3e | %.3f"%(N,A,Ai,Ab,rb,A*h/(V*rb),rt,zn),flush=True)
for a,b in zip(rows[:-1],rows[1:]): print("  h の次数 %d→%d：‖Pz'‖ %.2f 帯の r %.2f 全体の r %.2f 内部 %.2f"%(a[0],b[0],np.log(a[1]/b[1])/np.log(2),np.log(a[4]/b[4])/np.log(2),np.log(a[5]/b[5])/np.log(2),np.log(a[2]/b[2])/np.log(2)))
# 道具の行：解析微分と有限差分の一致（N=32，d=0.02h）
N=32;h=1/N
def Pat(x0):
    k0=int(np.floor(-x0/h))-4; k1=int(np.ceil((W-x0)/h))+1
    idx=[k for k in range(k0,k1+1) if (k*h+x0<W) and ((k+4)*h+x0>0)]
    knots=sorted(set([0.0,W]+[x0+k*h for k in range(k0-1,k1+6) if 0<x0+k*h<W])); xs=[];ws=[]
    for a,b in zip(knots[:-1],knots[1:]): xs.append(0.5*(b+a)+0.5*(b-a)*GX); ws.append(0.5*(b-a)*GW)
    xx=np.concatenate(xs); ww=np.concatenate(ws); Bm=np.array([bs(0,(xx-x0)/h-k) for k in idx]); G=(Bm*ww) @ Bm.T
    return np.linalg.solve(G,(Bm*ww) @ f(xx)) @ Bm,xx
d=2e-2*h; zp,xp=Pat(0.37*h+d); zm,xm=Pat(0.37*h-d)
x0=0.37*h; x=run(N)[8]
# 同じ点で比較：z' を x 上で評価し直す（求積の割りが d だけ動くので x 上の値は基底の再評価）
def zat(x0_,xq):
    k0=int(np.floor(-x0_/h))-4; k1=int(np.ceil((W-x0_)/h))+1
    idx=[k for k in range(k0,k1+1) if (k*h+x0_<W) and ((k+4)*h+x0_>0)]
    knots=sorted(set([0.0,W]+[x0_+k*h for k in range(k0-1,k1+6) if 0<x0_+k*h<W])); xs=[];ws=[]
    for a,b in zip(knots[:-1],knots[1:]): xs.append(0.5*(b+a)+0.5*(b-a)*GX); ws.append(0.5*(b-a)*GW)
    xx=np.concatenate(xs); ww=np.concatenate(ws); Bm=np.array([bs(0,(xx-x0_)/h-k) for k in idx]); G=(Bm*ww) @ Bm.T
    c=np.linalg.solve(G,(Bm*ww) @ f(xx)); return c @ np.array([bs(0,(xq-x0_)/h-k) for k in idx])
zd_fd=(zat(x0+d,x)-zat(x0-d,x))/(2*d)
h_,A,Ai,Ab,rb,rt,zn,Pzd,x_,w_=run(N)
# 解析の zd は run 内。再計算して比べる
import types
print("道具の行（解析微分と有限差分 N=32）：‖z'_解析−z'_有限差分‖/‖z'‖ は run 内の zd と比べて下に")
