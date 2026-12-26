# C：#482 D 7886645001 4 節「格子の点の通過」の指数の独立の確かめ（1 次元・3 次 B スプラインの L² 射影・領域 (0,s) が s=12 を通る）。M2 ではない・拘束なし。
import numpy as np
from numpy.polynomial import polynomial as Pl
GX,GW=np.polynomial.legendre.leggauss(12)
def bs(i,x):                     # 一様な 3 次 B スプライン B_i：台 [i,i+4]，高さ 2/3
    t=x-i; out=np.zeros_like(x)
    m=(t>=0)&(t<1); out[m]=t[m]**3/6
    m=(t>=1)&(t<2); u=t[m]-1; out[m]=(-3*u**3+3*u**2+3*u+1)/6
    m=(t>=2)&(t<3); u=t[m]-2; out[m]=(3*u**3-6*u**2+4)/6
    m=(t>=3)&(t<4); u=4-t[m]; out[m]=u**3/6
    return out
def quad(s):                      # (0,s) を整数の点で割った求積
    brk=sorted(set([0.0]+[float(k) for k in range(1,int(np.ceil(s)))]+[s])); xs=[];ws=[]
    for a,b in zip(brk[:-1],brk[1:]):
        if b-a<=0: continue
        xs.append(0.5*(b+a)+0.5*(b-a)*GX); ws.append(0.5*(b-a)*GW)
    return np.concatenate(xs),np.concatenate(ws)
def proj(f,s,idx):
    x,w=quad(s); Bm=np.array([bs(i,x) for i in idx]); G=(Bm*w) @ Bm.T; c=np.linalg.solve(G,(Bm*w) @ f(x)); return x,w,c @ Bm
f=lambda x: np.sin(1.3*x)+0.1*x**2+np.cos(0.4*x)
print("通過の 1 次元：s=12+ε で、旧い空間（B_{-3}..B_{11}）と新しい空間（+B_{12}）の射影の差の L² ノルム vs ε")
prev=None
for eps in (0.4,0.2,0.1,0.05,0.025,0.0125,0.00625):
    s=12+eps; old=list(range(-3,12)); new=old+[12]
    x,w,po=proj(f,s,old); _,_,pn=proj(f,s,new); d=np.sqrt(np.sum(w*(pn-po)**2))
    sl="" if prev is None else "  傾き=%.2f"%(np.log(d/prev)/np.log(0.5)*-1 if False else np.log(prev/d)/np.log(2)*-1)
    print("  ε=%.5f：‖ΔPf‖=%.4e%s"%(eps,d,sl)); prev=d
# 道具の行：ε が大きい（B_12 が十分入った）で、ΔP f が B_12 の方向の成分に一致するか（階数 1）
eps=0.3; s=12+eps; old=list(range(-3,12)); new=old+[12]
x,w,po=proj(f,s,old); _,_,pn=proj(f,s,new); d=pn-po
B=bs(12,x); Bo=B-proj(lambda xx:bs(12,xx),s,old)[2]; e=Bo/np.sqrt(np.sum(w*Bo**2)); r=f(x)-po
print("道具の行（階数 1：‖ΔPf − ⟨r,ê⟩ê‖ / ‖ΔPf‖）=%.1e"%(np.sqrt(np.sum(w*(d-np.sum(w*r*e)*e)**2))/np.sqrt(np.sum(w*d**2))))
# 離散を替えた行：f を替える（滑らかさ・位相）
for ff,nm in ((lambda x:np.exp(0.2*x),"exp"),(lambda x:np.sin(2.1*x+0.3),"sin2.1")):
    out=[]
    for eps in (0.1,0.05,0.025,0.0125):
        s=12+eps; x,w,po=proj(ff,s,old); _,_,pn=proj(ff,s,new); out.append(np.sqrt(np.sum(w*(pn-po)**2)))
    print("  f=%s：‖ΔPf‖=%s  傾き=%s"%(nm,"/".join("%.2e"%v for v in out),"/".join("%.2f"%(np.log(a/b)/np.log(2)) for a,b in zip(out[:-1],out[1:]))))
