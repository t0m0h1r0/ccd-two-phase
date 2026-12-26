# C：#482 D 7886645001 3 節「内部は並進の対称で PP'r が打ち消し、残るのは界面の帯：‖PP'r‖∼(V/h)‖r‖_{L²(帯)}」・「‖P'‖∼V/h」の独立の確かめ。1 次元・3 次 B スプラインの L² 射影・領域 (0,W)（物質で固定）・格子が速さ V で動く。M2 ではない・拘束なし。
import numpy as np
exec(open('s257_pass.py').read().split("f=lambda")[0])
GX,GW=np.polynomial.legendre.leggauss(10)
def setup(h,x0,W):
    # 基底：B((x−x0)/h − k) の台が (0,W) と交わる k；求積：格子の節点と端で割る
    k0=int(np.floor(-x0/h))-4; k1=int(np.ceil((W-x0)/h))+1
    idx=[k for k in range(k0,k1+1) if (k*h+x0< W) and ((k+4)*h+x0>0)]
    knots=sorted(set([0.0,W]+[x0+k*h for k in range(k0-1,k1+6) if 0<x0+k*h<W]))
    xs=[];ws=[]
    for a,b in zip(knots[:-1],knots[1:]):
        xs.append(0.5*(b+a)+0.5*(b-a)*GX); ws.append(0.5*(b-a)*GW)
    return idx,np.concatenate(xs),np.concatenate(ws)
def Pf(f,h,x0,W):
    idx,x,w=setup(h,x0,W); Bm=np.array([bs(0,(x-x0)/h-k) for k in idx]); G=(Bm*w) @ Bm.T
    z=np.linalg.solve(G,(Bm*w) @ f(x)) @ Bm; return x,w,z,idx
f=lambda x: np.sin(1.3*x)+0.1*x**2+np.cos(0.4*x)
W=1.37; V=1.0
print("N  | ‖PP'r‖=‖Pz'‖ | 内部(4h〜W−4h) | 帯(端から 4h 以内)の分 | ‖r‖_帯 | ‖Pz'‖/((V/h)‖r‖_帯) | ‖r‖_全体")
prev=None
for N in (16,32,64,128,256):
    h=1.0/N; off=0.37; d=2e-2*h
    # z(t±d)：格子が V d だけ動く＝x0 が ±V d
    x,w,zp,idx=Pf(f,h,off*h+V*d,W) if False else (None,None,None,None)
    xs=None
    # 共通の求積の上で比べる：d が小さいので求積の割り方（節点）が d だけ動く。そこで同じ求積（x0 のもの）に両者を評価
    idx0,x,w=setup(h,off*h,W)
    def Pat(x0):
        idx_,xx,ww=setup(h,x0,W); Bm=np.array([bs(0,(xx-x0)/h-k) for k in idx_]); G=(Bm*ww) @ Bm.T; c=np.linalg.solve(G,(Bm*ww) @ f(xx))
        Bm0=np.array([bs(0,(x-x0)/h-k) for k in idx_]); return c @ Bm0
    zpl=Pat(off*h+V*d); zmi=Pat(off*h-V*d); zd=(zpl-zmi)/(2*d); z0=Pat(off*h)
    # Pz'：z0 の空間（x0=off h）への射影
    Bm=np.array([bs(0,(x-off*h)/h-k) for k in idx0]); G=(Bm*w) @ Bm.T; Pzd=np.linalg.solve(G,(Bm*w) @ zd) @ Bm
    r=f(x)-z0
    band=(x<4*h)|(x>W-4*h); n2=lambda v,m=None: np.sqrt(np.sum(w*v*v*(1 if m is None else m)))
    A=n2(Pzd); Ai=n2(Pzd,~band); Ab=n2(Pzd,band); rb=n2(r,band); rt=n2(r)
    print("%d | %.3e | %.3e | %.3e | %.3e | %.3f | %.3e"%(N,A,Ai,Ab,rb,A/((V/h)*rb),rt),flush=True)
# ‖P'‖∼V/h：K の中の v で ‖Q v'‖/‖v‖ の最大（逆不等式の鋭さ）
print("‖Q v'‖/‖v‖ の最大（v∈K）×h/V：")
for N in (16,32,64):
    h=1.0/N; idx,x,w=setup(h,0.37*h,W)
    Bm=np.array([bs(0,(x-0.37*h)/h-k) for k in idx]); dB=np.gradient(Bm,axis=1)  # 粗い：解析微分に替える
    def dbs(i,xx):
        eps=1e-6; return (bs(0,(xx-0.37*h)/h-i+eps)-bs(0,(xx-0.37*h)/h-i-eps))/(2*eps)/h
    dBm=np.array([dbs(k,x) for k in idx]); G=(Bm*w) @ Bm.T; Dm=(dBm*w) @ Bm.T; C=(dBm*w) @ dBm.T
    Mq=C-Dm @ np.linalg.solve(G,Dm.T); ev=np.linalg.eigvals(np.linalg.solve(G,Mq)).real
    print("  N=%d：sqrt(最大固有値)×h=%.3f"%(N,np.sqrt(ev.max())*h))
