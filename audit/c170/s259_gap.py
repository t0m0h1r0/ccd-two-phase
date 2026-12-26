# C：#482 D 7886645001 5 節：E_gap=‖P1Qm(z0−2zm+z1)‖ の厳密な上界（2‖r_m‖+‖r0‖+‖r1‖）・恒等式 P1Qm(z0−2zm+z1)=2P1 r_m−P1Qm r0+P1Pm r1・小さい α で α³‖r‖_帯・α≳1 で飽和。1 次元 3 次 B スプライン（s258b と同じ）。
import numpy as np
exec(open('s258b.py').read().split("print(\"N  |")[0])
def space(x0,h,Wd=W):
    k0=int(np.floor(-x0/h))-4; k1=int(np.ceil((Wd-x0)/h))+1
    return [k for k in range(k0,k1+1) if (k*h+x0<Wd) and ((k+4)*h+x0>0)]
def make(h,x0s):
    kn=set([0.0,W])
    for x0 in x0s:
        k0=int(np.floor(-x0/h))-6; k1=int(np.ceil((W-x0)/h))+6
        kn|=set(x0+k*h for k in range(k0,k1) if 0<x0+k*h<W)
    kn=sorted(kn); xs=[];ws=[]
    for a,b in zip(kn[:-1],kn[1:]): xs.append(0.5*(b+a)+0.5*(b-a)*GX); ws.append(0.5*(b-a)*GW)
    return np.concatenate(xs),np.concatenate(ws)
def proj(h,x0,x,w,v):
    idx=space(x0,h); Bm=np.array([bs(0,(x-x0)/h-k) for k in idx]); sw=np.sqrt(w)
    Q,Rr=np.linalg.qr((Bm*sw).T)          # 列ごとに後退安定：端の薄い切れ端の基底でも G を作らない
    return (Q @ (Q.T @ (sw*v)))/sw
def run2(N,alpha,off0):
    h=1/N; tau=alpha*h/V; x0=off0*h
    x,w=make(h,[x0,x0+V*tau/2,x0+V*tau]); fx=f(x); nm=lambda v:np.sqrt(np.sum(w*v*v))
    z0=proj(h,x0,x,w,fx); zm=proj(h,x0+V*tau/2,x,w,fx); z1=proj(h,x0+V*tau,x,w,fx)
    r0,rm,r1=fx-z0,fx-zm,fx-z1
    Pm=lambda v:proj(h,x0+V*tau/2,x,w,v); P1=lambda v:proj(h,x0+V*tau,x,w,v)
    Qm=lambda v:v-Pm(v)
    gap=P1(Qm(z0-2*zm+z1)); ident=2*P1(rm)-P1(Qm(r0))+P1(Pm(r1))
    band=(x<4*h)|(x>W-4*h); rb=np.sqrt(np.sum(w*r0*r0*band))
    return nm(gap),nm(gap-ident)/max(nm(gap),1e-300),2*nm(rm)+nm(r0)+nm(r1),rb
print("E_gap（α=Vτ/h）：N=32・格子の位置 off0=0.37・0.81 の最大／恒等式の相対差／厳密な上界／E_gap/‖r‖_帯")
for N in (32,64):
    for al in (0.02,0.05,0.1,0.2,0.4,0.8,1.6,3.2):
        rs=[run2(N,al,o) for o in (0.37,0.81)]
        g=max(r[0] for r in rs); idr=max(r[1] for r in rs); ub=min(r[2] for r in rs); rb=rs[0][3]
        print(" N=%d α=%.2f：E_gap=%.3e 恒等式の相対差=%.1e 上界=%.3e（E_gap≤上界：%s）E_gap/‖r‖_帯=%.3e  E_gap/(α³‖r‖_帯)=%.2f"%(N,al,g,idr,ub,g<=ub*(1+1e-9),g/rb,g/(al**3*rb)),flush=True)
