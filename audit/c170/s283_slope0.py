import numpy as np, sys
sys.argv=['x']
from s249_pair_form import phi
x=np.linspace(-4,4,800001);dx=x[1]-x[0];f=phi(x+0.0)  # support check
supp=x[np.abs(f)>1e-14];print("φ̃ 台",supp.min(),supp.max(),"総和∫",f.sum()*dx)
# 対称の中心を求める
c=(f*x).sum()/f.sum();print("重心",c)
xc=x-c
def hat(k): return (f*np.exp(-1j*k*xc)).sum()*dx
def F(kap,d,L=60):
    ls=np.arange(-L,L)
    kl=kap+2*np.pi*ls
    w=np.array([abs(hat(k))**2 for k in kl])
    P=(1j*kl*w*np.exp(1j*kl*d)).sum(); s0=w.sum()
    return abs(P)**2/(kap*s0)**2
print("D の表の道具の行：F(π,δ)=0,0.5,1 at δ=0,1/4,1/2")
for d in (0,.25,.5): print("κ=π δ=",d,F(np.pi,d))
print("傾き 0：δ を走査（単位＝格子の 1 セル）")
for kap in (np.pi/4,np.pi/2,3*np.pi/4,0.9*np.pi,np.pi):
    print("κ/π=%.2f"%(kap/np.pi),["%.4f"%F(kap,d) for d in (0,.125,.25,.375,.5)])
def Ft(kap,d,L=60):
    ls=np.arange(-L,L);kl=kap+2*np.pi*ls
    w=np.array([abs(hat(k))**2 for k in kl]);P=(w*np.exp(1j*kl*d)).sum()
    return abs(P)**2/w.sum()**2
print("接線（偶）：F_t(κ,δ)")
for kap in (np.pi/2,0.9*np.pi,np.pi):
    print("κ/π=%.2f"%(kap/np.pi),["%.4f"%Ft(kap,d) for d in (0,.125,.25,.375,.5)])
