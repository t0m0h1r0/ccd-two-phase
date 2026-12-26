import numpy as np, disp
R=.26; b=dict(rL=1e-3,rH=1.,mL=.01,mH=.01,g=.1); f=lambda **k: (lambda q: disp.track(3,R,q['rL'],q['rH'],q['mL'],q['mH'],q['g']))({**b,**k}); s0=f()
for nm,k in (('gamma +2%',dict(g=.102)),('gamma +5%',dict(g=.105)),('mu both +5%',dict(mL=.0105,mH=.0105)),('mu_L -> mu/100',dict(mL=1e-4)),('density ratio 100',dict(rL=1e-2)),('density ratio 1e4',dict(rL=1e-4)),('no viscosity (1e-3)',dict(mL=1e-5,mH=1e-5))):
    s=f(**k); print('%-22s decay %+.4f  frequency %+.4f'%(nm,s.real/s0.real-1,s.imag/s0.imag-1))
import boxv
s=-3.51323226+9.73412177j; A=boxv.system(s,R,1e-3,1.,.01,.01,.1,6,True); m=np.abs(A).max(1)[:,None]; U,S,V=np.linalg.svd(A/m); v=V[-1].conj(); print('singular values (last two)',S[-2:],'residual of the interface conditions',np.abs(A/m @ v).max()/np.abs(v).max())
a=s; M=6; psiL=v[:M]+v[M:2*M]; 
import cmath
kL=np.sqrt(a*1e-3/.01); 
# xi_m from the inner side: u_r = sum m psi_m cos(m th)/R
xi=np.arange(1,M+1)*(v[:M]+v[M:2*M])/R/a; print('|xi_m/xi_3|, m = 1..6:',['%.1e'%abs(x) for x in xi/xi[2]])
print('layer thickness 1/Re k_H = %.4f, h = .0417 .0278 .0208; inner layer 1/Re k_L = %.3f'%(1/np.sqrt(a/.01).real,1/kL.real))
