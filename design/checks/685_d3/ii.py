import os
import os,sys; sys.dont_write_bytecode=True
import numpy as np
sys.path.insert(0,os.environ.get('CREST_A','.')+'/scratch-r2'); import r3g as G
from curve import phihat
from t4 import phi
R=G.R; N=G.N; NC=G.NC; h=1/N; th=2*np.pi/NC; c0=(.5+.31*h)+1j*(.5+.17*h)
if N==24:
    g,w=np.polynomial.legendre.leggauss(12); x=(np.arange(-3,3)[:,None]+.5+g/2).ravel(); W=np.tile(w/2,6)
    # 係数 a(i)：i^6 を節点で補間（多項式の逆：8/15,2/9,1/90 の対称の列）
    from numpy.polynomial import polynomial as Pn
    m={0:8/15,1:2/9,-1:2/9,2:1/90,-2:1/90}; A=np.array([[sum(v*(k**(i-j) if i-j else 1)*__import__('math').comb(i,j) for k,v in m.items()) if j<=i else 0 for i in range(7)] for j in range(7)],float); a=np.linalg.solve(A,np.eye(7)[6])
    b=x**6-sum(Pn.polyval(float(i),a)*phi(x-i) for i in range(-7,8)); print('(b) b の平均 %.2e'%(b[(x>0)&(x<1)]@W[(x>0)&(x<1)]),'0 次・1 次の積率',['%.1e'%(W@(b*x**k*phi(x,d))) for d in(2,0) for k in(0,1)],'（∫φ̃″, ∫xφ̃″: %.1e %.1e）'%(W@phi(x,2),W@(x*phi(x,2))),'Σφ̃″ %.1e'%abs(sum(phi(x[(x>0)&(x<1)]-i,2) for i in range(-5,6))).max())
c=c0+.25*np.exp(1j*th*np.arange(NC))/phihat(th)[0].real
S=R.Space(c,N,{'L':1.,'H':1.},ngc=8); E,_=R.build_ext(S,1); t=np.linspace(0,2*np.pi,2001)[:-1]
x=np.arange(N)*h; Xg,Yg=np.meshgrid(x,x,indexing='ij'); d=np.hypot((Xg-c0.real+.5)%1-.5,(Yg-c0.imag+.5)%1-.5)-.25; z=np.clip((abs(d)-.10)/.10,0,1); ps=d*(1-z**4*(35-84*z+70*z*z-20*z**3))
s=8/15+4/9*np.cos(2*np.pi*np.arange(N)/N)+2/90*np.cos(4*np.pi*np.arange(N)/N); co=np.fft.ifft2(np.fft.fft2(ps)/s[:,None]/s[None,:]).real
from curve import *
zc=c0+.25*np.exp(1j*t)*(1-0.)
for ph in 'LH':
    nd=S.nodes[ph]; o=S.off[ph]; ci=S.ext_rows[ph][0]; cr=np.zeros(E.shape[1])
    for k_,v in ci.items():
        if k_[0]!='const': cr[v]=co[k_[0]%N,k_[1]%N]
    B=G.bmat(S,ph,zc.real%1,zc.imag%1)[0]; v=np.asarray(B@(E@cr)).ravel(); u,w_=v[:len(t)],v[len(t):]
    ta=-u*np.sin(t)+w_*np.cos(t); no=u*np.cos(t)+w_*np.sin(t); k=ta.mean(); sc=min([f*q for f in(1,h,1/h) for q in(1,-1)],key=lambda q:abs(k/q-1))
    print(N,ph,'J/|Γ|−1 = %.2e'%(k/sc-1),'接線の外れ max %.2e'%abs(ta/sc-1).max(),'法線 max %.2e'%abs(no/sc).max(),flush=True)
