import numpy as np, mpmath as mp
from s289_geom import phi,dphi
mp.mp.dps=45
Nc=16;th=2*mp.pi/Nc;ph=sum(phi(mp.mpf(k))*mp.cos(k*th) for k in range(-3,4));rc=12/ph
rng=np.random.default_rng(3);cof=[[mp.mpf(float(a)) for a in rng.standard_normal((6,6)).ravel()] for _ in range(2)]
def vloc(k,u,w): # v_k(u,w)  u=x-36,w=y-24
    return sum(cof[k][6*a+b]*u**a*w**b for a in range(6) for b in range(6))
def dvx(k,u,w): return sum(a*cof[k][6*a+b]*u**(a-1)*w**b for a in range(1,6) for b in range(6))
def dvy(k,u,w): return sum(b*cof[k][6*a+b]*u**a*w**(b-1) for a in range(6) for b in range(1,6))
def divv(u,w): return dvx(0,u,w)+dvy(1,u,w)
def run(eps,gap=0):
    C={j:(24+rc*mp.cos(j*th)+(eps if True else 0),24+rc*mp.sin(j*th)) for j in range(-3,4)}
    def X(s,d=0):
        f=phi if d==0 else dphi
        return sum(C[j][0]*f(s-j) for j in C),sum(C[j][1]*f(s-j) for j in C)
    # 極 σ=0 は x 最大。交点 x=36：σ_b>0 を求める
    sb=mp.findroot(lambda s:X(s)[0]-36,mp.sqrt(2*eps/ (-X(mp.mpf('1e-30'),0)[0]*0+mp.mpf(1)) )/10 if False else mp.sqrt(eps)/3)
    yb=X(sb)[1]
    # L：下の辺 y=24（x:36→36+eps）、曲線 σ:0→σb、左の辺 x=36（y:yb→24）。flux=v_x dy − v_y dx
    L1=mp.quad(lambda x:-vloc(1,x-36,0),[36,36+eps])
    def arc(s):
        x,y=X(s);dx,dy=X(s,1);return vloc(0,x-36,y-24)*dy-vloc(1,x-36,y-24)*dx
    L2=mp.quad(arc,[0,sb])
    L3=mp.quad(lambda y:vloc(0,0,y-24)*(-1),[yb,24]) if False else -mp.quad(lambda y:vloc(0,0,y-24),[24,yb])
    # 輪が閉じない隙間 gap（辺の端の y を gap だけずらす・A の「各切れ端が自分の端点を持つ」型）
    L3g=-mp.quad(lambda y:vloc(0,0,y-24),[24,yb+gap])
    S=mp.quad(lambda x:abs(vloc(1,x-36,0)),[36,36+eps])+mp.quad(lambda s:abs(arc(s)),[0,sb])+mp.quad(lambda y:abs(vloc(0,0,y-24)),[24,yb])
    # R：独立に ∫div v dA = ∫dσ y'(σ)∫_{36}^{x(σ)} div v dx
    def inner(s):
        x,y=X(s);dy=X(s,1)[1]
        return dy*mp.quad(lambda xx:divv(xx-36,y-24),[36,x])
    R=mp.quad(inner,[0,sb])
    return S,L1+L2+L3-R,L1+L2+L3g-R,sb,yb-24
print("ε（極の線からの越え）・S・|L−R|（厳密）・|L−R|（端点の隙間 5e-19）・隙間の時の |L−R|/S")
for eps in (mp.mpf('1e-6'),mp.mpf('1e-9'),mp.mpf('1e-12'),mp.mpf('1e-15')):
    S,e0,eg,sb,yb=run(eps,mp.mpf('5e-19'))
    print("ε=%s  S=%s  |L−R|=%s  隙間あり %s  比 %s  (σ_b=%s, y_b−24=%s)"%(mp.nstr(eps,2),mp.nstr(S,3),mp.nstr(abs(e0),2),mp.nstr(abs(eg),3),mp.nstr(abs(eg)/S,3),mp.nstr(sb,3),mp.nstr(yb,3)),flush=True)
