import numpy as np
from s249_pair_form import phi
from numpy.polynomial.legendre import leggauss
s=np.linspace(0,1,7)[:-1]+0.137
print("Σ_m φ̃(s−m) − 1（全ての整数 m）:",max(abs(sum(phi(s-m) for m in range(-8,9))-1)))
r=np.random.default_rng(2);G=20
cij=r.standard_normal((G,G))
def psi_grad(x,y):  # ψ=Σ c_ij φ̃(x-i)φ̃(y-j)（周期 G）
    fx=sum(np.stack([sum(phi(x-i-k*G) for k in (-1,0,1)) for i in range(G)]) for _ in [0]) if False else None
    X=np.stack([sum(phi(x-i-k*G) for k in (-1,0,1)) for i in range(G)]);dX=np.stack([sum(phi(x-i-k*G,1) for k in (-1,0,1)) for i in range(G)])
    Y=np.stack([sum(phi(y-j-k*G) for k in (-1,0,1)) for j in range(G)]);dY=np.stack([sum(phi(y-j-k*G,1) for k in (-1,0,1)) for j in range(G)])
    return np.einsum('ij,iq,jq->q',cij,dX,Y),np.einsum('ij,iq,jq->q',cij,X,dY)
R=6.37;cx=10.31;cy=9.77
def curve(sg): return cx+R*np.cos(sg),cy+R*np.sin(sg),-R*np.sin(sg),R*np.cos(sg)
# 格子線との交点でσを分ける
cuts=[0.0,2*np.pi]
for g in range(0,G+1):
    for val,f in ((g-0.0,lambda v:np.arccos(np.clip((v-cx)/R,-1,1))),(g,lambda v:np.arcsin(np.clip((v-cy)/R,-1,1)))):
        pass
sg=np.linspace(0,2*np.pi,2000001);xs,ys=curve(sg)[:2]
for arr in (xs,ys):
    for g in range(G+1):
        idx=np.where(np.diff(np.sign(arr-g))!=0)[0]
        for i in idx: cuts.append(sg[i]-(arr[i]-g)*(sg[i+1]-sg[i])/(arr[i+1]-arr[i]))
cuts=np.unique(np.array(cuts))
def resid(p,split=True):
    xg,wg=leggauss(p);tot=0
    br=cuts if split else np.linspace(0,2*np.pi,len(cuts))
    for a,b in zip(br[:-1],br[1:]):
        t=(a+b)/2+(b-a)/2*xg;w=wg*(b-a)/2
        X,Y,dX,dY=curve(t);gx,gy=psi_grad(X,Y);tot+=np.sum(w*(gx*dX+gy*dY))
    return tot
print("交点で分割・Gauss 点数 p ごとの ∮∂_σψ（0 のはず）：")
for p in (3,6,10,15,20): print(" p=%2d"%p,"%.2e"%resid(p))
print("分割なし（同じ区間数）p=10:","%.2e"%resid(10,False))
