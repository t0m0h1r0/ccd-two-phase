import sys; sys.argv=[sys.argv[0]]
exec(open('s249_pair_form.py').read().split("if __name__=='__main__':")[0])
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
def setup(N,rng,Rc=None,cx=0.37,cy=0.61):
    R=N/(2*np.pi)*1.0; th=2*np.pi*np.arange(N)/N
    c=np.stack([R*np.cos(th)+cx,R*np.sin(th)+cy],1)
    I=np.arange(-int(R)-6,int(R)+8); 
    b=rng.standard_normal((len(I),len(I)))*0.3
    return N,c,I,b
def curve(N,c):
    def X(s,der=0): return sum(c[k,0]*sum(phi(s-k+q*N,der) for q in (-1,0,1)) for k in range(N))
    def Y(s,der=0): return sum(c[k,1]*sum(phi(s-k+q*N,der) for q in (-1,0,1)) for k in range(N))
    return X,Y
def mu(N,m,s,der=0): return sum(phi(s-m+q*N,der) for q in (-1,0,1))
def Psi_eval(I,b,x,y,dx=0,dy=0):
    fx=np.array([phi(x-i,dx) for i in I]); fy=np.array([phi(y-j,dy) for j in I])   # (nI,npts)
    return np.einsum('ik,ij,jk->k',fx,b,fy)
def breakpoints(N,X,Y,split):
    pts=set(float(k) for k in range(N+1))
    if split:
        ss=np.linspace(0,N,N*400+1)
        for F in (X,Y):
            v=F(ss)
            for k in range(len(ss)-1):
                a,b_=v[k],v[k+1]
                if np.floor(a)!=np.floor(b_):
                    lvl=max(np.floor(a),np.floor(b_)) if a!=b_ else None
                    try: pts.add(brentq(lambda s:F(s)-lvl,ss[k],ss[k+1],xtol=1e-14))
                    except Exception: pass
    return np.array(sorted(pts))
def rows(N,X,Y,I,b,bp,n,form,uniform=None):
    g,w=leggauss(n); out=np.zeros(N)
    for a,bb in zip(bp[:-1],bp[1:]):
        s=(a+bb)/2+(bb-a)/2*g; wt=(bb-a)/2*w
        x,y=X(s),Y(s); xd,yd=X(s,1),Y(s,1)
        if uniform is None:
            P=Psi_eval(I,b,x,y); Px=Psi_eval(I,b,x,y,1,0); Py=Psi_eval(I,b,x,y,0,1)
        else:
            U1,U2=uniform; P=U1*y-U2*x; Px=-U2*np.ones_like(x); Py=U1*np.ones_like(x)
        for m in range(N):
            if form=='direct': out[m]+=np.sum(wt*mu(N,m,s)*(Py*yd+Px*xd))
            else:              out[m]+=-np.sum(wt*mu(N,m,s,1)*P)
    return out
rng=np.random.default_rng(2)
for N in (16,32):
    N,c,I,b=setup(N,rng); X,Y=curve(N,c)
    print("N=%d：行の和 |Σ_m 行|（相対＝絶対値の和で割る）"%N)
    for split in (True,False):
        bp=breakpoints(N,X,Y,split); 
        for form in ('direct','stream'):
            res=[]
            for n in (2,3,4,5,8,12):
                r=rows(N,X,Y,I,b,bp,n,form); res.append(abs(r.sum())/max(np.abs(r).sum(),1e-300))
            print("  %s・%s：%s"%("交点で区切る" if split else "節点だけ",form," ".join("n=%d %.1e"%(n,v) for n,v in zip((2,3,4,5,8,12),res))),flush=True)
    # 並進：一様な流れの流れ関数の形の行 vs 形の側の行（直、n 十分）
    bp=breakpoints(N,X,Y,False); ref=rows(N,X,Y,I,b,bp,12,'direct',uniform=(0.7,-0.4))
    print("  並進の再現（流れ関数の形 vs 直・n=12 の行、相対の最大差）：",end="")
    for n in (3,4,5,6):
        r=rows(N,X,Y,I,b,bp,n,'stream',uniform=(0.7,-0.4)); print("n=%d %.1e"%(n,np.abs(r-ref).max()/np.abs(ref).max()),end="  ")
    print()
