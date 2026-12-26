import numpy as np
# 2 次元の通過：Ω_t={y>=s*x+t}∩W、3 次の B スプライン（テンソル積・整数の並進）の相ごとの L² 射影 P_t f の、通過 t_c の前後の変化
from numpy.polynomial.legendre import leggauss
gx,gw=leggauss(8)
def B3(x):  # 基数の 3 次 B スプライン（台 [0,4]）
    x=np.asarray(x,float); o=np.zeros_like(x)
    m=(x>=0)&(x<1); o[m]=x[m]**3/6
    m=(x>=1)&(x<2); u=x[m]-1; o[m]=(-3*u**3+3*u**2+3*u+1)/6
    m=(x>=2)&(x<3); u=x[m]-2; o[m]=(3*u**3-6*u**2+4)/6
    m=(x>=3)&(x<4); u=4-x[m]; o[m]=u**3/6
    return o
IDX=[(i,j) for i in range(-3,10) for j in range(-3,10)]
W0,W1=-2,10
def clip(poly,s,t):   # y−s x−t>=0 の側
    out=[]; n=len(poly)
    f=lambda p:p[1]-s*p[0]-t
    for k in range(n):
        a,b=poly[k],poly[(k+1)%n]; fa,fb=f(a),f(b)
        if fa>=0: out.append(a)
        if (fa>=0)!=(fb>=0):
            u=fa/(fa-fb); out.append((a[0]+u*(b[0]-a[0]),a[1]+u*(b[1]-a[1])))
    return out
def quad(s,t):
    X=[];Y=[];Wt=[]
    for cx in range(W0,W1):
        for cy in range(W0,W1):
            p=clip([(cx,cy),(cx+1,cy),(cx+1,cy+1),(cx,cy+1)],s,t)
            if len(p)<3: continue
            for k in range(1,len(p)-1):
                A,Bv,C=np.array(p[0]),np.array(p[k]),np.array(p[k+1])
                area=abs((Bv[0]-A[0])*(C[1]-A[1])-(Bv[1]-A[1])*(C[0]-A[0]))/2
                if area<1e-30: continue
                u=(gx+1)/2; wu=gw/2
                for a in range(8):
                    for b in range(8):
                        uu=u[a]; vv=u[b]*(1-uu); w=wu[a]*wu[b]*(1-uu)*2*area  # Duffy
                        pt=A+uu*(Bv-A)+vv*(C-A)*1.0 if False else A+uu*(Bv-A)+ (u[b]*(1-uu))*(C-A)
                        X.append(pt[0]);Y.append(pt[1]);Wt.append(w)
    return np.array(X),np.array(Y),np.array(Wt)
def proj(f,s,t,Xref=None):
    X,Y,Wt=quad(s,t)
    cols=[];keep=[]
    for (i,j) in IDX:
        v=B3(X-i)*B3(Y-j)
        if (v*v*Wt).sum()>0: keep.append((i,j)); cols.append(v)
    Bm=np.array(cols).T
    sw=np.sqrt(Wt)
    Aq=Bm*sw[:,None]; bq=f(X,Y)*sw
    c,*_=np.linalg.lstsq(Aq,bq,rcond=1e-13)
    return keep,c
f=lambda x,y: np.sin(0.7*x+0.3)*np.cos(0.5*y)+0.1*x*y
def run(s,tc):
    # 基準：Ω_{tc} で、t=tc の空間（新しい基底は台が測度 0 でしか触れない）。その上の ‖P_{tc+ε}f − P_{tc}f‖（Ω_{tc+ε}≥Ω_{tc}：t が小さいほど Ω が広い。向き：t=tc−ε）
    X0,Y0,W0_=quad(s,tc)
    def val(keep,c,X,Y): return sum(ci*B3(X-i)*B3(Y-j) for (i,j),ci in zip(keep,c))
    k0,c0=proj(f,s,tc); v0=val(k0,c0,X0,Y0)
    out=[]
    for e in (1e-1,3e-2,1e-2,3e-3,1e-3):
        k1,c1=proj(f,s,tc-e); X1,Y1,W1_=quad(s,tc-e)
        d=np.sqrt(((val(k1,c1,X1,Y1)-val(k0,c0,X1,Y1))**2*W1_).sum()); out.append((e,d,len(k1)-len(k0)))
    return out
for s,tc,name in ((0.0,4.0,"格子の線に平行（面から入る）"),(0.5,4.0,"傾き 1/2：台の角から入る")):
    # tc：台 [0,4]² の B の角 (0,4) が y−s x=4 で触れる。他の B は先に入っているので、tc は最後に触れる物を探す
    o=run(s,tc); print(name)
    for (e,d,dn) in o: print("  ε=%.0e ‖ΔPf‖=%.3e 基底の増え=%d"%(e,d,dn))
    sl=[np.log(o[i][1]/o[i+1][1])/np.log(o[i][0]/o[i+1][0]) for i in range(len(o)-1)]
    print("  傾き（連続する対）",np.round(sl,2))
