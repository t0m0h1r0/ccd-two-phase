import os
import sys,resource,itertools; sys.dont_write_bytecode=True; resource.setrlimit(resource.RLIMIT_AS,(3<<30,3<<30))
import numpy as np; sys.path.insert(0,os.environ.get('CREST_A','.')+'/scratch-r2'); sys.path.insert(0,os.environ.get('CREST_A','.')+'/scratch-ba')
from t4 import phi
EPS=1e-9
def wt(d): # 6 点 0..-5 の外挿：位置 +d
    x=np.arange(0,-6,-1.); return np.array([np.prod([(d-x[q])/(x[p]-x[q]) for q in range(6) if q!=p]) for p in range(6)])
WT={d:wt(d) for d in range(1,40)}
def tables(a,b,nodes,single):
    """nodes: 点の一覧。返り値 base[j]=(係数辞書)、extra=[辞書]（式 =0）"""
    sg=lambda j:a*(j[0]-2)+b*(j[1]-2)
    on=(lambda j:j==(2,2)) if single else (lambda j:abs(sg(j))<EPS)
    base,extra={},[]
    def block(j,e,inn):
        d=1
        while not inn((j[0]-d*e[0],j[1]-d*e[1])): d+=1
        return d
    for j in nodes:
        s=sg(j)
        if (s<-EPS) and not on(j): continue
        if s>=a+b-EPS: continue
        seen=set(); cand=[]
        # 効く角：横・縦に並ぶ線上の節点
        rel=[p for p in {(j[0]-k,j[1]) for k in range(1,30)}|{(j[0],j[1]-k) for k in range(1,30)} if on(p)]
        for bits in itertools.product((0,1),repeat=len(rel)):
            st=dict(zip(rel,bits)); inn=lambda p:(st.get(p,0)==1) if on(p) else sg(p)<-EPS
            dh,dv=block(j,(1,0),inn),block(j,(0,1),inn); e,d=((1,0),dh) if dh<=dv else ((0,1),dv)
            if (e,d) in seen: continue
            seen.add((e,d)); cand.append({(j[0]-(d+q)*e[0],j[1]-(d+q)*e[1]):WT[d][q] for q in range(6)})
        base[j]=cand[0]                      # bits=0：角は全部外
        for c in cand[1:]: q={k:-v for k,v in c.items()}; q[j]=q.get(j,0)+1.; extra.append(q)
    return base,extra
def trace(a,b,r,off,M,single=False,ng=8,kind=None,k=0):
    a0=a; 
    nrm=np.hypot(a,b); t=np.array([b,-a])/nrm; n=np.array([a,b])/nrm; half=r*(M/2+4)
    J=int(half+14); nodes=[(i,k) for i in range(-J,J+1) for k in range(-J,J+1) if -14*nrm<a*i+b*k<3*(a+b)-EPS and abs(np.dot((i,k),t))<half+12]

    if kind is None: base,extra=tables(a,b,nodes,single)
    else: base,extra=special(kind,nodes,k)
    sg=lambda j:a*(j[0]-2)+b*(j[1]-2); inner=[j for j in nodes if sg(j)<-EPS and not (single and j==(2,2))]; ix={j:i for i,j in enumerate(inner)}; nI=len(inner)
    memo={}
    def red(j):
        if j in ix: return {ix[j]:1.}
        if j in memo: return memo[j]
        o={}
        if j not in base: memo[j]=None; return None
        for p,v in base[j].items():
            q=red(p)
            if q is None: memo[j]=None; return None
            for k,w in q.items(): o[k]=o.get(k,0)+v*w
        memo[j]=o; return o
    # 跡：線は節点の座標で原点を通る（角 (0,0)）
    kn=[-half,half]; 
    for d in(0,1):
        if abs(t[d])>1e-12: kn+=[v for v in np.arange(-J,J+1)/t[d]]
    cs=[(m+off+.5*z)*r for m in range(-M-8,M+9) for z in(0,1)]; kn=np.unique(np.round(np.array(kn+cs),12)); kn=kn[(kn>=-half-1e-9)&(kn<=half+1e-9)]
    g,w=np.polynomial.legendre.leggauss(ng); mid=(kn[1:]+kn[:-1])/2; h2=(kn[1:]-kn[:-1])/2; s=(mid[:,None]+h2[:,None]*g).ravel(); ws=(h2[:,None]*w).ravel()
    X=s[:,None]*t; T0=np.zeros((len(s),nI)); T1=np.zeros((len(s),nI))
    for j in nodes:
        dx,dy=X[:,0]-j[0],X[:,1]-j[1]; m_=(abs(dx)<3)&(abs(dy)<3)
        if not m_.any(): continue
        px,py=phi(dx[m_]),phi(dy[m_]); v0=px*py; v1=n[0]*phi(dx[m_],1)*py+n[1]*px*phi(dy[m_],1); q=red(j)
        if q is None: raise RuntimeError(('結び先なし',j))
        for k,c in q.items(): T0[m_,k]+=c*v0; T1[m_,k]+=c*v1
    ms=np.arange(M)-M/2+.5
    def on_(A): L=np.linalg.cholesky((A*ws[:,None]).T@A); return np.linalg.solve(L,A.T)*ws
    Hp=on_(np.stack([phi(s/r-off-m-.5,1) for m in ms],1)); Hq=on_(np.stack([phi(s/r-off-m,1) for m in ms],1)); Z=on_(np.stack([phi(s/r-off-m) for m in ms],1))
    F=(Hp@T0,Hq@T0,Z@T1)
    rows=[]
    for q in extra:
        v=np.zeros(nI); ok=True
        for p,c in q.items():
            z=red(p)
            if z is None: ok=False;break
            for k,cc in z.items(): v[k]+=c*cc
        if ok and abs(v).max()>1e-9 : rows.append((v,q))
    V=None; g=None
    if rows:
        Gm=np.array([v/np.linalg.norm(v) for v,_ in rows]); u,sv,vt=np.linalg.svd(Gm,full_matrices=False); kk=(sv>1e-9*sv[0]).sum(); V=vt[:kk]; g=sv[kk-1]
    return dict(F=F,V=V,g=g,rows=rows,inner=inner)
def ap(F,V): return F if V is None else F-(F@V.T)@V
def special(kind,nodes,k):
    ex=[]; base={}
    if kind=='45': # 節点の番号は D の (0,0) が (2,2)
        sg=lambda j:j[0]+j[1]-4
        for j in nodes:
            if 0<=sg(j)<2: base[j]={(j[0]-(sg(j)+1)-q,j[1]):WT[sg(j)+1][q] for q in range(6)}
        def ln(j,e,d): return {(j[0]-(d+q)*e[0],j[1]-(d+q)*e[1]):WT[d][q] for q in range(6)}
        def dif(A,B):
            o=dict(A)
            for p,v in B.items(): o[p]=o.get(p,0)-v
            return o
        for t in range(-(k//2),k-k//2):
            j=(t+2,1-t+2); ex.append(dif(ln(j,(0,1),1),ln(j,(1,0),2))); j=(t+3,1-t+2); ex.append(dif(ln(j,(0,1),2),ln(j,(1,0),3)))
    else: # 平行：線 y=0、相は下
        from math import comb
        for j in nodes:
            if j[1]==2: base[j]={(j[0],1-q):WT[1][q] for q in range(6)}
        for t in range(-(k//2),k-k//2): ex.append({(t+3-q,2):(-1.)**q*comb(6,q) for q in range(7)})
    return base,ex
def beta(L,H,w,noV=False,noq=False,one=False):
    P=lambda F,T:F if noV else ap(F,T['V'])
    if one: A=P(np.vstack(L['F']),L); return np.linalg.svd(A,compute_uv=False)[-1]
    pl,ql,tl=L['F']; ph,qh,th=H['F']
    if noq: A=np.hstack([P(np.vstack([pl,tl]),L),P(np.vstack([-ph,th]),H)])
    else: A=np.hstack([P(np.vstack([pl,w*ql,tl]),L),P(np.vstack([-ph,(1-w)*qh,th]),H)])
    return np.linalg.svd(A,compute_uv=False)[-1]
def pair(a,b,r,off,M,single=False,kind=None,k=0,ng=8):
    L=trace(a,b,r,off,M,single,ng,kind,k)
    H=L if kind else trace(b,a,r,off,M,single,ng)
    return L,H
