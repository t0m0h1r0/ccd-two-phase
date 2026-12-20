# C：D の初問の返答（#482 7878822189）の「式」の独立の確かめ：次元（N+10）・補題 1・命題 3 の次元の数え（m=1..5）。定義から（D の結論を前提にしない）。
import sys,io,contextlib,math
sys.path.insert(0,'.')
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import s202_thin_film_exact as E
E.N=64
P0={cp:np.array([float(v) for v in E.phi_cell(0,cp%64)]) for cp in range(-3,3)}
def dpoly(co): return np.array([k*co[k] for k in range(1,len(co))]) if len(co)>1 else np.zeros(1)
def phi0(u,der=0):
    u=np.asarray(u,float); out=np.zeros_like(u); c=np.floor(u).astype(int); t=u-c
    for cp,co in P0.items():
        m=(c==cp)
        if m.any():
            cc=co
            for _ in range(der): cc=dpoly(cc)
            out[m]=np.polyval(cc[::-1],t[m])
    return out
Ny=16
def phi(j,x,der=0):          # 環の φ̃_j（像の和）
    x=np.asarray(x,float); return sum(phi0(x-j-Ny*m,der) for m in (-1,0,1))
def a_k(k,d):
    v=d**k/math.factorial(k)
    if k>=2: v-=4/15*d**(k-2)/math.factorial(k-2)
    if k>=4: v+=17/450*d**(k-4)/math.factorial(k-4)
    return v
def Psi(k,s,x,der=0):
    """Ψ_k(x;s)：直接の式（無限の格子で、環へは像の和）：x<s：−Σ_{x_j≥s}a_kφ̃_j・x≥s：+Σ_{x_j<s}a_kφ̃_j"""
    x=np.asarray(x,float); out=np.zeros_like(x)
    for m in (-1,0,1):
        xx=x+Ny*m                     # 像（無限の格子上の同じ関数を周期に足す）
        for j in range(int(math.floor(s))-8,int(math.floor(s))+9):
            dj=j-s
            ph=phi0(xx-j,der)          # 無限の格子の φ̃_j（j は s の近く）
            left=xx<s
            out+=np.where(left,-ph*a_k(k,dj) if dj>=0 else 0.0*ph,0.0)+np.where(~left,ph*a_k(k,dj) if dj<0 else 0.0*ph,0.0)
    return out
def basis_S(x,der=0): return np.stack([phi(j,x,der) for j in range(Ny)],1)
def build(m,s1,s2,der,x):
    cols=[basis_S(x,der)]
    for s in (s1,s2):
        for k in range(1,m+1): cols.append(Psi(k,s,x,der)[:,None])
    return np.hstack(cols)
def rank(A,tol=1e-9):
    sv=np.linalg.svd(A,compute_uv=False); return int(np.sum(sv>tol*sv[0]))
th=0.25; s1=8+th; s2=s1+8
xs=np.linspace(0,Ny,6401)[:-1]+1e-7
heavy=(xs>=s1)&(xs<s2); light=~heavy
print("N=%d・界面 s1=%.2f・s2=%.2f・軽い相の長さ n=%d セル"%(Ny,s1,s2,int(round(light.sum()/400))))
for m in (1,2,3,4,5):
    V=build(m,s1,s2,0,xs); dV=build(m,s1,s2,1,xs)
    Q=np.hstack([dV,np.ones((len(xs),1))])
    # 連続性：V の値が界面で連続（Ψ_k は連続）か：s1 の前後 1e-9 の差
    cont=max(np.abs(build(m,s1,s2,0,np.array([s1+1e-9]))-build(m,s1,s2,0,np.array([s1-1e-9]))).max(),np.abs(build(m,s1,s2,0,np.array([s2+1e-9]))-build(m,s1,s2,0,np.array([s2-1e-9]))).max())
    dimV=rank(V); dimQ=rank(Q)
    QL=Q[light]; QH=Q[heavy]
    # Q⁰：重い相で 0 の関数（全て q の係数ベクトルの零空間）
    U,S,Vt=np.linalg.svd(QH,full_matrices=True); r=int(np.sum(S>1e-9*S[0])); N0=Vt[r:].T
    dimQ0L=rank(QL@N0) if N0.shape[1]>0 else 0
    dimQL=rank(QL)
    n=int(round(light.sum()/400))
    print("m=%d：dim V*=%d・dim Q*=%d（全体）・Q|_軽 の次元 %d（D：≥n+4=%d）・Q⁰|_軽 の次元 %d（D：≤n−6+2m=%d）・余次元 %d（D：≥2(5−m)=%d）・Ψ の連続の差 %.1e"%(m,dimV,dimQ,dimQL,n+4,dimQ0L,n-6+2*m,dimQL-dimQ0L,2*(5-m),cont),flush=True)
