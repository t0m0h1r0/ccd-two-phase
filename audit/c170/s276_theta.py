import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_trapezoid
# 目標 Γ：r_T(θ)=R0+Σ a_k cos(kθ+φ_k)（ガレルキンの形の係数の代わりのフーリエ）。像 Γ*：別の揺れ（同じ囲む面積に正規化）。
def area_polar(r_fun,K=4000):
    th=np.linspace(0,2*np.pi,K,endpoint=False); r=r_fun(th); return 0.5*np.sum(r*r)*(2*np.pi/K)
def make(coefs,R0):
    return lambda th: R0+sum(a*np.cos(k*th+p) for (k,a,p) in coefs)
def normalize(coefs,R0,Atarget):
    # R0 を調整して面積を合わせる
    from scipy.optimize import brentq
    f=lambda R: area_polar(make(coefs,R))-Atarget
    return make(coefs,brentq(f,0.5,3))
rT=make([(2,0.06,0.3),(3,0.04,1.1),(5,0.02,0.2)],1.0); A=area_polar(rT)
def run(amp,W=0.35,nit=5,Ns=256,seed=0):
    rS=normalize([(2,0.06*amp+0.03,0.3),(3,0.04+0.02*amp,1.9),(4,0.03*amp,0.5)],1.0,A)   # Γ*：目標と同じ面積
    th=np.linspace(0,2*np.pi,Ns,endpoint=False); P=np.stack([rS(th)*np.cos(th),rS(th)*np.sin(th)],1)
    out=[]
    for it in range(nit):
        # 像のスプライン（パラメータ t=0..Ns、周期）
        t=np.arange(Ns+1.0); Pc=np.vstack([P,P[:1]])
        sx=CubicSpline(t,Pc[:,0],bc_type='periodic'); sy=CubicSpline(t,Pc[:,1],bc_type='periodic')
        tt=np.linspace(0,Ns,Ns*20+1); sp=np.hypot(sx(tt,1),sy(tt,1)); cs=np.concatenate([[0],cumulative_trapezoid(sp,tt)]); Ltot=cs[-1]
        sfun=lambda tq: np.interp(tq,tt,cs)
        # e_n：Γ* の標本点から法線に沿って目標 Γ までの符号つき距離
        tx,ty=sx(t[:-1],1),sy(t[:-1],1); nl=np.hypot(tx,ty); nx,ny=ty/nl,-tx/nl
        en=np.zeros(Ns)
        for j in range(Ns):
            lam=0.0
            for _ in range(60):
                x=P[j,0]+lam*nx[j]; y=P[j,1]+lam*ny[j]; r=np.hypot(x,y); ang=np.arctan2(y,x)
                f=r-rT(ang); h=1e-7
                x2=P[j,0]+(lam+h)*nx[j]; y2=P[j,1]+(lam+h)*ny[j]; f2=np.hypot(x2,y2)-rT(np.arctan2(y2,x2))
                d=(f2-f)/h; step=f/d; lam-=step
                if abs(step)<1e-14: break
            en[j]=lam
        out.append((np.abs(en).max(),abs(area_poly(P)-A)))
        # E'(s)=e_n−平均
        sj=sfun(t[:-1]); mean=np.sum(en*np.gradient(np.append(sj,Ltot)[:-1]*0+1))*0  # placeholder
        w=np.diff(np.append(sj,Ltot)); mean=np.sum(en*w)/Ltot
        g=en-mean; Es=np.concatenate([[0],np.cumsum(0.5*(g[:-1]+g[1:])*w[:-1])]); 
        Eend=Es[-1]+0.5*(g[-1]+g[0])*w[-1]; Ecl=np.append(Es,Eend); sg=np.append(sj,Ltot); Ecl=Ecl-Eend*sg/Ltot
        Einterp=CubicSpline(np.append(sj,Ltot),Ecl,bc_type='periodic')
        chi=lambda d:(1-(d/W)**2)**3*(np.abs(d)<W)
        def nearest(p):
            k=np.argmin(((Pc[:-1]-p)**2).sum(1)); tq=float(k)
            for _ in range(40):
                dx=sx(tq)-p[0]; dy=sy(tq)-p[1]; f=dx*sx(tq,1)+dy*sy(tq,1)
                df=sx(tq,1)**2+sy(tq,1)**2+dx*sx(tq,2)+dy*sy(tq,2); st=f/df; tq-=st
                if abs(st)<1e-13: break
            return tq
        def psi(p):
            tq=nearest(p); q=np.array([sx(tq),sy(tq)]); tv=np.array([sx(tq,1),sy(tq,1)]); tv/=np.hypot(*tv); nv=np.array([tv[1],-tv[0]])
            d=(p-q) @ nv; s=sfun(tq)%Ltot
            return Einterp(s)*chi(d)
        def vel(p,h=1e-6):
            return np.array([(psi(p+[0,h])-psi(p-[0,h]))/(2*h),-(psi(p+[h,0])-psi(p-[h,0]))/(2*h)])
        Pn=P.copy()
        for j in range(Ns):
            x1=P[j].copy()
            for _ in range(25):
                xn=P[j]+vel((P[j]+x1)/2)
                if np.abs(xn-x1).max()<1e-13: x1=xn;break
                x1=xn
            Pn[j]=x1
        P=Pn
    t=np.arange(Ns+1.0); out.append((None,abs(area_poly(P)-A)))
    return out
def area_poly(P):
    Ns=len(P); t=np.arange(Ns+1.0); Pc=np.vstack([P,P[:1]])
    sx=CubicSpline(t,Pc[:,0],bc_type='periodic'); sy=CubicSpline(t,Pc[:,1],bc_type='periodic')
    tt=np.linspace(0,Ns,Ns*40,endpoint=False); X=sx(tt);Y=sy(tt)
    return 0.5*np.sum(X*np.roll(Y,-1)-np.roll(X,-1)*Y)
print("A（目標）=%.6f"%A)
for amp in (1.0,0.3):
    o=run(amp,nit=4,Ns=192)
    print("初期のずれの大きさ amp=%.1f："%amp," → ".join("max|e_n|=%.1e"%v[0] if v[0] is not None else "（終）" for v in o)," ／面積の変化 最大 %.1e"%max(v[1] for v in o),flush=True)
