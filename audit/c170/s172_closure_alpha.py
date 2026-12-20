# P0-1：段 2 の閉じ方の直し。(α) 全ての階の跳びを物性だけの比で閉じる：u^(m)₊=r_m u^(m)₋（r₁=μ⁻/μ⁺・r₂=ρ⁺μ⁻/(ρ⁻μ⁺)・r₃=r₂r₁・r₄=r₂²・r₅=r₂²r₁）・片側の微分は L_m（plain CCD の jets＋五次エルミート）・質量は diag ρ のまま（U̇ を陰に解かない）。
# (β) は mmax=2（Ĵ₁,Ĵ₂：片側の方程式で U̇ が消える形＝J₂=(r₂−1)u″₋）。mmax=3,5 が (α)。方式：CCD（ライブラリの内部の 2 行・係数そのまま・補正は右辺の C_Γ だけ）。
# 閉じ：J=(I+D T)⁻¹ D ℓ̂ u（J_m=h^m[u^(m)]・D=diag(r_m−1)・T_{m'm}=L̂_{m'}g_m・ℓ̂_m=L̂_m の全体への写像）。
import numpy as np, sys
sys.path.insert(0,'.')
from math import factorial
from s165_known_jump import C_direct_window
from s168_stage2_diffusion import build_AB
def bernpoly(n,x):
    # Bernoulli 多項式 B_n(x)（n≤6）
    from math import comb
    B=[1,-0.5,1/6,0,-1/30,0,1/42]
    return sum(comb(n,k)*B[k]*x**(n-k) for k in range(n+1))
def herm_coef(u0,d0,e0,u1,d1,e1):
    c0,c1,c2=u0,d0,e0/2; L=1.0
    A=np.array([[1,1,1],[3,4,5],[6,12,20.]]); b=np.array([u1-(c0+c1+c2),d1-(c1+2*c2),e1-2*c2])
    c3,c4,c5=np.linalg.solve(A,b); return np.array([c0,c1,c2,c3,c4,c5])
def deriv_at(c,t,m):
    return sum(c[k]*factorial(k)/factorial(k-m)*t**(k-m) for k in range(m,6))
def window_jets(g,z1x,z2x,M):
    n=len(g); nin=n-2; A=np.zeros((2*nin,2*nin)); rhs=np.zeros(2*nin)
    for j in range(1,n-1):
        for w in (1,2):
            r=2*(j-1)+w-1
            for p,jj in enumerate((j-1,j,j+1)):
                cu=(15/16,0,-15/16)[p] if w==1 else (-3,6,-3)[p]
                a1=(7/16,1,7/16)[p] if w==1 else (-9/8,0,9/8)[p]
                a2=(1/16,0,-1/16)[p] if w==1 else (-1/8,1,-1/8)[p]
                rhs[r]-=cu*g[jj]
                if 1<=jj<=n-2: A[r,2*(jj-1)]+=a1; A[r,2*(jj-1)+1]+=a2
                else: rhs[r]-=a1*z1x[jj]+a2*z2x[jj]
    z=np.linalg.solve(A,rhs); Z1=z1x.copy(); Z2=z2x.copy(); Z1[1:-1]=z[0::2]; Z2[1:-1]=z[1::2]; return Z1,Z2
def Tmat(alpha,mmax,M=40):
    js=np.arange(-M,M+1).astype(float); T=np.zeros((mmax+1,mmax)); i0=M
    for m in range(1,mmax+1):
        d=js-alpha; H=(d>=0).astype(float)
        g=H*d**m/factorial(m); z1=H*d**(m-1)/factorial(m-1); z2=H*(d**(m-2)/factorial(m-2) if m>=2 else 0*d)
        Z1,Z2=window_jets(g,z1,z2,M); c=herm_coef(g[i0],Z1[i0],Z2[i0],g[i0+1],Z1[i0+1],Z2[i0+1])
        for mp in range(0,mmax+1): T[mp,m-1]=deriv_at(c,alpha,mp)
    return T
_cache={}
LAST_CONTRIB=[]
def Tcached(alpha,mmax):
    key=(round(alpha,12),mmax)
    if key not in _cache: _cache[key]=Tmat(alpha,mmax)
    return _cache[key]
def ratios(rm,mm,rp,mp,mmax):
    r1=mm/mp; r2=rp*mm/(rm*mp); out=[]
    for m in range(1,mmax+1):
        n=m//2; out.append(r2**n*(r1 if m%2==1 else 1.0))
    return np.array(out)
_cacheL={}
def TleftCached(alpha,mmax):
    key=(round(alpha,12),mmax)
    if key not in _cacheL:
        from s183_closure_orient import Tleft
        _cacheL[key]=Tleft(alpha,mmax)
    return _cacheL[key]
def operators_alpha(N,k1,th1,k2,th2,rB,mB,mmax,cleanconst=False,orient='A'):
    h=1/N; A,B=build_AB(N); Ainv=np.linalg.inv(A); Z=-np.dot(Ainv,B); S2=Z[1::2]; z1m=Z[0::2]
    xs=np.arange(N)*h; s1=(k1+th1)*h; s2=(k2+th2)*h
    heavy=(xs>=s1-1e-15)&(xs<s2-1e-15); rho=np.where(heavy,rB,1.0); mu=np.where(heavy,mB,1.0)
    ifs=[(k1,th1,1.0,mB,1.0,rB),(k2,th2,mB,1.0,rB,1.0)]   # (k,θ,μ⁻,μ⁺,ρ⁻,ρ⁺)
    LAST_CONTRIB.clear()
    K=np.dot(np.diag(mu/h**2),S2); extra=np.zeros((N,N)); massvec=np.zeros(N)
    for (kk,th,mm,mp,rm,rp) in ifs:
        # ℓ̂_m（h=1 の単位）：plain の jets（z¹=h u′→h=1 で z1）から節点 kk,kk+1 のエルミート
        ell=np.zeros((mmax+1,N))
        for q in range(N):
            e=np.zeros(N); e[q]=1; zz1=np.dot(z1m,e); zz2=np.dot(S2,e)
            c=herm_coef(e[kk%N],zz1[kk%N],zz2[kk%N],e[(kk+1)%N],zz1[(kk+1)%N],zz2[(kk+1)%N])
            for m in range(0,mmax+1): ell[m,q]=deriv_at(c,th,m)
        if cleanconst:
            for m in range(1,mmax+1): ell[m]=ell[m]-ell[m].sum()/N      # 定数に対する m 階微分＝0 を丸めまで厳密に
        Tf=Tcached(th,mmax); T=Tf[1:]; rr=ratios(rm,mm,rp,mp,mmax); D=np.diag(rr-1.0)
        useB=False
        if orient=='B': useB=True
        elif orient=='auto':
            TLf=TleftCached(th,mmax); Dp=np.diag(1.0-1.0/rr)
            sA=np.linalg.svd(np.eye(mmax)+np.dot(D,T),compute_uv=False).min(); sB=np.linalg.svd(np.eye(mmax)-np.dot(Dp,TLf[1:]),compute_uv=False).min()
            useB=sB>sA
        if not useB:
            Jop=np.linalg.solve(np.eye(mmax)+np.dot(D,T),np.dot(D,ell[1:]))   # Ĵ=Jop u
            nu=ell-np.dot(Tf,Jop)      # ν̂_m u = h^m u₋^(m)(s)（左の滑らかな延長 v の m 階微分・m=0 は値）
        else:
            TLf=TleftCached(th,mmax); Dp=np.diag(1.0-1.0/rr)         # 反対側（右）の延長 v_R で閉じる：J_m=(1−1/r_m)v_R^(m)(s)・v_R=u+ΣJ g̃
            Jop=np.linalg.solve(np.eye(mmax)-np.dot(Dp,TLf[1:]),np.dot(Dp,ell[1:]))
            vR=ell+np.dot(TLf,Jop)      # h^m v_R^(m)(s)（m=0 は値）
            nu=vR.copy(); nu[1:]=vR[1:]/rr[:,None]       # u₋^(m)=u₊^(m)/r_m=v_R^(m)/r_m
        rfull=np.concatenate([[1.0],rr])
        for m in range(0,mmax+1):
            em=bernpoly(m+1,1-th)/factorial(m+1)
            massvec+=em*(rp*rfull[m]-rm)*nu[m]
            LAST_CONTRIB.append((m,em*(rp*rfull[m]-rm)*nu[m],em*(rp*rfull[m]-rm)*ell[m],em*(rp-rm)*nu[m]))
        for m in range(1,mmax+1):
            Jh=np.zeros(6); Jh[m]=1; js,R1,R2=C_direct_window(N,kk,th,Jh); c=np.zeros(2*N)
            for i,j in enumerate(js):
                if 1<=i<=6: c[2*(j%N)]+=R1[i]; c[2*(j%N)+1]+=R2[i]
            a=np.dot(Ainv,c)[1::2]
            extra+=np.outer(a,Jop[m-1])
    K=K+np.dot(np.diag(mu/h**2),extra)
    return rho,K,mu,rho+massvec
if __name__=='__main__':
    sys.path.insert(0,'.')
    from s171_layered_eig import exact
    r2_,m2_=2.0,3.0
    # 既知の答え 1：界面なし（ρ=μ=1）は −(2π)²
    rho,K,mu,_=operators_alpha(32,8,0.4,24,0.6,1.0,1.0,3); ev=np.linalg.eigvals(K/rho[:,None])
    print("界面なし（mmax=3）：最小の |λ|=%.4f（−(2π)²=−39.4784）・max Re=%.1e"%(np.sort(np.abs(ev))[1],ev.real.max()))
    for mmax in (2,3,5):
        print("mmax=%d：(ρ_B,μ_B)=(2,3) の Floquet との差（ν₁,ν₂,ν₃,ν₄）"%mmax)
        for N in (32,64,128):
            h=1/N;k1=N//4;k2=3*N//4;th1,th2=0.3,0.6; l2=(k2+th2-k1-th1)*h; l1=1-l2
            ex=np.array(exact(l1,l2,1.0,1.0,r2_,m2_)); rho,K,mu,_=operators_alpha(N,k1,th1,k2,th2,r2_,m2_,mmax)
            ev=np.linalg.eigvals(K/rho[:,None]); nu=np.sort(-ev.real[ev.real<-1e-6])[:4]
            print("   N=%d：%s"%(N,np.array2string(nu-ex,precision=2)))
