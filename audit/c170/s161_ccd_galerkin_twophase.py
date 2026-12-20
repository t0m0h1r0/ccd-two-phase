# 順 2：P4 の挿入（CCD の従属の変数・挿入点とその両隣の 3 点だけ P4 に厳密）を、ガレルキン（試験＝試行）・二相（密度比 r）で：1 回の通過の注入 b・質量・運動量・エネルギー
# 構成：点＝N 節点＋2 つの界面の点（X1：重い相が前〔右〕・X2：後ろ）・u の点の値が自由度・(u,u′,u″)=Ψu（Ψ=(I;Z1/h;Z2/h²)・Z は CCD の行：一様＝ライブラリ・挿入点とその両隣＝P4 の最小ノルム）
# 再構築＝エルミート 5 次（C²）・質量 M=ΨᵀGΨ・輸送 C=ΨᵀG1Ψ・動く点の項 N=∫ρψ_k ψ̇_j（Ψ の位置の微分は動く点を ±δ ずらした中心差分）・M u̇ = −(N+UC)u
# 通過：枠は位置の順のまま・値は M の内積での直交射影（新しい構造の空間へ）：運動量は厳密・エネルギーは非増加
import numpy as np, sys, io, contextlib, math
sys.path.insert(0,'.')
from numpy.polynomial.legendre import leggauss
with contextlib.redirect_stdout(io.StringIO()):
    import s157_t1_lower_order as T
    import s155_t3_compat as T3
U=1.0
f=lambda x:1+0.5*np.sin(2*np.pi*x)+0.25*np.cos(4*np.pi*x)
G8,W8=leggauss(8)
_C1=T3.hermite5(1.0)
_DEG=np.array([0,1,2,0,1,2])
def hermite5s(L):
    # 尺度つき：Cf[k,i]=C1[k,i] L^{d_i−k}（L→0 でも安定）
    k=np.arange(6)[:,None]; return _C1*(L**(_DEG[None,:]-k))
def Zmat_pts(xs,ins,h,q=4):
    M=len(xs); A=np.zeros((2*M,2*M)); B=np.zeros((2*M,M)); near=set()
    for i in ins: near|={i,(i-1)%M,(i+1)%M}
    for j in range(M):
        jm,jp=(j-1)%M,(j+1)%M
        if j in near:
            xm,x0,xp=xs[jm],xs[j],xs[jp]
            if j==0: xm-=1.0
            if j==M-1: xp+=1.0
            for which in (1,2):
                c=T.row_family_q(xm,x0,xp,which,h,q); r=2*j+(which-1)
                for p,jj in enumerate((jm,j,jp)):
                    B[r,jj]+=c[p]; A[r,2*jj]+=c[3+p]; A[r,2*jj+1]+=c[6+p]
        else:
            r1=2*j; r2=2*j+1
            A[r1,2*j]+=1; A[r1,2*jm]+=7/16; A[r1,2*jp]+=7/16; A[r1,2*jm+1]+=1/16; A[r1,2*jp+1]-=1/16; B[r1,jp]-=15/16; B[r1,jm]+=15/16
            A[r2,2*j+1]+=1; A[r2,2*jm+1]+=-1/8; A[r2,2*jp+1]+=-1/8; A[r2,2*jm]+=-9/8; A[r2,2*jp]-=-9/8; B[r2,jm]-=3; B[r2,jp]-=3; B[r2,j]+=6
    return -np.linalg.solve(A,B)
def Psi_of(xs,ins,h):
    Z=Zmat_pts(xs,ins,h); M=len(xs); P=np.zeros((3*M,M)); P[0::3]=np.eye(M); P[1::3]=Z[0::2]/h; P[2::3]=Z[1::2]/h**2; return P
class Geo:
    def __init__(self,N,r,X0,theta_gap=None):
        self.N=N; self.h=1.0/N; self.r=r; self.X0=np.array(X0,float)   # 2 つの界面の位置（t=0）
    def build(self,t,shift=0.0):
        h=self.h; N=self.N
        X=self.X0+U*(t+shift)
        pts=[(j*h,0.0,('n',j)) for j in range(N)]+[(X[0]%1.0,U,('i',0)),(X[1]%1.0,U,('i',1))]
        pts.sort(key=lambda p:p[0]); xs=np.array([p[0] for p in pts]); ids=[p[2] for p in pts]; v=np.array([p[1] for p in pts])
        ins=[i for i,p in enumerate(ids) if p[0]=='i']
        M=len(xs); rho=np.ones(M)
        p1=ids.index(('i',0)); p2=ids.index(('i',1)); e=p1
        while e!=p2: rho[e]=self.r; e=(e+1)%M          # X1 から X2 までの要素が重い相
        return xs,ids,v,ins,rho
def basis_at(xs,e,xq,Psi_cols=None):
    """要素 e（点 e と e+1）の上の点 xq（物理の座標）での、エルミート 5 次の基底 Φ(6)・その x 微分"""
    M=len(xs); a=xs[e]; b=xs[(e+1)%M]; L=(b-a)%1.0
    Cf=hermite5s(L); s=(xq-a)%1.0 if True else xq-a
    P=np.array([s**k for k in range(6)]).T; dP=np.array([k*s**(k-1) if k>=1 else 0*s for k in range(6)]).T
    return np.dot(P,Cf),np.dot(dP,Cf),L
def assemble(xs,ids,v,ins,rho,h):
    M=len(xs); Psi=Psi_of(xs,ins,h)
    G=np.zeros((3*M,3*M)); G1=np.zeros((3*M,3*M))
    for e in range(M):
        jj=(e+1)%M; L=(xs[jj]-xs[e])%1.0
        Cf=hermite5s(L); x=(G8+1)/2*L; w=W8*L/2
        Pm=np.array([x**k for k in range(6)]).T; dPm=np.array([k*x**(k-1) if k>=1 else 0*x for k in range(6)]).T
        Phi=np.dot(Pm,Cf); dPhi=np.dot(dPm,Cf)
        g=rho[e]*np.einsum('q,qi,qj->ij',w,Phi,Phi); g1=rho[e]*np.einsum('q,qi,qj->ij',w,Phi,dPhi)
        idx=[3*e,3*e+1,3*e+2,3*jj,3*jj+1,3*jj+2]; G[np.ix_(idx,idx)]+=g; G1[np.ix_(idx,idx)]+=g1
    return Psi,G,G1
def Nmat(geo,t,xs,ids,v,ins,rho,Psi,h,delta=1e-8):
    """N_kj=∫ρψ_k ψ̇_j：動く点を ±δh だけずらした構造での ψ_j を、固定の物理の点で差分"""
    M=len(xs); Nm=np.zeros((M,M))
    xp,idp,vp,insp,rp=geo.build(t,+delta*h); xm,idm,vm,insm,rm=geo.build(t,-delta*h)
    Pp=Psi_of(xp,insp,h); Pm_=Psi_of(xm,insm,h)
    for e in range(M):
        jj=(e+1)%M; L=(xs[jj]-xs[e])%1.0; x=(G8+1)/2*L; w=W8*L/2; xphys=xs[e]+x
        def psi_vals(xs2,Psi2,e2):
            Cf=hermite5s((xs2[(e2+1)%M]-xs2[e2])%1.0); s=xphys-xs2[e2]
            Pq=np.array([s**k for k in range(6)]).T; Phi=np.dot(Pq,Cf)       # q×6
            idx=[3*e2,3*e2+1,3*e2+2,3*((e2+1)%M),3*((e2+1)%M)+1,3*((e2+1)%M)+2]
            return np.dot(Phi,Psi2[idx,:])                                   # q×M
        dpsi=(psi_vals(xp,Pp,e)-psi_vals(xm,Pm_,e))/(2*delta*h)               # ∂_t ψ_j / U（動く点の速さ U で ψ が動く：時間微分＝U×位置の微分）
        Cf=hermite5s(L); Pq=np.array([x**k for k in range(6)]).T; Phi=np.dot(Pq,Cf)
        idx=[3*e,3*e+1,3*e+2,3*jj,3*jj+1,3*jj+2]; psi=np.dot(Phi,Psi[idx,:])
        Nm+=rho[e]*np.einsum('q,qk,qj->kj',w,psi,dpsi)
    return Nm
def system(geo,t):
    h=geo.h; xs,ids,v,ins,rho=geo.build(t)
    Psi,G,G1=assemble(xs,ids,v,ins,rho,h)
    Mm=np.dot(Psi.T,np.dot(G,Psi)); C=np.dot(Psi.T,np.dot(G1,Psi)); Nm=Nmat(geo,t,xs,ids,v,ins,rho,Psi,h)
    return Mm,C,Nm,xs,ids,Psi,rho

def hermite_eval(xs,e,Psi,xq):
    """要素 e の上の点 xq（物理）での (u_h, ψ_k 全部)：返す：Phi(q×6)・idx"""
    M=len(xs); a=xs[e]; L=(xs[(e+1)%M]-a)%1.0; Cf=hermite5s(L); s=xq-a
    Pq=np.array([s**k for k in range(6)]).T; Phi=np.dot(Pq,Cf)
    idx=[3*e,3*e+1,3*e+2,3*((e+1)%M),3*((e+1)%M)+1,3*((e+1)%M)+2]; return Phi,idx
def crossing_map(geo,tc,u):
    h=geo.h; eps=1e-5*h
    sb=system_nonN(geo,tc-eps); sa=system_nonN(geo,tc+eps)
    xs_b,Psi_b,Mb=sb['xs'],sb['Psi'],sb['M']; xs_a,Psi_a,Ma,rho_a=sa['xs'],sa['Psi'],sa['M'],sa['rho']
    wb=np.dot(Psi_b,u); M=len(xs_a); rhs=np.zeros(M)
    for e in range(M):
        jj=(e+1)%M; L=(xs_a[jj]-xs_a[e])%1.0; x=(G8+1)/2*L; w=W8*L/2; xphys=xs_a[e]+x
        Phi_a,idx_a=hermite_eval(xs_a,e,Psi_a,xphys); psi_a=np.dot(Phi_a,Psi_a[idx_a,:])         # q×M
        # 前の構造での u_h(x)
        uh=np.zeros(len(x))
        for qi,xq in enumerate(xphys):
            eb=(np.searchsorted(xs_b,xq%1.0,side='right')-1)%len(xs_b)
            Phi_b,idx_b=hermite_eval(xs_b,eb,Psi_b,np.array([xq if xq>=xs_b[eb] else xq+1.0 if False else xq]))
            uh[qi]=np.dot(Phi_b[0],wb[idx_b])
        rhs+=rho_a[e]*np.einsum('q,qk,q->k',w,psi_a,uh)
    unew=np.linalg.solve(Ma,rhs)
    one=np.ones(M)
    return unew,dict(dP=np.dot(np.dot(one,Ma),unew)-np.dot(np.dot(one,Mb),u),dE=0.5*np.dot(unew,np.dot(Ma,unew))-0.5*np.dot(u,np.dot(Mb,u)),dumax=np.abs(unew-u).max())
def system_nonN(geo,t):
    h=geo.h; xs,ids,v,ins,rho=geo.build(t); Psi,G,G1=assemble(xs,ids,v,ins,rho,h)
    return dict(xs=xs,ids=ids,Psi=Psi,M=np.dot(Psi.T,np.dot(G,Psi)),rho=rho)
def run_window(N,r,theta0=0.5,after=0.3,verbose=False):
    h=1.0/N; k=N//4; k2=(3*N)//4
    X0=[k*h+theta0*h, k2*h+0.1*h]; geo=Geo(N,r,X0)
    tc=((k+1)*h-X0[0])/U; T_end=tc+after*h/U
    xs,ids,v,ins,rho=geo.build(0.0); u=f(xs)
    # 初めの値：節点は f(x)・界面の点は f(X0)（点の位置の値）
    Mm,C,Nm,xs0,ids0,Psi0,rho0=system(geo,0.0); one=np.ones(len(u))
    rec=dict(mass=np.dot(np.dot(one,Mm),one),P0=np.dot(np.dot(one,Mm),u),E0=0.5*np.dot(u,np.dot(Mm,u)))
    side=[-1]; t=0.0
    def rhs(tt,uu):
        if abs(tt-tc)<1e-12: tt=tc+side[0]*1e-5*h
        Mm,C,Nm,_,_,_,_=system(geo,tt); return -np.linalg.solve(Mm,np.dot(Nm+U*C,uu)),Mm,Nm,C
    def stepto(tend,u,t):
        while t<tend-1e-15:
            f0,Mm,Nm,C=rhs(t,u); sp=np.abs(np.linalg.eigvals(np.linalg.solve(Mm,Nm+U*C))).max()
            d=min(0.05*h,1.5/max(sp,1e-9),tend-t)
            k1=f0;k2=rhs(t+d/2,u+d/2*k1)[0];k3=rhs(t+d/2,u+d/2*k2)[0];k4=rhs(t+d,u+d*k3)[0]; u=u+d/6*(k1+2*k2+2*k3+k4); t+=d
        return u,t
    u,t=stepto(tc,u,t)
    Mb=system_nonN(geo,tc-1e-5*h)['M']; Pb=np.dot(np.dot(one,Mb),u); Eb=0.5*np.dot(u,np.dot(Mb,u))
    u,cx=crossing_map(geo,tc,u); side[0]=+1
    u,t=stepto(T_end,u,t)
    Mf=system_nonN(geo,T_end)['M']; xs,ids,v,ins,rho=geo.build(T_end)
    ex=np.array([f(x-U*T_end) if ids[i][0]=='n' else f(X0[ids[i][1]]) for i,x in enumerate(xs)])
    b=np.abs(u-ex).max()
    out=dict(b=b,dP_cross=cx['dP'],dE_cross=cx['dE'],P_rel=(np.dot(np.dot(one,Mf),u)-rec['P0'])/abs(rec['P0']),E_rel=(0.5*np.dot(u,np.dot(Mf,u))-rec['E0'])/rec['E0'],mass_rel=(np.dot(np.dot(one,Mf),one)-rec['mass'])/rec['mass'],Pcross_rel=cx['dP']/abs(rec['P0']),Ecross_rel=cx['dE']/rec['E0'],du=cx['dumax'])
    return out
if __name__=='__main__':
    N=int(sys.argv[1]); r=float(sys.argv[2])
    o=run_window(N,r); print("N=%d r=%g："%(N,r)+" ".join("%s=%.3e"%(k,v) for k,v in o.items()),flush=True)
