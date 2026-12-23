"""研究 #698 の 2（C の独立の確かめ）：整合の次数 p1（曲線の運び、H¹）と p2（表面張力の力）。
（基底は 685_kt_lemma.py と同じ）(K-t)：曲線の速度の 3 組の行（法線のモーメント・接線の平均・等間隔）で決まる K の、接線の伸びの上限。
S＝CCD の節点値の再構成（周期、μ_m＝φ_m と読む）。全ての法線のモーメントのベクトルに対する sup
‖t̂·∂_s Kv − 平均‖ / (H_c ‖∂_s(Kv·n)‖) を一般固有値で測る。A の道具の写しではない（行は B 7979859716 の記述から作った）。"""
import numpy as np
def jets(N):
    I=np.eye(N); Sp=np.roll(I,1,axis=1); Sm=Sp.T
    A=np.block([[7/16*(Sp+Sm)+I, -(Sp-Sm)/16],[9/8*(Sp-Sm), I-(Sp+Sm)/8]])
    X=np.linalg.solve(A,np.vstack([15/16*(Sp-Sm), 3*(Sp-2*I+Sm)])); return I,X[:N],X[N:]
V=np.array([[1,0,0,0,0,0],[0,1,0,0,0,0],[0,0,2,0,0,0],[1,1,1,1,1,1],[0,1,2,3,4,5],[0,0,2,6,12,20]],float); Ci=np.linalg.inv(V)
def basis(N,ng=10):
    """σ∈[0,N) の半区間ごとの Gauss 点。φ, φ', 半ずらしの μ(σ)=φ(σ−½), φ'', 重み"""
    J=jets(N); g,w=np.polynomial.legendre.leggauss(ng)
    t=np.r_[(g+1)/4,(g+1)/4+0.5]; w=np.r_[w,w]/4; m=len(t)
    ev=lambda t,k: np.array([np.prod([j-i for i in range(k)])*t**max(j-k,0) if j>=k else 0*t for j in range(6)]).T @ Ci
    P=np.zeros((N*m,N)); Q=np.zeros((N*m,N)); R=np.zeros((N*m,N)); Ph=np.zeros((N*m,N))
    Ls=[np.array([J[0][c],J[1][c],J[2][c],J[0][(c+1)%N],J[1][(c+1)%N],J[2][(c+1)%N]]) for c in range(N)]
    for c in range(N):
        P[c*m:(c+1)*m]=ev(t,0) @ Ls[c]; Q[c*m:(c+1)*m]=ev(t,1) @ Ls[c]; R[c*m:(c+1)*m]=ev(t,2) @ Ls[c]
        h=m//2
        Ph[c*m:c*m+h]=ev(t[:h]+0.5,0) @ Ls[(c-1)%N]; Ph[c*m+h:(c+1)*m]=ev(t[h:]-0.5,0) @ Ls[c]
    return P,Q,R,Ph,np.tile(w,N)

M=4096; TH=2*np.pi*np.arange(M)/M; K_=np.fft.rfftfreq(M,1/M)
def ev(F,s):   # 周期の点列の Fourier 補間（s∈[0,1)）とその微分
    c=np.fft.rfft(F)/M; c[1:-1]*=2
    E=np.exp(2j*np.pi*np.outer(s,K_[:len(c)]))
    return (E @ c).real, (E @ (2j*np.pi*K_[:len(c)]*c)).real
def equal_arc(x,y,N):
    cx,cy=np.fft.rfft(x),np.fft.rfft(y)
    dx=np.fft.irfft(2j*np.pi*K_*cx,M); dy=np.fft.irfft(2j*np.pi*K_*cy,M); sp=np.hypot(dx,dy)
    c=np.fft.rfft(sp)/M; L=c[0].real; ik=2j*np.pi*K_; A=np.zeros_like(c); A[1:]=c[1:]/ik[1:]
    per=np.fft.irfft(A*M,M); S=lambda s: L*s+ev(per,s)[0]-per[0]
    s=np.arange(N)/N
    for it in range(30):
        s=s-(S(s)-L*np.arange(N)/N)/ev(sp,s)[0]
    return ev(x,s)[0],ev(y,s)[0],s
def vel(x,y,t=0.0): return np.sin(x)*np.cos(y)+0.5*np.sin(2*y+t), -np.cos(x)*np.sin(y)+0.3*np.cos(x-t)
r=1+0.15*np.cos(3*TH)+0.05*np.sin(2*TH); X0=r*np.cos(TH); Y0=r*np.sin(TH)
def adv(x,y,dt):
    k1=vel(x,y,0); k2=vel(x+dt/2*k1[0],y+dt/2*k1[1],dt/2); k3=vel(x+dt/2*k2[0],y+dt/2*k2[1],dt/2); k4=vel(x+dt*k3[0],y+dt*k3[1],dt)
    return x+dt/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]), y+dt/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1])
def run(N):
    P,Q,R,Ph,W=basis(N,8)
    cx,cy,s=equal_arc(X0,Y0,N)
    d=1e-4; cp=equal_arc(*adv(X0,Y0,d),N); cm=equal_arc(*adv(X0,Y0,-d),N)
    dcx=(cp[0]-cm[0])/(2*d); dcy=(cp[1]-cm[1])/(2*d)          # ċ*
    Xx,Xy=Q @ cx,Q @ cy; g=np.hypot(Xx,Xy); tx,ty=Xx/g,Xy/g; nx,ny=ty,-tx
    u,v=vel(P @ cx,P @ cy)
    dM=Ph-np.roll(Ph,-1,axis=1)
    A=np.vstack([np.hstack([(P*(W*g*nx)[:,None]).T @ P,(P*(W*g*ny)[:,None]).T @ P]), np.r_[(W*g*tx) @ P,(W*g*ty) @ P][None,:],
                 np.hstack([(dM*(W*Xx)[:,None]).T @ Q,(dM*(W*Xy)[:,None]).T @ Q])])
    rhs=np.r_[(P*(W*g)[:,None]).T @ (u*nx+v*ny),(W*g) @ (u*tx+v*ty),np.zeros(N)]
    Kc=np.linalg.lstsq(A,rhs,rcond=1e-11)[0]
    ax=Kc[:N]-dcx; ay=Kc[N:]-dcy
    rn=nx*(P @ ax)+ny*(P @ ay)
    D2=(Xx*(R @ cy)-Xy*(R @ cx))/g**3
    drn=(nx*(Q @ ax)+ny*(Q @ ay))/g + D2*(tx*(P @ ax)+ty*(P @ ay))
    ds=W*g
    l2=np.sqrt(ds @ rn**2); h1=np.sqrt(ds @ drn**2)
    # p2：長さの第 1 変分の差（試し w∈S²）。厳密な曲線は同じ媒介変数（等弧長の点）で読む
    sig=(np.arange(len(W))) ; 
    t=np.concatenate([c+np.r_[(np.polynomial.legendre.leggauss(8)[0]+1)/4,(np.polynomial.legendre.leggauss(8)[0]+1)/4+0.5] for c in range(N)])/N
    ex,ey,_=equal_arc(X0,Y0,M); ex1,dex=ev(ex,t); ey1,dey=ev(ey,t)
    eg=np.hypot(dex,dey)
    fx=(Q*(W*(Xx/g - dex/eg))[:,None]).sum(0); fy=(Q*(W*(Xy/g - dey/eg))[:,None]).sum(0)
    Mm=(P*(ds)[:,None]).T @ P
    f2=np.sqrt(fx @ np.linalg.solve(Mm,fx)+fy @ np.linalg.solve(Mm,fy))
    return l2,h1,f2,np.hypot(P @ cx-ex1,P @ cy-ey1).max()
prev=None
for N in (16,24,32,48,64,96):
    l2,h1,f2,pe=run(N)
    line=f"Nc={N}: p1 L2 {l2:.2e} H1 {h1:.2e} | p2 sup|δL'(w)|/||w|| {f2:.2e} | position {pe:.1e}"
    if prev: q=np.log(N/prev[0]); line+="  slopes %.2f %.2f | %.2f"%(np.log(prev[1]/l2)/q,np.log(prev[2]/h1)/q,np.log(prev[3]/f2)/q)
    print(line,flush=True); prev=(N,l2,h1,f2)
