from base import *
def psi0(X): return np.sin(X[:,0]+.3)*np.sin(1.7*X[:,1])/1.7+.25*X[:,0]*X[:,1]**2
def gap(c,X,psi,dpsi):   # dpsi=dψ/dσ -> v·nJ (符号: v·nJ dσ = +dψ)
    r=np.append(-(c.dP.T@(c.W*psi)),0.); return r
n=lambda x:np.abs(x).max()
def resp(c,X,ps,vt=None):
    # v·nJ=dψ/dσ。(ア) の右辺=-∮φ'ψ、(イ)=∮v·X'
    r=np.append(-(c.dP.T@(c.W*ps)),0. if vt is None else c.W@vt); z=c.K@r
    zz=np.stack([c.P@z[:c.N],c.P@z[c.N:]],1); return zz,z
old=None
print('A')
for N in(24,48,96,192):
    X=curve(N,'wavy');H=2*np.pi/N;D1,_=ccd(N,H);Xp=D1@X;nn=np.stack([Xp[:,1],-Xp[:,0]],1)/np.hypot(*Xp.T)[:,None]
    def G(Y):
        c=C(N,Y);xq=c.P@Y;x,y=xq.T
        v=np.stack([np.sin(x+.3)*np.cos(1.7*y)+.5*y*x,-(np.cos(x+.3)*np.sin(1.7*y)/1.7+.25*y*y)],1)
        zz,_=resp(c,Y,psi0(xq),(v*c.Xp).sum(1)); return ((v-zz)*c.nJ).sum(1)/c.sp,v
    g0,v=G(X);d=1e-6*H;Y=X.copy();Y[N//5]+=d*nn[N//5];g1,_=G(Y);q=n(g1-g0)/(d/H*n(v));s='' if old is None else ' 傾き %.2f'%np.log2(old/q);old=q
    print(N,'g0 %.1e'%n(g0),'Δg/(δ/H) %.3e'%q,s)
print('B,C')
for N in(24,48,96,192):
    X=curve(N,'wavy');H=2*np.pi/N;c=C(N,X);k=N//5;q=c.q
    def d(q): u=(q-k*H+np.pi)%(2*np.pi)-np.pi;return u/H
    u=d(q);ps=H*np.exp(-(u/1.0)**2); dps=ps*(-2*u)/H     # v·nJ
    zz,_=resp(c,X,ps); g=dps-(zz*c.nJ).sum(1)            # dσ の密度
    zt=(zz*c.Xp).sum(1)/c.sp
    # 原始関数: ψ - ∫K*v·nJ。区間ごとの 8 点則で積み上げ（節点の値）
    cum=np.concatenate([[0],np.cumsum((c.W*(zz*c.nJ).sum(1)).reshape(-1,8).sum(1))]);sg=np.arange(2*N)*H/2
    F=H*np.exp(-d(sg)**2)-cum[:-1]; far=np.abs(d(sg))>N/4; F=F-np.median(F[far]); fq=np.abs(u)>N/4
    print(N,'g 遠/近 %.1e'%(n(g[fq])/n(g)),'F 遠/近 %.1e'%(n(F[far])/n(F)),'接線 遠/近 %.1e'%(n(zt[fq])/n(zt)),'F/(H g) %.2f'%(n(F)/(H*n(g))),'閉じ %.1e'%abs(cum[-1]))
