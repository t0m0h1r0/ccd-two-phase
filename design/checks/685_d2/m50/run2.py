from a import *
def vel(c):
    x,y=(c.P @ c.X).T
    return np.stack([np.sin(x+.3)*np.cos(1.7*y)+.5*y*x, -(np.cos(x+.3)*np.sin(1.7*y)/1.7+.25*y*y)],1)
# ψ_y=u, -ψ_x=v を満たす組：ψ=sin(x+.3)sin(1.7y)/1.7+.25xy² → u=ψ_y, v=-ψ_x
def flux0(c,v): # 求積の残りも除く（紙の −∮φ'ψ と同じ物）
    x,y=(c.P @ c.X).T; psi=np.sin(x+.3)*np.sin(1.7*y)/1.7+.25*x*y*y
    return np.append(-(c.dP.T @ (c.W*psi)),c.W @ (v*c.Xp).sum(1))
def mk(N,X,**k): c=C(N,X,**k); c.X=X; return c
n=lambda x:np.abs(x).max()
def rows(c,K,r):
    N=c.N; e=np.tile([.6,.8],(len(c.q),1)); E=np.repeat([.6,.8],N); z=K @ r; a,b=c.G(K); D=c.dens(a,b)
    return n(K @ c.mom(e)-E), abs(c.gA @ z)/(np.abs(c.gA) @ np.abs(z)), abs(c.gL @ z)/(np.abs(c.gL) @ np.abs(z)), n(c.W @ D)/(c.W @ np.hypot(*D.T))
print('6 道具：Ke-e, dA, dL, ∮G, 積率の差(流れ関数/直)')
for kind in('circle','wavy'):
  for N in(48,96,192):
    c=mk(N,curve(N,kind));v=vel(c);r=flux0(c,v);print(kind,N,*['%.1e'%x for x in rows(c,c.K,r)],'%.1e'%n(r-c.mom(v)))
    K=c.K.copy();K[:,-1]=0;print('   イ=0',*['%.1e'%x for x in rows(c,K,r)])
print('7 割線')
old=None
for N in(24,48,96,192):
    X=curve(N,'wavy');H=2*np.pi/N;tau=H*H/2;D1,_=ccd(N,H);Xp=D1 @ X;nn=np.stack([Xp[:,1],-Xp[:,0]],1)/np.hypot(*Xp.T)[:,None]
    V=(1+np.cos(2*H*np.arange(N)))[:,None]
    def sec(b):
        X0=X-tau/2*V*nn;X1=X+tau/2*V*nn;X1[0]+=b*nn[0];c=mk(N,(X0+X1)/2)
        A,B=c.dP @ X0,c.dP @ X1;t=(A+B)/(np.hypot(*A.T)+np.hypot(*B.T))[:,None]
        c.gL=np.concatenate([c.dP.T @ (c.W*t[:,k]) for k in(0,1)]);return c,c.G(c.K)
    c,(a0,b0)=sec(0);c,(a1,b1)=sec(H**4.5);d=np.abs(a1-a0);r=(d[N//4:3*N//4].max(),d.max(),abs(b0),abs(b1-b0),d[N//2])
    print(N,'遠く %.2e 近く %.2e β %.2e dβ %.2e 反対の点 %.2e'%r,'比 %.1e'%(r[0]/r[1]),'' if old is None else ' 傾き '+' '.join('%.2f'%np.log2(p/q) for p,q in zip(old,r)));old=r
print('8 切り W：両方 Ke-e, dA, dL, ∮G | 読みだけ sup差, ∮Gcut, 仕事の残り')
for kind in('circle','wavy'):
  for N in(48,96,192):
    c=mk(N,curve(N,kind));v=vel(c);r=flux0(c,v);z=c.K @ r;a,b=c.G(c.K);D=c.dens(a,b)
    for W in(8,16,32,48):
        if W>=N//2: continue
        K=cut(c,W);ac,bc=c.G(K);Dc=c.dens(ac,bc);s=np.abs(c.gL) @ np.abs(z)
        print(kind,N,W,*['%.1e'%x for x in rows(c,K,r)],'| %.1e %.1e %.1e'%(n(D-Dc)/n(D),n(c.W @ Dc)/(c.W @ np.hypot(*Dc.T)),abs(c.gL @ z-ac @ r[:-1])/s))
