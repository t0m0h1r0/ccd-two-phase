from a import *
rng=np.random.default_rng(1)
def smooth(q): return np.stack([np.sin(q+.3)+.4*np.cos(3*q),np.cos(2*q)-.3*np.sin(q)],1)
def row(c,K,v):
    N=c.N; e=np.tile([.6,.8],(len(c.q),1)); r=K @ c.mom(e); E=np.concatenate([np.full(N,.6),np.full(N,.8)])
    z=K @ c.mom(v); a,b=c.G(K); D=c.dens(a,b); n=lambda x:np.abs(x).max()
    return n(r-E), abs(c.gA @ z)/(np.abs(c.gA) @ np.abs(z)), abs(c.gL @ z)/(np.abs(c.gL) @ np.abs(z)), n(c.W @ D)/(c.W @ np.hypot(*D.T))
print('0 道具/5 (イ)右辺0：Ke-e, dA, dL, ∮G')
for kind in('circle','wavy'):
  for N in(48,96):
    c=C(N,curve(N,kind)); v=smooth(c.q); print(kind,N,*['%.1e'%x for x in row(c,c.K,v)],'cond %.1e'%np.linalg.cond(c.S),'cond(ずらし無し) %.1e'%np.linalg.cond(C(N,curve(N,kind),0).S) )
    K=c.K.copy();K[:,-1]=0; print('   イ=0',*['%.1e'%x for x in row(c,K,v)])
print('1 K* の応答：節点0の法線の入力。距離ごとの |接線|,|法線|（最大で割る）')
for N in(24,48,96,192):
    X=curve(N,'wavy');c=C(N,X);z=c.K[:,0]; D1,_=ccd(N,c.H);Xp=D1 @ X;l=np.hypot(*Xp.T);t=Xp/l[:,None]
    zt=np.abs(z[:N]*t[:,0]+z[N:]*t[:,1]);zn=np.abs(z[:N]*t[:,1]-z[N:]*t[:,0]);m=max(zn.max(),zt.max())
    f=slice(N//4,3*N//4); print(N,'遠く 接線 %.2e 法線 %.2e'%(zt[f].max()/m,zn[f].max()/m),'法線 d=0,2,4,8:',*['%.1e'%(zn[d]/m) for d in(0,2,4,8)])
print('2 凸 H^4.5 を節点0の法線に。a(σ) の節点の値の替わり')
old=None
for N in(24,48,96,192):
    X=curve(N,'wavy');c=C(N,X);a0,b0=c.G(c.K);D1,_=ccd(N,c.H);Xp=D1 @ X;l=np.hypot(*Xp.T);nn=np.stack([Xp[:,1],-Xp[:,0]],1)/l[:,None]
    Y=X.copy();Y[0]+=c.H**4.5*nn[0];c1=C(N,Y);a1,b1=c1.G(c1.K);d=np.abs(a1-a0)
    far=d[N//4:3*N//4].max(); r=(far,d.max(),abs(b1-b0)); s='' if old is None else ' 傾き '+' '.join('%.2f'%np.log2(p/q) for p,q in zip(old,r)); old=r
    print(N,'遠く %.2e 近く %.2e β %.2e 比 %.2e'%(*r,far/d.max()),s,' d=2..12:',*['%.1e'%(d[k]/d.max()) for k in(2,4,6,8,10,12)])
print('3/4 切り W：両方を切る Ke-e, dA, dL(円は静止), ∮G ／ 力の読みだけ sup|G-Gcut|/sup|G|, ∮Gcut, 仕事の残り')
for kind in('circle','wavy'):
  for N in(48,96,192):
    c=C(N,curve(N,kind));v=smooth(c.q);a,b=c.G(c.K);D=c.dens(a,b);z=c.K @ c.mom(v)
    for W in(4,8,16):
        K=cut(c,W);ac,bc=c.G(K);Dc=c.dens(ac,bc);dW=abs(c.gL @ z-(c.W @ (Dc*v).sum(1)))/(np.abs(c.gL) @ np.abs(z))
        print(kind,N,W,*['%.1e'%x for x in row(c,K,v)],' | %.1e %.1e %.1e'%(np.abs(D-Dc).max()/np.abs(D).max(),np.abs(c.W @ Dc).max()/(c.W @ np.hypot(*Dc.T)),dW))
