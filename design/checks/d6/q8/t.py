from m import *
def pr(N,r,th):
    g=G(N,r,.437);Z=g.space(th*g.h);y,w=g.pts([Z['off']]);f=np.where(y<g.L,np.sin(2*np.pi*(y-g.L))*1.7,np.sin(2*np.pi*(y-g.L))*np.exp(y-g.L)) 
    f=f+np.where(y<g.L,0,0)
    # 0 と 1 で連続に：周期の端は一次式で合わせる
    a0=np.sin(-2*np.pi*g.L)*1.7;a1=np.sin(2*np.pi*(1-g.L))*np.exp(1-g.L);f=f+np.where(y>g.L,(y-g.L)/(1-g.L)*(a0-a1),0)
    rho=np.where(y>g.L,r,1.);V=Z['f'](y);e=f-V @ (V.T @ (w*rho*f));return np.sqrt((w*rho*e*e).sum())
for r in(10,1000):
    for th in(.1,.5,.9):
        e=np.array([pr(N,r,th) for N in(32,64,128)]);print('T1',r,th,e,np.log2(e[:-1]/e[1:]).round(2))
g=G(16,10,.437);tau=g.h**2
for k,th in(('A',.3),('B',.3),('C',0)):
    O,sw=ops(g,k,th,tau);print('T2',k,max(np.linalg.norm(o[0],2) for o in O)-1,'替わり',sw,'次元',sorted({o[0].shape for o in O}))
# 1 周期後の空間が同じ集合か
a=g.space(.3*g.h*0+.3*tau);b=g.space(.3*tau+g.h);c=g.cross(a,b);print('T6 1 周期後の空間の一致',np.abs(c @ c.T-np.eye(len(c))).max(),'座標が同じか',np.abs(c-np.eye(len(c))).max())
