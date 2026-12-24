import sys,math,time,numpy as np, tie_box as T
def tie(r):
    th=np.unique(np.r_[np.geomspace(2.2e-3,.78,24),np.linspace(.02,.7853,24)]); o=[]
    for t in th:
        v=T.box((t,5e-5,r,2e-3,5e-4))[1]; o.append((math.sqrt(v[1]*v[2]),t) if v else (9,t))
    return max(o)
# 45 deg
LAY=9; nd,wt=np.polynomial.legendre.leggauss(24); E0=T.LG[1]; E1=T.LG[2]
lag=lambda t:[math.prod((t-m)/(k-m) for m in range(6) if m!=k) for k in range(6)]
E0,E1=lag(6),lag(7); R2=2**.5; Z=[];W=[];M=[]
for j in range(-5,1):
    z=j+(nd+1)/2; B=np.zeros((24,LAY,2))
    for s in range(-9,2):
        u=[T.phi(z-2-s,d) for d in(0,1)]; v=[T.phi(-2-z,d) for d in(0,1)]
        f,g=u[0]*v[0],(u[1]*v[0]+u[0]*v[1])/R2
        for o,c in ([(-s-1,1.)] if s<0 else [(5-k,(E0,E1)[s][k]) for k in range(6)]): B[:,o,0]+=c*f; B[:,o,1]+=c*g
    Z.append(R2*z);W.append(wt/2);M.append(B)
Z=np.concatenate(Z);W=np.concatenate(W);M=np.concatenate(M)
C=lambda K:2**.25*np.einsum('q,q,qoi->oi',W,np.exp(1j*K*Z),M)
xg=np.concatenate([a+(nd+1)/2 for a in range(-3,3)]);wg=np.tile(wt/2,6);pg=T.phi(xg,0)
g=lambda t:(wg*pg*np.cos(t*xg)).sum()
def quint(lo,at,vals):
    r={}
    for k,e in enumerate(lag(at-lo)):
        for q,c in vals(lo+k).items(): r[q]=r.get(q,0)+e*c
    return r
def sub(a,b):
    r=dict(a)
    for q,c in b.items(): r[q]=r.get(q,0)-c
    return r
row=lambda y,top,at:quint(top-5,at,lambda x:{(x,y):1.})
g1=sub(quint(-5,1,lambda y:row(0,-1,0) if y==0 else {(0,y):1.}),row(1,-2,0)); g2=sub(quint(-6,1,lambda y:row(-1,0,1) if y==-1 else {(1,y):1.}),row(1,-2,1))
def sym(om):
    S=np.zeros((LAY,2),complex)
    for i,G in enumerate((g1,g2)):
        for (a,b),v in G.items():
            if abs(v)>1e-9: S[-(a+b)-1,i]+=v*np.exp(-1j*om*b)
    return S
def corner(r,nt=400):
    s0=9;rho=0
    for t in (np.arange(nt)+.5)*math.pi/nt:
        J=np.arange(-6,7);tt=t+2*math.pi*J;gg=np.array([g(x) for x in tt]);p=1j*tt*gg*np.exp(-.5j*tt);p/=np.linalg.norm(p);q=gg/np.linalg.norm(gg)
        N=np.zeros((2,2),complex);P=N.copy()
        for x,a,b in zip(tt,p,q):
            c=C(x/r)*np.array([a,b]);N+=c.conj().T @ c; Q,_=np.linalg.qr(sym(R2*x/r)); d=Q.conj().T @ c;P+=d.conj().T @ d
        s0=min(s0,np.linalg.eigvalsh(N)[0]**.5); L=np.linalg.inv(np.linalg.cholesky(N)); rho=max(rho,np.linalg.eigvalsh(L @ P @ L.conj().T)[1])
    return s0,rho
print('layers of g',max(-(a+b) for G in(g1,g2) for (a,b),v in G.items() if abs(v)>1e-9),flush=True)
for r in map(float,sys.argv[1:]):
    t0=time.time();c=corner(r);print('r',r,'45deg s0 %.4f rho %.4f'%c,end=' ',flush=True);m=tie(r);print('| tie %.4f at theta %.4f  %.0fs'%(*m,time.time()-t0),flush=True)
