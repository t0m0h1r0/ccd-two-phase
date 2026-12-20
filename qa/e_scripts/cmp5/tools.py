from cmp5 import *
ok=True
def row(n,c,d):
    global ok; ok&=bool(c); print(("PASS " if c else "FAIL ")+n+" : "+d,flush=True)
N=64; cs=Case(N); ops=ring_ops(N)
# K3 J1 formula
J=cs.J1face(); al=0.25
for k,(mu_l,mu_r) in ((0,(MU_B,MU_A)),(N//2,(MU_A,MU_B))):
    ref=cs.h**2*al*(1-al)*(1/mu_r-1/mu_l)/2
    row("K3 J1 face %d = h^2 a(1-a)(1/mu_R-1/mu_L)/2"%k,abs(J[k]-ref)<=1e-12*abs(ref),"J1=%.6e ref=%.6e"%(J[k],ref))
row("K3b J1=0 on faces without interface",np.abs(np.delete(J,[0,N//2])).max()<=1e-15*cs.h**2*10,"max=%.1e"%np.abs(np.delete(J,[0,N//2])).max())
# K2 K_Gamma properties
K0=cs.K0(); WG=WGamma(cs,ops); KG=K0+K0 @ WG @ K0
ev=np.linalg.eigvalsh((KG+KG.T)/2); row("K2a K_G sym PSD",ev.min()>=-1e-12*ev.max(),"min/max=%.1e"%(ev.min()/ev.max()))
row("K2b K_G 1 = 0",np.abs(KG @ np.ones(N)).max()<=1e-10,"%.1e"%np.abs(KG @ np.ones(N)).max())
# generalized eigenvalues lambda(K_G,K0) on complement of constants
w,V=np.linalg.eigh(K0); keep=w>1e-9*w.max(); T=V[:,keep]/np.sqrt(w[keep]); lam=np.linalg.eigvalsh(T.T @ KG @ T)
row("K2c lambda(K_G,K0) in [1,12/5]",lam.min()>=1-1e-9 and lam.max()<=2.4+1e-9,"[%.4f,%.4f] (C reported [1.0002,2.395] for alpha=.25 N=64 ratio 1000? ours ratio 1000)"%(lam.min(),lam.max()))
# W range
Wv=np.linalg.eigvalsh(ops['W']); row("K2d W eig in [1/12,7/20]",Wv.min()>=1/12-1e-12 and Wv.max()<=7/20+1e-12,"[%.7f,%.7f]"%(Wv.min(),Wv.max()))
# const mu: K_G = mu(L0+L0 W L0) = -mu D2 ; check with ratio 1 via library D2
I=np.eye(N);S=np.roll(I,1,axis=1);Si=S.T;C=(S+Si)/2
Z=(C-I) @ (19*I+11*C)/15; D2=Z @ np.linalg.inv(ops['Q'])    # u''*h^2
B=cs.B(); L0=B.T @ B; Kc=L0+L0 @ ops['W'] @ L0
row("K2e const mu: L0+L0WL0 = -D2",np.abs(Kc+D2).max()<=1e-12*np.abs(D2).max(),"%.1e"%(np.abs(Kc+D2).max()/np.abs(D2).max()))
# K1: K0 reproduces test1 (normalised by sigma*h)
for Nn in (32,64,128,256):
    c=Case(Nn); d=operators(c); r=evaluate(c,'K0',*d['K0'],1)
    v=r['res_near']*c.h**2/(c.h*1.0)   # residual K u - rhs max over near, in units sigma*h  (res_near is (Ku-rhs)/h^2)
    row("K1 K0 test1 residual/(sigma h) N=%d"%Nn,max(r['res_near'],r['res_far'])*c.h<=1e-9,"%.2e"%(max(r['res_near'],r['res_far'])*c.h))
# K4 ratio 1 order check: K0 on test2 with MU_B=1 -> slope 2
import cmp5
cmp5.MU_B=1.0
es=[]
for Nn in (32,64,128):
    c=Case(Nn); d=operators(c); es.append(evaluate(c,'K0',*d['K0'],2)['err'])
sl=slopes(es); row("K4 ratio 1 K0 test2 order 2",all(abs(s-2)<=0.1 for s in sl),"slopes=%s"%["%.2f"%s for s in sl])
cmp5.MU_B=1000.0
print("ALL PASS" if ok else "SOME FAIL")
