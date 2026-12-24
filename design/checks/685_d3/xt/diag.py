import x as X, numpy as np
g0=X.gen; rec=[]
def g(N,G,L=None):
    r=g0(N,G,L)
    if L is not None:
        e,q=np.linalg.eigh(G); e=e/e[-1]; k=e>1e-12; nl=q[:,~k]
        a=np.linalg.norm(N@nl)/np.linalg.norm(N); b=np.linalg.norm(L@nl)/np.linalg.norm(L)
        rec.append((max(a,b),a,b,np.linalg.norm(N)/8e-9,np.linalg.norm(L)/8e-9,np.sort(e[~k])[-3:],np.sort(e[k])[:3],r[0]/8e-9,(~k).sum()))
    return r
X.gen=g
for r in (20.,6.):
    nm,ph,ct,dl=X.cases(r)[1]; rec.clear(); X.run(ph,ct,4,dl)
    for z in sorted(rec,key=lambda z:-z[0])[:8]: print('leak %.1e (N %.1e L %.1e) |N| %.1e |L| %.1e dropped %s kept %s mu1 %.2e ndrop %d'%z)
