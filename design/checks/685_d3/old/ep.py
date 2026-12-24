# eps' again in an orthonormal Legendre basis (same space Q_{5,4} on the cell, same rules as o2.py)
from o2 import *
from numpy.polynomial import legendre as Lg
def leg(t,n): return np.stack([Lg.legval(2*t-1,np.eye(n)[j])*np.sqrt(2*j+1) for j in range(n)],1)
def epK(ra,rb,K):
    wa,wb=ra[2],rb[2]*(ra[2].sum()/rb[2].sum()); r=0
    for nx,ny in ((6,5),(5,6)):
        f=lambda q:(leg(q[0]-K[0],nx)[:,:,None]*leg(q[1]-K[1],ny)[:,None,:]).reshape(len(q[0]),-1)
        u,z=f(ra),f(rb); r=max(r,np.abs(np.linalg.eigvalsh((u.T*wa)@u-(z.T*wb)@z)).max())
    return r
if __name__=='__main__':
    g=gl(6);x=(g[0]+1)/2
    G=[(lambda u:(u.T*np.tile(1,1))@u)(leg(x,6)*np.sqrt(g[1]/2)[:,None])][0]; print('tool: orthonormal',abs(G-np.eye(6)).max())
    out={}
    for mp in('trans','kink'):
        for N in(24,72):
            for nm,ph,ct,d in places():
                D=1.8/N;c=(2*np.pi/N)**2 if mp=='kink' else 0.;L=16;rec=[]
                for K in [(ct[0]+a,ct[1]+b) for a in range(-L,L+1) for b in range(-L,L+1)]:
                    if not ph.meets(*K): continue
                    R=rules(ph,K,D,d,c)
                    if R is None: continue
                    band=not all(ph.full(K[0]+a,K[1]+b) for a in(-1,0,1) for b in(-1,0,1))
                    ar=ph.pts(*K,0.)[2].sum() if not ph.full(*K) else 1.
                    rec.append((epK(R[0],R[1],K),abs(R[0][2].sum()-ar),abs(R[1][2].sum()-ar),band,K))
                m=max(rec); i=max([r for r in rec if not r[3]],default=(0,)); b=max([r for r in rec if r[3]],default=(0,)); srt=sorted((r[0] for r in rec),reverse=True)[:4]
                out['%s N=%d %s'%(mp,N,nm)]=[i[0],b[0]]
                print('%-5s %d %-42s in %.1e band %.1e | area old %.1e new %.1e | worst %s c=%s'%(mp,N,nm,i[0],b[0],max(r[1] for r in rec),max(r[2] for r in rec),[(('%.1e'%r[0]),r[4],'%.0e %.0e'%r[1:3]) for r in sorted(rec,reverse=True)[:3]],np.round(ph.c,3)),flush=True)
