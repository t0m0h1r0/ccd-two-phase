import sys;sys.path.insert(0,'../m3')
from m3 import *
import warnings;warnings.filterwarnings('ignore')
def proj(N,cx,cy,R,con,rho=(1.,1.),out=False):
    m=Mod(N,cx,cy,R);X=m.X;h=m.h
    if min(t[2] for t in m.tri)<=0: return None
    c0=np.array([cx,cy]);inn=[np.hypot(*(X[f].mean(0)-c0))<R and all(np.hypot(*(X[i]-c0))<R+1e-9 for i in f) for f in m.P]
    nt=len(m.tri);nv=len(X);V=np.zeros((2*nt,nv));w=np.zeros(2*nt);z=np.zeros(2*nt)
    for t,(k,i,A,c,v) in enumerate(m.tri):
        for q,d in enumerate(m.P[k]): V[2*t:2*t+2,d]+=v[:,q]
        w[2*t:2*t+2]=np.sqrt(A*rho[0 if inn[k] else 1]);r=c-c0
        if inn[k]: z[2*t:2*t+2]=np.array([-r[1],r[0]])/R
    fr=np.setdiff1d(np.arange(nv),m.bd);V=V[:,fr]
    M=w[:,None]*V;s=np.linalg.norm(M,axis=0);M=M/s;rh=w*z
    if con:
        L=2*np.pi*R;K=int(L/(2*h));C=np.zeros((K,V.shape[1]))
        for e in m.E:
            if e not in m.arcs: continue
            q=m.Es[e];a,b=sorted(e);d=X[b]-X[a];l=np.linalg.norm(d);tv=d/l
            if cr(X[a]-c0,d)<0: tv=-tv
            ta,tb=m.tidx[q[0]],m.tidx[q[1]]
            if not inn[q[0][0]]: ta,tb=tb,ta
            j=tv @ V[2*ta:2*ta+2]-tv @ V[2*tb:2*tb+2]
            for g,wg in ((.5-.5/3**.5,.5),(.5+.5/3**.5,.5)):
                p=X[a]+g*d-c0;u=(np.arctan2(p[1],p[0])%(2*np.pi))/(2*np.pi)*K;k0=int(u)%K;f=u-int(u)
                C[k0]+=wg*l*(1-f)*j;C[(k0+1)%K]+=wg*l*f*j
        C=C/s;C=C/np.linalg.norm(C,axis=1)[:,None]
        Q,Rr=np.linalg.qr(C.T,mode='complete');Q2=Q[:,K:];y=Q2 @ np.linalg.lstsq(M @ Q2,rh,rcond=1e-14)[0];cons=np.abs(C @ y).max()/np.abs(y).max()
    else: y=np.linalg.lstsq(M,rh,rcond=1e-14)[0];cons=0
    psi=np.zeros(nv);psi[fr]=y/s;vel=(V @ (y/s)).reshape(-1,2);J=m.B @ (m.J @ psi)
    H=0
    for r,t in enumerate(m.ft):
        if t[0]=='e' and (t[1] in m.arcs or len(m.Es[t[1]])==1): continue
        H+=m.flen[r]*J[r]**2
    ar=np.zeros(len(m.P));mx=np.zeros(len(m.P))
    for (k,i,A,c,v),u in zip(m.tri,vel): ar[k]+=A;mx[k]=max(mx[k],np.hypot(*u))
    k=int(np.argmin(ar));return mx[k],H,ar[k]/h**2,cons,np.linalg.norm(w*(vel.ravel()-z))/h**.5
def cr(a,b): return a[0]*b[1]-a[1]*b[0]
if __name__=='__main__':
    for N in (8,16):
        for con in (0,1):
            for lab in ('節点','先端'):
                p=None
                for eps in (1e-1,1e-2,1e-3,1e-4):
                    h=1/N
                    if lab=='節点':
                        cx,cy=.5131,.4873;nd=np.array([round((cx+.19)*N)/N,round((cy+.17)*N)/N]);D=np.hypot(nd[0]-cx,nd[1]-cy);r=[proj(N,cx,cy,D+g*eps*h,con) for g in (1,-1)]
                    else: cy=.4873;R=(round((cy+.27)*N)+eps)/N-cy;r=[proj(N,.5131,cy,R,con)]
                    r=[q for q in r if q];q=max(r,key=lambda u:u[0]) if r else None
                    if q is None: print('除いた');continue
                    print('N',N,'M_T' if con else '拘束なし',lab,'eps %g'%eps,'φ %.3g H %.3g 面積/h² %.1e 拘束の残り %.0e ‖Pz-z‖/√h %.2f'%q,'' if p is None else '傾き φ %.2f H %.2f'%(-np.log10(q[0]/p[0]),-np.log10(q[1]/p[1])),flush=True);p=q
