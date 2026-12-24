# do the ties depend only on the pattern of full cells?  same pattern, different circle; shifted pattern; w -> 0 example
import sys; sys.path[:0]=['../old','../hp']
import o3; from o3 import *
def sig(ph,o,R=14): s=Sp(ph); return tuple(s.full(o[0]+a,o[1]+b) for a in range(-R,R+1) for b in range(-R,R+1))
def ties(ph,o):
    s=Sp(ph); x=XT(s,0); T={}
    for a in range(-4,5):
        for b in range(-4,5):
            for t in (0,1):
                e=(t,o[0]+a,o[1]+b)
                if x.free(e): T[t,a,b]={'free':1.}; continue
                try: T[t,a,b]={(k[0],k[1]-o[0],k[2]-o[1]):v for k,v in x.tie(e)}
                except Exception: T[t,a,b]=None
    return T
def df(A,B): 
    if any((A[k] is None)!=(B[k] is None) for k in A): return np.inf
    return max(max([abs(A[k].get(q,0)-B[k].get(q,0)) for q in set(A[k])|set(B[k])] or [0]) for k in A if A[k] is not None)
base=((.5,.18952498),6.,True); o=(0,5); p0=Ph(*base); s0=sig(p0,o); T0=ties(p0,o); n=0; w=0
rng=np.random.default_rng(1)
for _ in range(4000):
    q=Ph((base[0][0]+rng.uniform(-.02,.02),base[0][1]+rng.uniform(-.02,.02)),6.+rng.uniform(-.02,.02),True)
    if q.r!=6. and sig(q,o)==s0:
        n+=1; w=max(w,df(T0,ties(q,o)))
        if n==5: break
print('same pattern, other circle: %d cases, max diff %.1e, ties %d, none %d'%(n,w,sum('free' not in (v or {}) for v in T0.values()),sum(v is None for v in T0.values())))
sh=Ph((base[0][0]+7,base[0][1]-3),6.,True); print('shifted by (7,-3): same pattern',sig(sh,(7,2))==s0,'diff %.1e'%df(T0,ties(sh,(7,2))))
# w hole: one full cell with weight delta, piece = neighbour cell, fixed small error functional
g,wg=gl(6);g=(g+1)/2;wg=wg/2;X=np.repeat(g,6);Y=np.tile(g,6);W=np.repeat(wg,6)*np.tile(wg,6); m=mono(X,Y,(0,0)); H=(m.T*W)@m; xk,yk=1+X[:5],Y[:5]; mk=mono(xk,yk,(0,0)); E=(mk.T*np.array([1,-2,1,.5,-.5])*1e-9)@mk; E[0,0]=0
for dl in (1,1e-2,1e-4,1e-6): L=np.linalg.inv(np.linalg.cholesky(dl*H)); print('delta %.0e  s_K %.2e  s_K*delta %.2e'%(dl,np.linalg.norm((L@E@L.T)[:,1:]),dl*np.linalg.norm((L@E@L.T)[:,1:])))
