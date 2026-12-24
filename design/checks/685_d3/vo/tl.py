# tool rows only (no mu/theta): area of every K, positivity, slope product, map residual
import sys,time; sys.path[:0]=['../old','../vx','../xt','../pk']
import numpy as np, v1, tile
from v1 import *; from o3 import places
def vel(N,ct,fr,sg,th=None): k=2*np.pi/N; return tile.Vel(sg[0],sg[1],k,ct[0]+.5,ct[1]+fr,k*k,th)
if __name__=='__main__':
    t0=time.time(); PL=places(); N=int(sys.argv[1]); fr=float(sys.argv[2]); D=1.8/N
    for i in map(int,sys.argv[3].split(',')):
        for sg in ((1,1),(1,-1)):
            nm,ph,ct,_=PL[i]; v=vel(N,ct,fr,sg); v1.RC.clear(); v1.DD=D; tile.PC[:]=[0,0.,1.,0.]; A=[];neg=0; w=0; res=0.; bad=[]
            for K in [(ct[0]+a,ct[1]+b) for a in range(-10,11) for b in range(-10,11)]:
                if not ph.meets(*K): continue
                P0=tile.PC[2]; r=v1.rules(ph,K,v); ref=ph.pts(*K,0.)[2].sum() if not ph.full(*K) else 1.
                if r[0] is None or r[1] is None: w=max(w,ref); continue
                e=max(abs(q[2].sum()-ref) for q in r); neg+=sum(int((q[2]<=0).sum()) for q in r); A.append((e,K,ref)); 
                if tile.PC[2]<=0 and P0>0: bad.append(K)
            T=tile.Tile(ph,ct,D,v,'old',True); x=ct[0]+np.linspace(-6,6,41);y=ct[1]+np.linspace(-5,7,41); X,Y=T.mid(x,y); u,z=v(X,Y)[:2]; res=max(np.abs(X-x-D/2*u).max(),np.abs(Y-y-D/2*z).max())
            A.sort(key=lambda q:-q[0]); print(N,fr,nm,sg,'cells',len(A),'area err %.1e at %s (area %.2e)'%A[0],'neg',neg,'skipped area %.1e'%w,'pieces %d ab %.1e minJ %.1e'%tuple(tile.PC[:3]),'map res %.0e'%res,'bad',bad[:4],'%.0fs'%(time.time()-t0),flush=True)
