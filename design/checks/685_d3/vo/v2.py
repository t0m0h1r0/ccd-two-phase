# vortex runs: two chained steps, blended rule. rows fixed before values. usage: v2.py run | one
import sys,time,json,os; sys.path[:0]=['../old','../vx','../xt','../pk']
import numpy as np, v1, tile
from v1 import *; from o3 import places
PL=places(); NS=(24,36,48,72); f=lambda d:' '.join('%s=%s'%(k,('%.1e'%v if isinstance(v,float) else v)) for k,v in d.items() if v is not None)
def pick():
    V=json.load(open('../vx/val7.json')); S={}
    for s,v in V.items(): sg=(int(s[1:3]),int(s[4:6])); nm=s[8:]; t=float(v['eta']['theta']); S[nm]=max(S.get(nm,(0,None)),(t,sg))
    assert len(V)==40 and len(S)==10
    v0=PL[1][0]; o=sorted((n for n in S if n!=v0),key=lambda n:-S[n][0])[:3]; return [(n,S[n][1]) for n in [v0]+o]
def rows():
    P=pick(); R=[]
    for N in NS:
        for fr in (.75,.6,.7,.8,.9): R.append((P[0],N,fr,'vortex'))
        for p in P[1:]: R.append((p,N,.75,'vortex'))
        R.append((P[0],N,.75,'theta'))
        if N>24: R+=[(p,N,.75,'fold1') for p in P]   # jump of u'' of order h: c=k^2*24/N (N=24 is the same row as 'vortex')
        if N in (24,72): R+=[(p,N,.75,'flat') for p in P]
    return R
def one(pl,N,fr,kind,sel=None):
    nm,sg=pl; _,ph,ct,_=[p for p in PL if p[0]==nm][0]; D=1.8/N; k=2*np.pi/N; th=None
    if kind=='theta': th=(N**-4./D,2.,k,ph.c[0],ph.c[1],ph.r)
    v=tile.Vel(sg[0],sg[1],0. if kind=='flat' else k,ct[0]+.5,ct[1]+fr,0. if kind=='flat' else k*k*(24/N if kind=='fold1' else 1.),th); tile.PC[:]=[0,0.,1.,0.]
    return ph,ct,v,D
if __name__=='__main__':
    t0=time.time()
    if sys.argv[1]=='one':    # known answer: the one-direction rule must show eps > 1e-9
        ph,ct,v,D=one((PL[1][0],(1,1)),24,.75,'vortex')
        for K in ((ct[0]+3,ct[1]),(ct[0]+2,ct[1])):
            for F in ('mix','one'): v1.FORM=F; v1.RC.clear(); v1.DD=D; r=v1.rules(ph,K,v); print(K,F,'eps %.1e'%epK(r[0],r[1],K),'%.0fs'%(time.time()-t0),flush=True)
        sys.exit()
    fn='valv.json'; V=json.load(open(fn)) if os.path.exists(fn) else {}
    for pl,N,fr,kind in rows():
        key='%s N=%d ys=.%d (%+d,%+d) %s'%(kind,N,round(fr*100),*pl[1],pl[0])
        if key in V: continue
        ph,ct,v,D=one(pl,N,fr,kind); tl,va=run_old(ph,ct,4,v,D)
        print(key,'|',f({k:(float(x) if isinstance(x,np.floating) else x) for k,x in tl.items()}),'| pieces %d ab %.1e minJ %.1e'%tuple(tile.PC[:3]),'| %.0fs'%(time.time()-t0),flush=True); V[key]=va; json.dump(V,open(fn+'.t','w'),indent=1,default=str); os.replace(fn+'.t',fn)
