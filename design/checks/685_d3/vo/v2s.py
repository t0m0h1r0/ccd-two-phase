# record only: old theta model (C2, fixed points), line shifted by j/8 h; full rows with Sigma theta
from v2 import *
fn='vals.json'; V=json.load(open(fn)) if os.path.exists(fn) else {}; P=pick()[0]
for N in NS:
    for j in (1,2,3):
        key='theta N=%d dR=%d/8'%(N,j)
        if key in V: continue
        ph,ct,v,D=one(P,N,.75,'theta'); v.th=v.th[:5]+(ph.r+j/8,); tl,va=run_old(ph,ct,4,v,D); V[key]=va
        print(key,f({k:(float(x) if isinstance(x,np.floating) else x) for k,x in tl.items()}),'minJ %.1e'%tile.PC[2],'| Sth %.2e Sth0 %.2e'%(va['theta'],va['theta0']),{r:'%.1e'%va[r]['mu'] for r in ('inner','band','vertex')},va['worst'][0],'%.0fs'%(time.time()-t0 if 't0' in globals() else 0),flush=True); json.dump(V,open(fn,'w'),indent=1,default=str)
