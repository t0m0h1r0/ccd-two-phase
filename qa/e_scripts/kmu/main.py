from kmu import *
import json
out={}
def far(r,pr,k=8):
    idx=np.arange(pr.N); ia=pr.C1; ib=pr.C2
    d=np.minimum(np.minimum(abs(idx-ia),abs(idx-ib)),pr.N-np.maximum(abs(idx-ia),abs(idx-ib))) 
    d=np.minimum(abs(idx-ia),abs(idx-ib))
    sel=r[d>k]
    return float('nan') if sel.size==0 else pr.h*np.abs(sel).max()
for N in (32,64,128,256):
    for alpha in (0.25,0.0,0.5):
        for ratio in (1,10,100,1000):
            if (N!=64 and False): pass
            pr=Prob(N,ratio,alpha); r,_=residual_twist(pr)
            rc,_=residual_chain(pr); 
            K,_=Kmu_ring(pr,ring(N)); ev=np.linalg.eigvalsh((K+K.T)/2)
            rf=flux_exact(pr)
            d=dict(rhat=float(rhat(r,pr)),argmax=int(np.abs(r).argmax()),far8=float(far(r,pr)),chain_diff=float(pr.h*np.abs(r-rc).max()),
                   eigmin_rel=float(ev.min()/ev.max()),flux_exact=float(pr.h*np.abs(rf).max()))
            out["N%d_a%.2f_r%g"%(N,alpha,ratio)]=d
            print(N,alpha,ratio,d,flush=True)
json.dump(out,open("main_out.json","w"),indent=1)
print("DONE")
