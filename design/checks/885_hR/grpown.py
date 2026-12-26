from qrows import *
import itertools,time
def run(e,verbose=1):
    d=Dir(e); D=d.deps()
    if not D: return None
    js=[j for j in d.js]; byj={}
    ctx=[-2,-1,0,1,2]
    Qs=[frozenset(ctx[i] for i in range(5) if m>>i&1) for m in range(32)]
    J=[j for j in js if any(d.rows(j,Q) for Q in Qs)]
    supj={j:set(n for Q in Qs for r in d.rows(j,Q) for n in r) for j in J}
    def test(sh):
        G=[(j,k) for j,k in zip(J,sh)]
        sup=set(d.sh(n,k) for j,k in G for n in supj[j]); oth=set()
        for i in range(-12,13):
            if i: oth|={d.sh(n,i) for n in sup}
        own=sorted(sup-oth)
        if not own: return None
        # 札の窓：組の中の j のずれを見て -4..4
        W=range(min(sh)-1,max(sh)+2) if False else sorted({x+k for x in D for k in sh})
        ratio=0
        for m in range(1<<len(W)):
            Q=frozenset(W[i] for i in range(len(W)) if m>>i&1)
            rs=[]
            for j,k in G:
                q=frozenset(x-k for x in Q)
                rs+=[{d.sh(n,k):v for n,v in r.items()} for r in d.rows(j,q)]
            if not rs: continue
            al=sorted(set(n for r in rs for n in r))
            M=np.array([[r.get(n,0) for n in al] for r in rs],float); Mo=np.array([[r.get(n,0) for n in own] for r in rs],float)
            s=np.linalg.norm(M,axis=1)[:,None]; M/=s; Mo/=s
            if np.linalg.matrix_rank(Mo,1e-9)<np.linalg.matrix_rank(M,1e-9): return None
            ratio=max(ratio,np.linalg.norm(np.linalg.pinv(Mo,1e-9)@M,2))
        return ratio,own
    if not J: return None
    best_=None
    for sh in itertools.product((0,-1,1),repeat=len(J)):
        if sh[0]!=0: continue
        t=test(sh)
        if t and (best_ is None or t[0]<best_[0]): best_=(t[0],sh,t[1])
    return e,J,best_
if __name__=='__main__':
    for a in sys.argv[1:]:
        t=time.time(); r=run(tuple(map(int,a.split(',')))); print(r,round(time.time()-t,1),flush=True)
