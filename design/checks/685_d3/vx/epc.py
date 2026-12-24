import o6; from o6 import *
for N in(24,72):
    for nm,ph,ct,d in cfg():
        for F in(False,True):
            o6.CUTF=F; o6.SEE.clear(); e={}
            for K in [(ct[0]+a,ct[1]+b) for a in range(-7,8) for b in range(-7,8)]:
                if not ph.meets(*K) or ph.full(*K): continue
                r=rules(ph,K,1.8/N,d,(2*np.pi/N)**2)
                if r is None: continue
                e[K]=epK(r[0],r[1],K)
            see={k:s for k,s,_,_ in o6.SEE}; print(N,nm,'I' if F else 'A','cut %d seen %d | eps seen %.1e unseen %.1e'%(len(e),sum(see[k] for k in e),max([e[k] for k in e if see[k]]or[0]),max([e[k] for k in e if not see[k]]or[0])),flush=True)
