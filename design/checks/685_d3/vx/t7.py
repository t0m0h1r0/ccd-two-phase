from p1 import *; import o6,time; from o6 import *
c=(2*np.pi/24)**2; D=.075
def frame(ph,K,d): 
    xm,ym=K[0]+.5-ph.c[0],K[1]+.5-ph.c[1]; sw=abs(xm)>abs(ym); return (swap(ph),(K[1],K[0]),(d[1],d[0])) if sw else (ph,K,d)
import o3; P=o3.places(); worst={}
for nm,ph,ct,d0 in P:
    for d in ((1.,1.),(1.,-1.),(-1.,1.),(-1.,-1.)):
        t=time.time(); e={}
        for K in [(ct[0]+a,ct[1]+b) for a in range(-3,4) for b in range(-3,4)]:
            if not ph.meets(*K): continue
            p,k,q=frame(ph,K,d); fl=bool(ph.full(*K))
            for cut in (0,1):
                r=rule1(p,k,D,q,c,12 if fl else 24,cut); ar=1. if fl else ph.pts(*K,0.)[2].sum()
                if r is None: e.setdefault(('none',cut),[]).append(ar); continue
                e.setdefault((fl,cut),[]).append(abs(r[2].sum()-ar)); e.setdefault(('neg',cut),[]).append(max(0.,-r[2].min()))
        print('%-46s %s'%(nm,d),{('cutK' if k_[0] is False else 'full' if k_[0] is True else k_[0])+' '+'AI'[k_[1]]:'%.1e'%max(v) for k_,v in sorted(e.items(),key=str)},'%.0fs'%(time.time()-t),flush=True)
