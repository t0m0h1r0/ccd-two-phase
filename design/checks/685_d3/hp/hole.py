# which K of each (kink) placement see the fold at all?  eps' (Legendre, double) by K against C2 and displacement across the outer direction
import json
from o3 import *
c=(2*np.pi/24)**2; D=.075
for nm,ph,ct,d in places():
    rows=[]
    for K in [(ct[0]+a,ct[1]+b) for a in range(-7,8) for b in range(-7,8)]:
        if not ph.meets(*K) or ph.full(*K): continue
        R=rules(ph,K,D,d,c)
        if R is None: continue
        xm,ym=K[0]+.5-ph.c[0],K[1]+.5-ph.c[1]; sw=abs(xm)>abs(ym); e1=d[0] if sw else d[1]; rows.append((e1!=0,epK(R[0],R[1],K)))
    f=lambda b:[x for s,x in rows if s==b]
    print('%-42s cut K: shift across %d (ep max %.1e) | none %d (ep max %.1e)'%(nm,len(f(True)),max(f(True),default=0),len(f(False)),max(f(False),default=0)),flush=True)
