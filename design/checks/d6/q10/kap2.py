from kap import *
for r in (2.4,8/3,3.0):
    for e in (.5,1e-2,1e-8):
        S,Nc,*_=run(48,e,1.,r=r); l=np.linalg.eigvalsh(S); l=l[l>1e-9*l[-1]]
        SN,ST=S[:Nc,:Nc],S[Nc:,Nc:]; a=np.linalg.eigvalsh(SN); a=a[a>1e-9*a[-1]]; b=np.linalg.eigvalsh(ST)
        f=2**.5; print('r %.3f eta %.0e  all %.3f  normal %.3f  tangential %.3f'%(r,e,f*l[0]**-.5,f*a[0]**-.5,f*b[0]**-.5))
