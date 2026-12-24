from sup3 import *
import resource
for eps in (1e-2,1e-4):
    pv=None
    for k,N in ((2,6),(3,8),(4,10),(6,14),(8,18)):
        x=.5+.37/N;r=sup((N,x,.5,(k+eps)/N));print('eps %g R/h %d S1 %.3f S2 %.3f p %.2e 整合 %.0e 差 %.0e'%(eps,k,*r) if r else 'なし','' if pv is None or not r else '傾き %.2f'%(np.log(r[1]/pv[1])/np.log(k/pv[0])),'RSS %.1fGB'%(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6),flush=True)
        if r: pv=(k,r[1])
