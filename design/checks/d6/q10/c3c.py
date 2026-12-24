import sys,time
from math import gcd
import numpy as np
src=open('c3.py').read().split("if __name__")[0]
src=src.replace("ns=int(round(Tend/(h*h)))","ns=int(round(Tend/D))").replace("if n==1 or n==ns or n%max(1,ns//16)==0:","if n in SAMP(N,ns):")
def SAMP(N,ns,_c={}):
    if (N,ns) not in _c:
        per=5*N; st=max(1,ns//4//150)
        while gcd(st,per)>1: st+=1
        _c[(N,ns)]=set(range(3*ns//4+1,ns+1,st))|{1}
    return _c[(N,ns)]
exec(src); prev=None; q=lambda v:np.sqrt(np.mean(v**2))
for N in map(int,sys.argv[1:]):
    t=time.time(); o1,*_=run(N,c=.2,fix=False); o,res,mn,ns=run(N,c=.2); L=o[1:]
    r=(q(o1[1:,1]),q(L[:,1]),L[:,1].max(),o1[1:,2].max(),L[:,2].max())
    print('N',N,'samples',len(L),'phases',len(set(L[:,0].astype(int)%(5*N))),'Sstep %.3e ST rms %.3e max %.3e Rstep %.2e RT %.2e'%r,'rms/step %.0f'%(r[1]/r[0]),'gram %.1e min m/g %.4f'%(res,mn),'rms/h^4 %.4f'%(r[1]*N**4),'%.0fs'%(time.time()-t),flush=True)
    if prev: k=np.log(N/prev[0]); print('   slopes '+' '.join('%.2f'%(np.log(a/b)/k) for a,b in zip(prev[1],r)),flush=True)
    prev=(N,r)
