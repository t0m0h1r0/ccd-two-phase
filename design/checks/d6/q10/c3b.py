import sys,time
import numpy as np
import c3
from c3 import *
# 標本の数だけ替えて、同じ run を使う
src=open('c3.py').read().split("if __name__")[0].replace("n%max(1,ns//16)==0","n%max(1,ns//48)==0").replace("ns=int(round(Tend/(h*h)))","ns=int(round(Tend/D))"); exec(src)
prev=None; c=float(sys.argv[1])
for N in map(int,sys.argv[2:]):
    t=time.time(); o1,*_=run(N,c=c,fix=False); o,res,mn,ns=run(N,c=c); q=lambda v:np.sqrt(np.mean(v**2)); L=o[o[:,0]>.75*ns]
    st=q(o1[:,1]); sT=q(L[:,1]); rs=o1[:,2].max(); rT=o[:,2].max()
    print('N',N,'ns',ns,'reached',int(o[-1,0]),'Sstep %.3e ST %.3e ratio %.1f'%(st,sT,sT/st),'Rstep %.2e Rmax %.2e'%(rs,rT),'gram %.1e min m/g %.4f'%(res,mn),'ST/h^4 %.3g'%(sT*N**4),'%.0fs'%(time.time()-t),flush=True)
    if prev: k=np.log(N/prev[0]); print('   slopes Sstep %.2f ST %.2f Rstep %.2f Rmax %.2f'%tuple(np.log(a/b)/k for a,b in zip(prev[1:],(st,sT,rs,rT))),flush=True)
    print('   S(n)/Sstep:',' '.join('%.3f:%.0f'%(a/ns*.25*N,b/st) for a,b,_ in o[:49:3]),'(横は通ったセルの数)'); prev=(N,st,sT,rs,rT)
