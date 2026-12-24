import time,o3; from p1 import *; from o3 import *
c=(2*np.pi/24)**2; D=.075; P=places(); ph=P[1][1]
for K,n in (((0,10),12),((2,19),24),((3,19),24),((1,20),24)):
    for cut in (0,1):
        t=time.time(); r=rule1(ph,K,D,(1.,1.),c,n,cut); ar=1. if ph.full(*K) else ph.pts(*K,0.)[2].sum(); print(K,cut,len(r[0]),'area %.2e'%(r[2].sum()-ar),'neg %.1e'%min(0,r[2].min()),'in K',r[0].min()-K[0],r[0].max()-K[0],r[1].min()-K[1],r[1].max()-K[1],'%.2fs'%(time.time()-t),flush=True)
