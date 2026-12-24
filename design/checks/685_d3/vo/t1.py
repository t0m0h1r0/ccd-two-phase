import sys,time; import v1; from v1 import *; from tile import *; from o3 import places
ph=[p for p in places() if p[0]=='in r=20 vertex tangential'][0]; k=2*np.pi/24; ve=Vel(1.,1.,k,2.5,19.75,k*k)
# swap consistency incl. theta, theta derivatives
vt=Vel(1.,1.,k,2.5,19.75,k*k,(1e-2,2.,k,.5,.055,20.)); x=np.array([1.3,2.2]);y=np.array([18.7,19.4]);e=1e-6
for V_ in (vt,vt.swap()):
    a=(x,y) if V_ is vt else (y,x); b=V_(*a); f=lambda i,dx,dy:(V_(a[0]+dx,a[1]+dy)[i]-V_(a[0]-dx,a[1]-dy)[i])/2/e
    print('deriv theta',max(float(abs(p-q).max()) for p,q in ((b[2],f(0,e,0)),(b[3],f(0,0,e)),(b[4],f(1,e,0)),(b[5],f(1,0,e)))))
for form in ('mix','one'):
    for K in ((3,19),(2,19),(5,12)):
        v1.DD=.075; v1.FORM=form; v1.RC.clear(); t=time.time(); r=rules(ph[1],K,ve); ar=1. if ph[1].full(*K) else ph[1].pts(*K,0.)[2].sum(); print(form,K,'pts',len(r[0][0]),len(r[1][0]),'area %.1e %.1e eps %.1e %.2fs'%(r[0][2].sum()-ar,r[1][2].sum()-ar,epK(r[0],r[1],K),time.time()-t),flush=True)
