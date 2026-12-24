import numpy as np, tie_box as T, itertools
def eig(R,nz=True):
    R=np.array(R,float); 
    if nz: R=R/np.linalg.norm(R,axis=1)[:,None]
    return np.linalg.eigvalsh(R@R.T)[0]
y=np.arange(-12,0)                      # free nodes (last inside = -1)
e=np.zeros(12); e[-6:]=[-1,6,-15,20,-15,6]
e2=np.zeros(12); e2[-6:]=[-6,35,-84,105,-70,21]
def tr(p,tied=True):                    # trace line at y=p
    o=[]
    for k in(0,1):
        v=T.phi(p-y.astype(float),k)
        if tied:
            for j,c in((0,e),(1,e2)): v=v+T.phi(np.array([p-j]),k)[0]*c
        o.append(v)
    return o
for p in(-3.,-2.,-1.,0.):
    a,b=tr(p)
    print(p,'unit: 3 rows %.3e  value+ext %.3e deriv+ext %.3e value+deriv %.3e | raw %.3e'%(eig([a,b,e]),eig([a,e]),eig([b,e]),eig([a,b]),eig([a,b,e],0)))
    # with both extension rows, and orthonormalised trace rows vs e
print('p between:',min((eig([*tr(p),e]),p) for p in np.linspace(-3,0,31)))
print('--- variants')
for m in(5,6,7):
  for sh in range(0,4):
    for p in(-3.,-2.,-1.,0.,1.,2.):
      for tied in(0,1,2):
        yy=np.arange(-12,0); L=T.LG
        def ext(t):
            c=np.zeros(12); import math
            for k in range(6): c[-6+k]=math.prod((t+6-q)/(k-q) for q in range(6) if q!=k)
            return c
        v=[]
        for k in(0,1):
            a=T.phi(p-yy.astype(float),k)
            for j in range(0,3*tied): a=a+T.phi(np.array([p-j]),k)[0]*ext(j)
            v.append(a)
        if m==5 and max(np.abs(v[0]))>1e-12 and np.abs(v[1]).max()>1e-12:
            u,r=eig([*v,ext(sh)]),eig([*v,ext(sh)],0)
            if abs(u-1.2e-5)<1.5e-6 or abs(r-.037)<.0006 or abs(u-.071)<.0006: print('line',p,'ext to',sh,'tied layers',3*tied,'unit %.4e raw %.4e'%(u,r))
