import re
exec(open('kornd6.py').read().split('for mu,rho')[0])
for lo in(1e-7,1e-4,1e-2):
    nd=np.concatenate([inn,1+np.geomspace(lo,3,120)])
    print(lo,['%.4g'%lam(nd,1.,q) for q in(1e-4,1,1e2)])
