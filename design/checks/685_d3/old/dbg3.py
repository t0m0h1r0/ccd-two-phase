from o3 import *
nm,ph,ct,d=[p for p in places() if p[0]=='in r=6 vertex tangential'][0]
for N in (24,72):
  for K in [(0,-2),(0,-1),(0,0),(0,1),(-1,-1)]:
    r=rules(ph,K,1.8/N,d,(2*np.pi/N)**2); print(N,K,'area-1 %.1e %.1e ep %.1e'%(r[0][2].sum()-1,r[1][2].sum()-1,epK(r[0],r[1],K)))
print(gam([-1e-20,0,1e-20,2-1e-16]))
