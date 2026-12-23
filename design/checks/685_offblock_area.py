import sys, importlib.util, numpy as np
spec = importlib.util.spec_from_file_location("m", "685_commuting_ext.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
F = lambda x: None
def tau(x):  # quartic B-spline on [0,5]
    from math import comb, factorial
    return sum((-1)**k*comb(5,k)*np.clip(x-k,0,None)**4 for k in range(6))/factorial(4)
def phi(x):  # phi~ pieces, x in [-3,3)
    P=[[1/90,-1/20,11/120,-31/360,1/24,-1/120],[2/9,-2/5,2/15,13/72,-1/6,1/24],[8/15,0,-9/20,-1/36,1/4,-1/12],[2/9,2/5,2/15,-5/36,-1/6,1/12],[1/90,1/20,11/120,5/72,1/24,-1/24],[0,0,0,1/360,0,1/120]]
    e=np.floor(x).astype(int); u=x-e; v=np.zeros_like(x)
    for a in range(6):
        z=e==2-a; v[z]=sum(c*u[z]**k for k,c in enumerate(P[a]))
    return v
worst = {}
M = 40; g = (np.arange(M)+.5)/M
for N in (36, 48):
  R = 0.25*N
  for ox in np.arange(0, 1, 0.1):
    for oy in np.arange(0, ox+1e-9, 0.1):
        cx, cy = N/2+ox, N/2+oy
        full, meet = m.classify(N, [(cx/N, cy/N, 0.25)], False)
        sup = lambda a: np.any([np.roll(a, (-x,-y), (0,1)) for x in range(-3,3) for y in range(-3,3)], axis=0)
        inner = sup(full)
        BF=set()
        for c in zip(*np.nonzero(full)):
            for a in range(-2,3):
                for b in range(-2,3): BF.add(((c[0]+a)%N,(c[1]+b)%N))
        allin = np.all([np.roll(inner,(-a,-b),(0,1)) for a in (0,1) for b in (0,1)],axis=0)
        for j in map(tuple,np.argwhere(allin)):
            if j in BF: continue
            # face basis: support cells j+[-2..2]; L2 mass in phase of tau(x)tau(y)
            tot=ph=0.; area=0.
            for a in range(-2,3):
                for b in range(-2,3):
                    X=(j[0]+a)+g; Y=(j[1]+b)+g
                    XX,YY=np.meshgrid(X,Y,indexing='ij')
                    v=(tau(XX-j[0]+2)*tau(YY-j[1]+2))**2/M**2
                    out=(XX-cx)**2+(YY-cy)**2>R*R
                    tot+=v.sum(); ph+=v[out].sum(); area+=out.sum()/M**2
            r=ph/tot
            if N not in worst or r<worst[N][0]: worst[N]=(r,round(float(ox),1),round(float(oy),1),round(area,3))
  print("N",N,"face dofs outside every block: min (L2 mass in phase / full mass), offset, phase area in support (h^2):",worst.get(N),flush=True)
