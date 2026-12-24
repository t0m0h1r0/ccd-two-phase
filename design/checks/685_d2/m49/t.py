import numpy as np
rng=np.random.default_rng(1)
def flow(eps):
  th=rng.uniform(0,2*np.pi);a=np.array([np.cos(th),np.sin(th)]);b=rng.normal(size=3)*eps/1.7;c=rng.normal(size=4)*eps**2/2
  # stream psi cubic -> v=(psi_y,-psi_x); psi=a0 y-a1 x + b0 x^2/2+b1 xy+b2 y^2/2 + c0x^3/6+c1x^2y/2+c2xy^2/2+c3y^3/6
  return lambda z:np.stack([a[0]+b[1]*z[...,0]+b[2]*z[...,1]+c[1]*z[...,0]**2/2+c[2]*z[...,0]*z[...,1]+c[3]*z[...,1]**2/2, a[1]-(b[0]*z[...,0]+b[1]*z[...,1]+c[0]*z[...,0]**2/2+c[1]*z[...,0]*z[...,1]+c[2]*z[...,1]**2/2)],-1)
def path(v,z,sg=1,n=200):
  P=[z];h=sg/n
  for _ in range(n):
    k1=v(z);k2=v(z+h/2*k1);k3=v(z+h/2*k2);k4=v(z+h*k3);z=z+h/6*(k1+2*k2+2*k3+k4);P.append(z)
  return np.array(P)
def run(eps,alpha):
  v=flow(eps);z=rng.uniform(-1.5,1.5,(4000,2));z=z[alpha(z)]
  g=path(v,np.zeros(2),-1); wet=alpha(g)
  if len(z)<20: return None
  P=path(v,z); an=np.unwrap(np.arctan2(P[...,1],P[...,0]),axis=0); q0=np.floor(an[0]/(np.pi/2)).astype(int);q1=np.floor(an[-1]/(np.pi/2)).astype(int)
  cls=q1-q0; multi=0
  for a in range(-2,2):
    for b in range(4):
      m=(q0==a)&((q1-b)%4==0)
      if m.sum() and len(np.unique(cls[m]))>1: multi+=1
  return wet.any(),wet.all(),multi
for eps in(.05,.3):
  for R in(10,100,'film'):
    t={'dry':[0,0],'part':[0,0],'wet':[0,0]}
    for i in range(400):
      ph=rng.uniform(0,2*np.pi);n=np.array([np.cos(ph),np.sin(ph)]);o=rng.uniform(-1.5,1.5)
      if R=='film': 
        o=rng.uniform(-1,1); al=lambda z:np.abs(z@n-o)>.15
      else:
        c=n*(o-R);s=rng.choice([-1,1]); al=lambda z:s*(np.hypot(z[...,0]-c[0],z[...,1]-c[1])-R)>0
      r=run(eps,al)
      if r is None: continue
      k='wet' if r[1] else 'part' if r[0] else 'dry'; t[k][0]+=1; t[k][1]+=r[2]>0
    print(eps,R,{k:f'{b}/{a}' for k,(a,b) in t.items()},flush=True)
