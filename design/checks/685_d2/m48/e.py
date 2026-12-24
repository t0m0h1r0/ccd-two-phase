from d import *
import d as dd
for NN in(24,48,96):
  d,k=1.8/NN,2*np.pi/NN
  for yc in(.9,.5): 
    X=lambda y:1+d*np.sin(k*(y-yc)); rep(f'N{NN} tri {yc}',lambda n:blend(X,K0(1.),K0(0.),K0(yc),n),lens(0,yc,X,K0(1.),40,True))
  for dl in(0,1e-3): 
    X=lambda y:1-dl-d*(1-np.cos(k*(y-1.05))); rep(f'N{NN} strip dl={dl}',lambda n:blend(X,K0(1.),K0(0.),K0(1.),n),lens(0,1,X,K0(1.),40,True))
