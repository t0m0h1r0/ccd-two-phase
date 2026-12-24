import sys; from v2 import *
ph,ct,v,D=one((PL[1][0],(1,1)),24,.75,'vortex'); K=(ct[0]+3,ct[1])
import tile as T
R={n:(T.Tile(ph,K,D,v,'new',True).rule(n),T.Tile(ph,K,D,v,'old',True).rule(n)) for n in (8,12,16,24,32,0)}
for s in (0,1): print(['old','overlap'][s],[('%d'%n,'%.1e'%epK(R[n][s],R[32][s],K)) for n in R])
print(['%.1e'%epK(R[n][0],R[n][1],K) for n in R])
for s in (0,1):
  for n in (12,32): print(R[n][s][2].sum()-ph.pts(*K,0.)[2].sum())
for IT in (11,20): 
  T.IT=IT; r=(T.Tile(ph,K,D,v,'new',True).rule(24),T.Tile(ph,K,D,v,'old',True).rule(24)); print(IT,epK(r[0],r[1],K))
import v1
for ds in (1e-3,): 
  x=np.linspace(-3,4,9);y=np.linspace(17,20,9); u,w,ux,uy,vx,vy=v(x,y); h=1e-5
  print(np.abs((v(x,y+h)[0]-v(x,y-h)[0])/2/h-uy).max(),np.abs((v(x+h,y)[1]-v(x-h,y)[1])/2/h-vx).max())
