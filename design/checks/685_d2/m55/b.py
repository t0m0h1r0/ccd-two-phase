from core import *
beta=1e-2
for sl in (.6,.75,.9):
  for shift in (0,.03):
    ar=(lambda x:.95+shift-sl*x,lambda x:-sl+0*x)
    R1=(lambda y:1+.01*y+beta*y*y/2,lambda y:.01+beta*y);ys=corner(R1,ar)[1]
    R2=(lambda y:np.where(y<ys,R1[0](y),R1[0](ys)+R1[1](ys)*(y-ys)),lambda y:np.where(y<ys,R1[1](y),R1[1](ys)))
    ex=exact(con(0.),R1,B0,ar)
    print(sl,shift,'ys %.2f'%ys,' '.join('%.1e'%(abs(quad(con(0.),R2,B0,ar,n)-ex).max()/beta) for n in (12,16,24,32,48,64,96,128)))
