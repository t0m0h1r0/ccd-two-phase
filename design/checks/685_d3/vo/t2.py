import sys,time; sys.path[:0]=['../old','../vx','../xt','../pk']
import numpy as np, v1, tile
from v1 import *
N=int(sys.argv[1]); fy=float(sys.argv[2]); r=20.; D=1.8/N; k=2*np.pi/N; c=k*k
ph=Ph((.5,-r+fy),r,True)
v=tile.Vel(1.,1.,k,.7,-0.25,c); t=time.time()
a,b=run_old(ph,(0,-1),2,v,D); print(time.time()-t); print(a); print(b); print(tile.PC,len(v1.RC))
