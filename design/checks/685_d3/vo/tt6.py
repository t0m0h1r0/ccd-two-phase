import sys; sys.argv=['x','0','24']; from v4 import *
for pi in range(4):
    t=time.time(); nm,sg=pick()[pi]; g=Geo(nm); win=[q[0] for q in g.K]; print(nm,'K',len(g.K),'cells',len(g.cells),'near K',sum(dist(g.ph,q)<=3.8 for q in win),'near other',sum(dist(g.ph,q)<=3.8 for q in g.cells if q not in win),'lines',[tuple(round(z,3) for z in lines(g,24,.075,sg,j)) for j in range(8)],'%.0fs'%(time.time()-t),flush=True)
