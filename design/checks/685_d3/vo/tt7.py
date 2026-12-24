import sys; sys.argv=['x','0','24']; from v4 import *; import tile3
g=Geo(PL[1][0]); sg=pick()[0][1]; ph,ct=g.ph,g.ct
for N,j in ((24,3),(24,4),(72,4)):
    D=1.8/N; k=2*np.pi/N; v=tile.Vel(sg[0],sg[1],k,ct[0]+.5,ct[1]+.75,k*k*24/N,None); aw=lines(g,N,D,sg,j); TH=thetas(g,N,D,v,aw)
    for K in ((2,18),(3,19),(4,17),(-4,19)):
        b=not all(ph.full(K[0]+a,K[1]+c) for a in (-1,0,1) for c in (-1,0,1)); o=[]
        for M in (tile3,tile4):
            if M is tile4: tile4.reset()
            r=[M.Tile(ph,K,D,v,sd,b,*TH[False,sd]).rule(N) for sd in ('new','old')]; o.append(epK(r[0],r[1],K))
        print(N,j,K,'eps old cut %.4e  new cut %.4e  ratio-1 %.1e'%(o[0],o[1],o[1]/o[0]-1),'bad',tile4.STAT['bad'],flush=True)
