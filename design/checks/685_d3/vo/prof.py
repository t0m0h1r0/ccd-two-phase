import sys; sys.argv=['x']; import cProfile,pstats; from v2 import *; import th,tile4
P=pick()[0]; ph=PL[1][1]; _,_,v,D=one(P,24,.75,'fold1'); M={sd:th.make(ph,v,D,1.,2.,sd) for sd in ('new','old')}
def go():
    for K in ((2,18),(4,18)):
        for sd in ('new','old'): tile4.Tile(ph,K,D,v,sd,False,*M[sd][:2]).rule(24)
c=cProfile.Profile(); c.runcall(go); pstats.Stats(c).sort_stats('cumtime').print_stats(26)
