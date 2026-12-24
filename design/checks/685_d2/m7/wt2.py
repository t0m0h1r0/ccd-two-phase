from wt import *
for N in (8,16,32):
    for con in (0,1):
        v=np.array([norms(N,.5,.5,.25+e/N,con)[1] for e in (1e-1,1e-3,1e-5)])
        print('E4 N',N,'M_T' if con else '拘束なし','列=帽子(最小の小片),弧,先端,遠い点 / 行=ε 1e-1,1e-3,1e-5\n',np.round(v,3),flush=True)
