from ma import *
for a0,K in ((0.25,96),(0.26,96),(0.2500001,96),(0.25,97),(0.26,32),(0.25,32),(0.2501,32)):
    cf=Cfg(64,steady=True,alpha0=a0); un,c,ints,d=cf.run(K); print("a0=%.7f K=%d E=%.3e"%(a0,K,cf.errors(un,c,ints)['E']),flush=True)
