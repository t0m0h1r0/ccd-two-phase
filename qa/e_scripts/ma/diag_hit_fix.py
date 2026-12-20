from ma import *
import math
cf=Cfg(64,steady=True,tiefix=True)
for K in (24,30,31,32,33,34,36,40,47,48,63,64,65,80,96,100,128):
    un,c,ints,d=cf.run(K); E=cf.errors(un,c,ints)['E']
    # does the interface land exactly on a node at some half-step boundary?  position in units of h: alpha0 + n*(U*T/(2K))/h
    sh=cf.T/(2*K)/cf.h; hit=any(abs((0.25+n*sh)-round(0.25+n*sh))<1e-9 for n in range(1,2*K+1))
    print("K=%3d E=%.3e shift/h=%.5f exact-node-hit=%s"%(K,E,sh,hit),flush=True)
