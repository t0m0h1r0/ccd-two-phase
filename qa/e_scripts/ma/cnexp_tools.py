from cnexp import *
cf=CfgExp(32,steady=True,tiefix=True,**CASE); cf0=Cfg(32,steady=True,tiefix=True,**CASE)
ints=cf.ints0; c=cf.init("M2")*1.0+1e-3*np.random.default_rng(1).standard_normal(cf.nd())
# (a) tiny dt: exp step == CN step
for dt in (1e-6,1e-5):
    a=cf.visc(c,ints,dt,0.0,True)[0]; b=cf0.visc(c,ints,dt,0.0,True)[0]
    print("T-a dt=%g: |exp-CN|/|c| = %.2e (O(dt^3 lam^3)) : %s"%(dt,np.abs(a-b).max()/np.abs(c).max(),"PASS" if np.abs(a-b).max()/np.abs(c).max()<1e-7 else "FAIL"))
# (b) free decay (F=0): energy non-increasing, constants preserved
c1=cf.visc(c,ints,1e-3,0.0,False); print("T-b energy E0=%.6e E1=%.6e non-increasing: %s"%(c1[1],c1[2],"PASS" if c1[2]<=c1[1]*(1+1e-12) else "FAIL"))
one=cf.zconst(); o1=cf.visc(one,ints,1e-3,0.0,False)[0]; print("T-c constant preserved: |c-1|max=%.2e : %s"%(np.abs(o1-one).max(),"PASS" if np.abs(o1-one).max()<1e-9 else "FAIL"))
# (d) semigroup: two half steps == one step (no source)
h2=cf.visc(cf.visc(c,ints,5e-4,0.0,False)[0],ints,5e-4,0.0,False)[0]; h1=cf.visc(c,ints,1e-3,0.0,False)[0]
print("T-d semigroup |2x(dt/2)-dt|/|c| = %.2e : %s"%(np.abs(h2-h1).max()/np.abs(c).max(),"PASS" if np.abs(h2-h1).max()/np.abs(c).max()<1e-8 else "FAIL"))
