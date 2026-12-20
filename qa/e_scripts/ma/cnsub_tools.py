from cnsub import *
cf1=mk(32,1); cf16=mk(32,16); cf64=mk(32,64); ints=cf1.ints0; c=cf1.init("M2")
# (a) m=1 == plain CN (Cfg.visc)
base=Cfg(32,steady=True,tiefix=True,**CASE)
a=cf1.visc(c,ints,1e-3,0.0,True)[0]; b=base.visc(c,ints,1e-3,0.0,True)[0]
print("T-a m=1 == Cfg CN: %.2e : %s"%(np.abs(a-b).max(),"PASS" if np.abs(a-b).max()<1e-12 else "FAIL"))
# (b) m-convergence of the sub-stepped CN at dt=1e-3 (smooth state): 16 vs 64 close; 1 vs 64 farther
x1=cf1.visc(c,ints,1e-3,0.0,True)[0]; x16=cf16.visc(c,ints,1e-3,0.0,True)[0]; x64=cf64.visc(c,ints,1e-3,0.0,True)[0]
e1=np.abs(x1-x64).max(); e16=np.abs(x16-x64).max(); print("T-b |m1-m64|=%.2e |m16-m64|=%.2e ratio %.1f (CN 2nd order: expect ~ (1-1/256)/(1/16-1/64)^... >10) : %s"%(e1,e16,e1/e16,"PASS" if e1/e16>10 else "FAIL"))
# (c) energy non-increasing (F=0), constants preserved
r=cf16.visc(c,ints,1e-3,0.0,False); print("T-c energy %.6e -> %.6e : %s"%(r[1],r[2],"PASS" if r[2]<=r[1]*(1+1e-12) else "FAIL"))
one=cf16.zconst(); o=cf16.visc(one,ints,1e-3,0.0,False)[0]; print("T-d constant preserved %.2e : %s"%(np.abs(o-one).max(),"PASS" if np.abs(o-one).max()<1e-9 else "FAIL"))
