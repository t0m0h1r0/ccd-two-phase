import sys; sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','gal'))
from galmp import *
import numpy as np
ok=True
def row(n,c,d):
    global ok; ok&=bool(c); print(("PASS " if c else "FAIL ")+n+" : "+d,flush=True)
N=32
V=VGm(N,3,"0.25")
# R1 ring kernels vs double ring D
from gal import VG
Vd=VG(N,3,(0.25/N,0.25/N+0.5))
dmax=0
for e in (0,5,31):
    for tt in (0.3,0.77):
        P,dP=V.point(e,mp.mpf(tt)); x=(e+tt)/N
        Pd,dPd=Vd.eval(np.array([x]))
        dmax=max(dmax,max(abs(float(P[i])-Pd[0,i]) for i in range(V.nd)),max(abs(float(dP[i])-dPd[0,i]) for i in range(V.nd))/ (1.0))
row("R1 mp Phi,dPhi equal double gal.py (max abs diff, 6 pts)",dmax<=1e-10,"%.2e"%dmax)
# R2 constant function: sum of CCD columns = 1, derivative 0
P,dP=V.point(7,mp.mpf('0.4')); s=sum(P[:N]); ds=sum(dP[:N])
row("R2 sum phi_j = 1 and sum dphi_j = 0 (mp)",abs(s-1)<mp.mpf(10)**-30 and abs(ds)<mp.mpf(10)**-25,"%s %s"%(mp.nstr(s-1,3),mp.nstr(ds,3)))
# R3 stiffness null on constants: K*1 = 0 and symmetric (small N=16)
E,uh,ue,K,rowc=solve_test1(16)
one=[mp.mpf(1)]*16+[mp.mpf(0)]*6
K1=max(abs(sum(K[i][j]*one[j] for j in range(22))) for i in range(22))
asym=max(abs(K[i][j]-K[j][i]) for i in range(22) for j in range(22))
row("R3 K*1=0, K symmetric (mp N=16)",K1<mp.mpf(10)**-30 and asym<mp.mpf(10)**-30,"K1=%s asym=%s"%(mp.nstr(K1,3),mp.nstr(asym,3)))
# R4 precision independence at N=16: dps 40 vs 60
E40=E; setdps(60); E60,*_=solve_test1(16); setdps(40)
row("R4 E at dps40 vs dps60 (N=16) agree",abs(E40-E60)<=mp.mpf(10)**-30*max(1,1),"E40=%s E60=%s"%(mp.nstr(E40,5),mp.nstr(E60,5)))
print("ALL PASS" if ok else "SOME FAIL")
