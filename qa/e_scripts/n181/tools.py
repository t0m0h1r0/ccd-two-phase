"""known-answer rows (run alone, read summary first). exact rational arithmetic."""
from impl import *
import time
res=[]
def row(name,ok,detail): res.append((name,ok,detail)); print(("PASS " if ok else "FAIL ")+name+" : "+detail,flush=True)
ex=True
ops=ring(ex)
# K3: library-form relations A[P;Z]=BQ, A[I;L]=FQ (ring, exact)
I=ops['I']
lhs=ops['A'] @ np.vstack([ops['P'],ops['Z']]); rhs=ops['B'] @ ops['Q']
row("K3a A[P;Z]=BQ",absmax(lhs-rhs)==0,"max|diff|=%s"%absmax(lhs-rhs))
lhs=ops['A'] @ np.vstack([I,ops['L']]); rhs=ops['F'] @ ops['Q']
row("K3b A[I;L]=FQ",absmax(lhs-rhs)==0,"max|diff|=%s"%absmax(lhs-rhs))
# Q stencil
q=ops['Q'][0]; ok=all(q[(k)%N]==Fr(v,90) for k,v in zip(range(-2,3),(1,20,48,20,1)))
row("K3c Q=(1,20,48,20,1)/90",ok,"")
# K1: uniform density -> E=0 and R=0
t1=Fr(1,2);t2=Fr(1,2)
import impl
sv=(impl.RHO_H,)
# uniform-density control via Hmat copy
def uniform_E():
    Hu=zeros((N,N),ex)
    for i in range(N): Hu[i,i]=Fr(7)
    Q,P=ops['Q'],ops['P']; K0=Q @ Hu @ P
    return absmax(0*Hu-K0-K0.T)
row("K1 uniform rho: E=0",uniform_E()==0,"max|E|=%s"%uniform_E())
# K4: note's 4x4 moment table  W^T E0 W/Drho (T=0, interface-1 block only)
for (t,) in ((Fr(1,2),),(Fr(1,8),),(Fr(1,3),)):
    b=build(ops,t,Fr(1,2),ex,withT=False,withR=False)
    nodes,W4=Wblock(C1,ex,deg=3)
    Eb=b['E'][np.ix_(nodes,nodes)]
    tab=(W4.T @ Eb @ W4)/DRHO
    s=Fr(1,2)-t
    ref=np.array([[0,s,Fr(1,6),0],[s,Fr(1,6),0,Fr(-1,30)],[Fr(1,6),0,Fr(-1,30),0],[0,Fr(-1,30),0,Fr(1,50)]],dtype=object)
    row("K4 note moment table t=%s"%t,absmax(tab-ref)==0,"max|diff|=%s"%absmax(tab-ref))
# K2: W2^T E_Gamma W2 = 0 for both interfaces (separately, each at its own block), several t
bad=[]
for t1,t2 in ((Fr(1,2),Fr(1,2)),(Fr(1,8),Fr(1,8)),(Fr(1,2),Fr(1,8)),(Fr(1,8),Fr(1,2)),(Fr(1,3),Fr(2,3))):
    b=build(ops,t1,t2,ex,withT=True,withR=False)
    for cut in (C1,C2):
        nodes,W=Wblock(cut,ex)
        v=absmax(W.T @ b['E'][np.ix_(nodes,nodes)] @ W)
        if v!=0: bad.append((t1,t2,cut,v))
row("K2 W2^T E_Gamma W2=0 (both interfaces)",not bad,"nonzero cases=%s"%bad)
# support: E zero outside blocks
b=build(ops,Fr(1,8),Fr(1,2),ex,withT=True,withR=False)
out=b['E'].copy(); out[b['inside']]=Fr(0)
row("K5 E supported inside blocks",absmax(out)==0,"max outside=%s"%absmax(out))
# K6: M symmetric positive (float eig) at the four configs
for t1,t2 in ((Fr(1,2),Fr(1,2)),(Fr(1,8),Fr(1,8)),(Fr(1,2),Fr(1,8)),(Fr(1,8),Fr(1,2))):
    Hf=np.array(Hmat(t1,t2,True).astype(float))
    sym=np.abs(Hf-Hf.T).max(); ev=np.linalg.eigvalsh((Hf+Hf.T)/2)
    row("K6 H symmetric,SPD t=(%s,%s)"%(t1,t2),sym==0 and ev.min()>0,"asym=%.1e eigmin=%.3e eigmax=%.3e"%(sym,ev.min(),ev.max()))
# K7: float implementation == exact (float build) for K+K^T-Mdot
bf=build(ring(False),0.5,0.125,False); be=build(ops,Fr(1,2),Fr(1,8),True)
d=np.abs(bf['R']-np.array(be['R'].astype(float))).max(); sc=np.abs(np.array(be['R'].astype(float))).max()
row("K7 float R == exact R",d<=1e-12*sc,"max|diff|=%.2e scale=%.2e"%(d,sc))
print("SUMMARY: %d rows, %d FAIL"%(len(res),sum(1 for r in res if not r[1])))
