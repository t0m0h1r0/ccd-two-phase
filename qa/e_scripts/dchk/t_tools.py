from dm import *
import sys
mp.mp.dps=60
ok=True
def row(n,c,d):
    global ok; ok&=bool(c); print(("PASS " if c else "FAIL ")+n+" : "+d,flush=True)
N=16
# (1) continuity of P, dP across nodes and C2 of nodal/Psi columns (away from interface)
sp=Space(N,[mp.mpf(4)+mp.mpf(1)/4,mp.mpf(12)+mp.mpf(1)/4],5)
mx0=mx1=mx2=0
for e in (1,7,9):
    Pa,dPa=sp.point(e,mp.mpf(1)-mp.mpf(10)**-30); Pb,dPb=sp.point(e+1,mp.mpf(0))
    mx0=max(mx0,max(abs(a-b) for a,b in zip(Pa,Pb))); mx1=max(mx1,max(abs(a-b) for a,b in zip(dPa,dPb)))
row("T1 V basis continuous (value) and C1 across nodes (cells away from interface)",mx0<mp.mpf(10)**-25 and mx1<mp.mpf(10)**-25,"%s %s"%(mp.nstr(mx0,3),mp.nstr(mx1,3)))
# (2) Psi_k jump of k-th derivative = 1 at s : check k=1 (value cont, deriv jump 1)
s=mp.mpf(4)+mp.mpf(1)/4; e=4; eps=mp.mpf(10)**-25
Pl,dPl=sp.point(e,(s-e)-eps); Pr,dPr=sp.point(e,(s-e)+eps)
col=N+0  # Psi_1 at s1
row("T2 Psi_1: value continuous, derivative jump = 1 at s1",abs(Pr[col]-Pl[col])<mp.mpf(10)**-20 and abs((dPr[col]-dPl[col])-1)<mp.mpf(10)**-20,"%s %s"%(mp.nstr(Pr[col]-Pl[col],3),mp.nstr(dPr[col]-dPl[col]-1,3)))
# (3) localisation: Psi_k vanishes outside 5 cells (k=1..5) at points far away
far=max(abs(sp.point(1,mp.mpf('0.37'))[0][N+i]) for i in range(5))   # cell 1: 3 cells from s=4.25 (kc=4: support 2..6): cell 1 outside
far2=max(abs(sp.point(9,mp.mpf('0.37'))[0][N+i]) for i in range(5))
row("T3 Psi_k (k=1..5) at s1 vanish outside 5 cells (cells 1 and 9)",far<mp.mpf(10)**-30 and far2<mp.mpf(10)**-30,"%s %s"%(mp.nstr(far,3),mp.nstr(far2,3)))
# (4) polynomial reproduction: sum phi_j =1 ; sum x_j phi_j = y-ish  -> check sum=1, sum of derivs=0
P,dP=sp.point(7,mp.mpf('0.41')); row("T4 sum phi_j=1, sum dphi_j=0",abs(sum(P[:N])-1)<mp.mpf(10)**-50 and abs(sum(dP[:N]))<mp.mpf(10)**-45,"%s %s"%(mp.nstr(sum(P[:N])-1,3),mp.nstr(sum(dP[:N]),3)))
# (5) no-interface pair: S,T: lambda_min/k_h^2 = 1 ; k_h^2>=k^2
Nx=16; kh=kh2_table(Nx,[1,8]); 
sp0=Space(N,[],0)
Rm=None
print("k_h^2/k^2:",{mm:mp.nstr(v[0]/v[1],12) for mm,v in kh.items()})
row("T5 k_h^2 >= k^2 (k=1,8)",all(v[0]>=v[1]*(1-mp.mpf(10)**-30) for v in kh.values()),"")
print("ALL PASS" if ok else "SOME FAIL")
# (3b) localisation edge: Psi_k continuous (value=0, C2) at the support edges (nodes 2 and 7 for s1=4.25)
for e in (1,6):
    Pa,dPa=sp.point(e,mp.mpf(1)-mp.mpf(10)**-30); Pb,dPb=sp.point(e+1,mp.mpf(0))
    m_=max(abs(a-b) for a,b in zip(Pa[N:N+5],Pb[N:N+5])); m1=max(abs(a-b) for a,b in zip(dPa[N:N+5],dPb[N:N+5]))
    row("T3b Psi_1..5 (s1=4.25) continuous at support edge node %d (value, derivative)"%(e+1),m_<mp.mpf(10)**-25 and m1<mp.mpf(10)**-25,"%s %s | values both sides %s %s"%(mp.nstr(m_,3),mp.nstr(m1,3),mp.nstr(max(abs(x) for x in Pa[N:N+5]),3),mp.nstr(max(abs(x) for x in Pb[N:N+5]),3)))
print("ALL PASS" if ok else "SOME FAIL")
