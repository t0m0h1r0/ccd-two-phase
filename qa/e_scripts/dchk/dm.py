"""E: independent small-matrix check of D's first answer (#482 7878822189 sec.6): pair S (V_y*) / T (Q_y*) with m=5 phase-wise interface functions vs m<=4 columns.
Own implementation, h=1 units, mpmath. Not D's code (never opened)."""
import mpmath as mp, itertools
from math import factorial
mp.mp.dps=60
QS=[mp.mpf(v)/90 for v in (1,20,48,20,1)]
Z1S=[mp.mpf(-1)/20,mp.mpf(-2)/5,mp.mpf(0),mp.mpf(2)/5,mp.mpf(1)/20]
Z2S=[mp.mpf(11)/60,mp.mpf(4)/15,mp.mpf(-9)/10,mp.mpf(4)/15,mp.mpf(11)/60]
def Hm(t): return [1-10*t**3+15*t**4-6*t**5, t-6*t**3+8*t**4-3*t**5, t**2/2-mp.mpf(3)/2*t**3+mp.mpf(3)/2*t**4-t**5/2, 10*t**3-15*t**4+6*t**5, -4*t**3+7*t**4-3*t**5, t**3/2-t**4+t**5/2]
def dHm(t): return [-30*t**2+60*t**3-30*t**4, 1-18*t**2+32*t**3-15*t**4, t-mp.mpf(9)/2*t**2+6*t**3-mp.mpf(5)/2*t**4, 30*t**2-60*t**3+30*t**4, -12*t**2+28*t**3-15*t**4, mp.mpf(3)/2*t**2-4*t**3+mp.mpf(5)/2*t**4]
def a_k(k,d):
    v=d**k/factorial(k)
    if k>=2: v-=mp.mpf(4)/15*d**(k-2)/factorial(k-2)
    if k>=4: v+=mp.mpf(17)/450*d**(k-4)/factorial(k-4)
    return v
def ring_kernels(N):
    """periodic CCD interior rows (library) -> z1=h u', z2=h^2 u'' from nodal u (h=1 units): c1[d],c2[d] with d=(e-j) mod N"""
    g1=[];g2=[]
    for k in range(N):
        th=2*mp.pi*k/N; c=mp.cos(th); s=mp.sin(th); I=mp.mpc(0,1)
        a11=1+7*c/8; a12=-I*s/8; a21=9*I*s/4; a22=1-c/4; r1=15*I*s/8; r2=6*(c-1); det=a11*a22-a12*a21
        g1.append((r1*a22-a12*r2)/det); g2.append((a11*r2-a21*r1)/det)
    c1=[sum(g1[k]*mp.expjpi(2*mp.mpf(k)*d/N) for k in range(N)).real/N for d in range(N)]
    c2=[sum(g2[k]*mp.expjpi(2*mp.mpf(k)*d/N) for k in range(N)).real/N for d in range(N)]
    return c1,c2
class Space:
    """V = S + span{Psi_k at each interface, k=1..m}; h=1, period N. s: interface positions (mp, in [0,N)). nodal basis phi_j (CCD jets, quintic Hermite), Psi=direct chi-hat"""
    def __init__(self,N,s,m,ker=None):
        self.N=N;self.s=[mp.mpf(x) for x in s];self.m=m;self.nd=N+m*len(s);self.ker=ker or ring_kernels(N)
    def point(self,e,t):
        """cell e, local t in [0,1): value and d/dy lists"""
        N=self.N; c1,c2=self.ker; H=Hm(t); dH=dHm(t)
        P=[mp.mpf(0)]*self.nd; dP=[mp.mpf(0)]*self.nd
        for j in range(N):
            d0=(e-j)%N; d1=(e+1-j)%N
            P[j]=H[1]*c1[d0]+H[2]*c2[d0]+H[4]*c1[d1]+H[5]*c2[d1]; dP[j]=dH[1]*c1[d0]+dH[2]*c2[d0]+dH[4]*c1[d1]+dH[5]*c2[d1]
        P[e%N]+=H[0]; dP[e%N]+=dH[0]; P[(e+1)%N]+=H[3]; dP[(e+1)%N]+=dH[3]
        y=e+t; col=N
        for s in self.s:
            kc=int(mp.floor(s))%N; support=[(kc+d)%N for d in range(-2,3)]
            for k in range(1,self.m+1):
                if e in support:
                    def dat(j):
                        cs=[]
                        for off in range(-2,3):
                            ii=j+off; dist=((ii-s+mp.mpf(N)/2)%N)-mp.mpf(N)/2      # signed distance node->s ; strictly right of s => included
                            cs.append(a_k(k,dist) if dist>0 else mp.mpf(0))
                        return (sum(q*c for q,c in zip(QS,cs)),sum(q*c for q,c in zip(Z1S,cs)),sum(q*c for q,c in zip(Z2S,cs)))
                    A=dat(e); B=dat((e+1))
                    herm=H[0]*A[0]+H[1]*A[1]+H[2]*A[2]+H[3]*B[0]+H[4]*B[1]+H[5]*B[2]
                    dherm=dH[0]*A[0]+dH[1]*A[1]+dH[2]*A[2]+dH[3]*B[0]+dH[4]*B[1]+dH[5]*B[2]
                    dx=(y-s)%N
                    Tt=dx**k/factorial(k) if dx<mp.mpf(N)/2 else mp.mpf(0); dTt=dx**(k-1)/factorial(k-1) if dx<mp.mpf(N)/2 else mp.mpf(0)
                    P[col]=Tt-herm; dP[col]=dTt-dherm
                col+=1
        return P,dP
def gauss(n=8):
    import numpy as np
    x,w=np.polynomial.legendre.leggauss(n); xs=[];ws=[]
    for xi,wi in zip(x,w):
        r=mp.mpf(float(xi))
        for _ in range(8):
            p=mp.legendre(n,r); dp=n*(r*p-mp.legendre(n-1,r))/(r*r-1); r=r-p/dp
        dp=n*(r*mp.legendre(n,r)-mp.legendre(n-1,r))/(r*r-1); xs.append((r+1)/2); ws.append(1/((1-r*r)*dp*dp))
    return xs,ws
GX,GW=gauss(8)
def rho_at(y,s1,s2,N,r):
    return mp.mpf(r) if ((y-s1)%N)<((s2-s1)%N) else mp.mpf(1)
def tables(sp,r,s1,s2,qsel):
    """returns dict of matrices (lists) on the basis of V (nd) : Mv=int rho v v, and for Q basis (built from dP columns + constant): ... computed lazily in assemble"""
    pass

# ---------------- assembly
def intervals(N,s):
    pts=sorted(set([mp.mpf(j) for j in range(N)]+[x%N for x in s]))+[mp.mpf(N)]
    return [(a,b) for a,b in zip(pts[:-1],pts[1:]) if b-a>mp.mpf(10)**(-mp.mp.dps+10)]
def region_mats(N,s1,s2,m):
    """regions: light (rho=1) and heavy ((s1,s2) wrap). returns dict with V-gram, Q-gram, C for each region, plus basis counts.
       Q columns = dP (all V columns) + constant (as raw columns); V columns = P."""
    sp=Space(N,[s1,s2],m); nd=sp.nd; nq=nd+1
    R={reg:dict(Mv=mp.zeros(nd,nd),Mq=mp.zeros(nq,nq),C=mp.zeros(nq,nd),Kv=mp.zeros(nd,nd)) for reg in ("L","H")}
    cache={}
    for a,b in intervals(N,[s1,s2]):
        e=int(mp.floor(a)); mid=(a+b)/2; reg="H" if ((mid-s1)%N)<((s2-s1)%N) else "L"
        for x,w in zip(GX,GW):
            y=a+(b-a)*x; ww=w*(b-a); t=y-e
            P,dP=sp.point(e,t); q=dP+[mp.mpf(1)]
            Pm=mp.matrix(P); dPm=mp.matrix(dP); qm=mp.matrix(q)
            R[reg]['Mv']+=ww*Pm*Pm.T; R[reg]['Mq']+=ww*qm*qm.T; R[reg]['C']+=ww*qm*dPm.T; R[reg]['Kv']+=ww*dPm*dPm.T
    return sp,R
def kh2_table(Nx,modes):
    """k_h^2=kappa/g for x-space S_x (nodal CCD basis), mode index mm: k=2 pi mm/Nx (h=1)"""
    ker=ring_kernels(Nx); sp=Space(Nx,[],0,ker); out={}
    acc={mm:[mp.mpf(0)]*2 for mm in modes}
    for e in range(Nx):
        for x,w in zip(GX,GW):
            P,dP=sp.point(e,x)
            for mm in modes:
                th=2*mp.pi*mm/Nx
                re=sum(mp.cos(th*j)*P[j] for j in range(Nx)); im=sum(mp.sin(th*j)*P[j] for j in range(Nx))
                dre=sum(mp.cos(th*j)*dP[j] for j in range(Nx)); dim_=sum(mp.sin(th*j)*dP[j] for j in range(Nx))
                acc[mm][0]+=w*(re*re+im*im); acc[mm][1]+=w*(dre*dre+dim_*dim_)
    return {mm:(acc[mm][1]/acc[mm][0], (2*mp.pi*mm/Nx)**2) for mm in modes}   # (k_h^2, k^2)
def orth_basis(Mq0,tol=mp.mpf(10)**-35):
    """eigendecompose plain Q Gram (raw columns, dependent): return transform T (nraw x nq) with T^T Mq0 T = I, nq=rank"""
    ev,Ev=mp.eigsy(Mq0); mx=max(ev)
    keep=[i for i in range(len(ev)) if ev[i]>tol*mx]
    T=mp.zeros(Mq0.rows,len(keep))
    for c,i in enumerate(keep):
        for r in range(Mq0.rows): T[r,c]=Ev[r,i]/mp.sqrt(ev[i])
    return T,len(keep),sorted([ev[i] for i in range(len(ev))])[:6]
def geneig_min(A,B):
    """smallest generalized eigenvalues of A x = lam B x (A sym, B SPD), via Cholesky"""
    L=mp.cholesky(B); Li=mp.inverse(L); Ct=Li*A*Li.T; Ct=(Ct+Ct.T)/2
    ev=mp.eigsy(Ct,eigvals_only=True); return sorted(ev)
def run_config(N,theta,m,rs,kmodes,Nx=16,width=8):
    s1=mp.mpf(4)+mp.mpf(theta); s2=s1+(width if N==16 else width-1)
    sp,R=region_mats(N,s1,s2,m)
    out={}
    Mq0=R['L']['Mq']+R['H']['Mq']; T,nq,smallev=orth_basis(Mq0)
    out['dimV']=sp.nd; out['dimQ']=nq
    khs=kh2_table(Nx,kmodes)
    for r in rs:
        r=mp.mpf(r)
        Mv=R['L']['Mv']+r*R['H']['Mv']; Mu=T.T*(R['L']['Mq']+r*R['H']['Mq'])*T; G=T.T*(R['L']['Mq']+R['H']['Mq']/r)*T
        C=T.T*(R['L']['C']+R['H']['C']); Sy=C*mp.inverse(Mv)*C.T; Sy=(Sy+Sy.T)/2
        Mui=mp.inverse(Mu); clos=max(abs(x) for x in (G*Mu-mp.eye(nq))) 
        rec=dict(closure=clos)
        # k=0: kernel dim of C^T  (q with C^T q... ) = nq - rank(C)
        sv=mp.svd_r(C,compute_uv=False); mx=max(sv); rec['kernel_k0']=sum(1 for x in sv if x<mp.mpf(10)**-30*mx)+max(0,nq-len(sv))
        for mm,(kh,k2) in khs.items():
            lam=geneig_min(kh*Mui+Sy,G)
            rec[mm]=dict(lam_min=lam[0],ratio=lam[0]/kh,kh=kh,k2=k2)
        # k=0 positive eigenvalues of (Sy,G)
        mu=geneig_min(Sy,G); rec['mu']=[x for x in mu if x>mp.mpf(10)**-30][:3]
        out[str(r)]=rec
    return out
