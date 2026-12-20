# C：D の命題 3 の次元の数えの厳密版（有理数の階数）：Q|_軽・Q⁰|_軽 の次元と余次元（m=1..5）
import sys,io,contextlib,math
sys.path.insert(0,'.')
from fractions import Fraction as F
import sympy as sp
with contextlib.redirect_stdout(io.StringIO()):
    import s202_thin_film_exact as E
E.N=64
Ny=16
cache={}
def phi0_poly(c):
    if c not in cache: cache[c]=E.phi_cell(0,c%64)
    return cache[c]
def dpol(p): return [k*p[k] for k in range(1,len(p))] or [F(0)]
def ev(p,t): return sum(co*t**k for k,co in enumerate(p))
def phi0(u,der=0):
    c=u.numerator//u.denominator; t=u-c
    if c<-3 or c>2: return F(0)
    p=phi0_poly(c)
    for _ in range(der): p=dpol(p)
    return ev(p,t)
def a_k(k,d):
    v=d**k/F(math.factorial(k))
    if k>=2: v-=F(4,15)*d**(k-2)/F(math.factorial(k-2))
    if k>=4: v+=F(17,450)*d**(k-4)/F(math.factorial(k-4))
    return v
def phiring(j,x,der): return sum(phi0(x-j-Ny*m,der) for m in (-1,0,1))
def Psi(k,s,x,der):
    out=F(0)
    for m in (-1,0,1):
        xx=x+Ny*m
        for j in range(int(s//1)-8,int(s//1)+9):
            dj=F(j)-s
            if xx<s and dj>=0: out-=phi0(xx-j,der)*a_k(k,dj)
            elif xx>=s and dj<0: out+=phi0(xx-j,der)*a_k(k,dj)
    return out
s1=F(8)+F(1,4); s2=s1+8
pts=[]
for c in range(Ny):
    cuts=sorted(set([F(0),F(1)]+[((s-c)%Ny) for s in (s1,s2) if 0<((s-c)%Ny)<1]))
    for lo,hi in zip(cuts[:-1],cuts[1:]):
        for q in range(1,8): pts.append(c+lo+(hi-lo)*F(q,8))
isH=lambda x:(s1<=x<s2) or (s1<=x+Ny<s2)
heavy=[i for i,x in enumerate(pts) if isH(x)]; light=[i for i,x in enumerate(pts) if not isH(x)]
n_light=float(Ny-8)
print("N=%d・s1=%s・s2=%s・点 %d（軽 %d・重 %d）"%(Ny,s1,s2,len(pts),len(light),len(heavy)),flush=True)
def cols(m,der):
    C=[[phiring(j,x,der) for x in pts] for j in range(Ny)]
    for s in (s1,s2):
        for k in range(1,m+1): C.append([Psi(k,s,x,der) for x in pts])
    return C
def rk(M): return sp.Matrix(M).rank()
for m in (1,2,3,4,5):
    dV=cols(m,1)                        # 列のリスト（各 len(pts)）
    Q=dV+[[F(1)]*len(pts)]
    A=sp.Matrix([[Q[c][i] for c in range(len(Q))] for i in range(len(pts))])   # 点×列
    dimQ=A.rank()
    QL=A.extract(light,list(range(A.cols))); QH=A.extract(heavy,list(range(A.cols)))
    dimQL=QL.rank()
    N0=QH.nullspace()                                # 重い相で 0 の係数
    dimQ0L=(QL*sp.Matrix.hstack(*N0)).rank() if N0 else 0
    print("m=%d：dim Q*=%d・dim Q|_軽=%d（D：≥n+4=%d）・dim Q⁰|_軽=%d（D：≤n−6+2m=%d）・余次元 %d（D：≥2(5−m)=%d）"%(m,dimQ,dimQL,8+4,dimQ0L,8-6+2*m,dimQL-dimQ0L,2*(5-m)),flush=True)
