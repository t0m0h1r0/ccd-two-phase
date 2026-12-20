"""E: minimal independent implementation of note 181 sec.1/9 (ring N=32, 2 interfaces, rho ratio 1e3).
Scheme: CCD-derived operator (z-coordinate semi-discrete, corrected coupled 2 rows). NOT the plain 2-unknown CCD solve.
modes: --tools (known-answer rows only)  --main"""
import sys, itertools, json
from fractions import Fraction as Fr
import numpy as np, sympy as sp

N=32; C1=8; C2=24; BH=8          # cut nodes, block half width
RHO_L=1; RHO_H=1000; DRHO=RHO_H-RHO_L

# ---------- generic linear algebra (float or Fraction object arrays)
def isobj(a): return a.dtype==object
def solve(A,B):
    if not isobj(A) and not isobj(B): return np.linalg.solve(A,B)
    A=A.copy(); B=B.copy(); n=A.shape[0]; vec=(B.ndim==1)
    if vec: B=B.reshape(-1,1)
    for k in range(n):
        p=next(i for i in range(k,n) if A[i,k]!=0)
        if p!=k: A[[k,p]]=A[[p,k]]; B[[k,p]]=B[[p,k]]
        piv=A[k,k]
        for i in range(k+1,n):
            f=A[i,k]/piv
            if f!=0: A[i,k:]-=f*A[k,k:]; B[i]-=f*B[k]
    X=np.empty_like(B)
    for k in range(n-1,-1,-1):
        X[k]=(B[k]-A[k,k+1:] @ X[k+1:])/A[k,k]
    return X[:,0] if vec else X
def eye(n,ex): 
    I=np.zeros((n,n),dtype=object if ex else float)
    for i in range(n): I[i,i]=Fr(1) if ex else 1.0
    return I
def zeros(shape,ex): 
    Z=np.empty(shape,dtype=object) if ex else np.zeros(shape)
    if ex: Z[...]=Fr(0)
    return Z
def num(x,ex): return Fr(x) if ex else float(x)

# ---------- CCD ring operators
def ring(ex):
    I=eye(N,ex); S=zeros((N,N),ex)
    for i in range(N): S[i,(i+1)%N]=num(1,ex)
    Si=S.T.copy()
    h=num(1,ex)/2
    C=(S+Si)*h; D=(S-Si)*h
    Q=(2*(C @ C)+20*C+23*I)*(num(1,ex)/45)
    P=(D @ (C+4*I))*(num(1,ex)/5)
    Z=((C-I) @ (19*I+11*C))*(num(1,ex)/15)
    A=np.block([[I+C*(num(7,ex)/8), -D*(num(1,ex)/8)],
                [D*(num(9,ex)/4), I-C*(num(1,ex)/4)]]) 
    Bm=np.vstack([D*(num(15,ex)/8), 6*(C-I)])
    L=-(num(2,ex)/15)*((14*I+C) @ D)
    F=np.vstack([(4*I+C) @ (I*(num(3,ex)/8)), D*(num(3,ex)/4)])
    return dict(I=I,S=S,C=C,D=D,Q=Q,P=P,Z=Z,A=A,B=Bm,L=L,F=F)

# ---------- T(t) from note 181 sec.1 (3-point non-diagonal metric)
tt=sp.symbols('t')
m=[0, tt*(1-tt)/2, tt*(1-tt)*(1-2*tt)/6, -tt**2*(1-tt)**2/4, tt*(tt-1)*(2*tt-1)*(3*tt**2-3*tt-1)/30]
Cm=sp.Matrix([[m[0],m[1],m[2]],[m[1],m[2],m[3]],[m[2],m[3],m[4]]])
Vm=sp.Matrix([[1,0,0],[1,1,1],[1,2,4]])
Tsym=sp.simplify(Vm.inv().T*Cm*Vm.inv())
dTsym=Tsym.diff(tt)
fT=sp.lambdify(tt,Tsym,'numpy'); fdT=sp.lambdify(tt,dTsym,'numpy')
def Tnum(t,ex,d=False):
    if ex:
        Mx=(dTsym if d else Tsym).subs(tt,sp.Rational(t.numerator,t.denominator))
        return np.array([[Fr(int(sp.Rational(Mx[i,j]).p),int(sp.Rational(Mx[i,j]).q)) for j in range(3)] for i in range(3)],dtype=object)
    return np.array((fdT if d else fT)(float(t)),dtype=float)

def cells(cut,dirn): return [(cut+dirn*k)%N for k in range(3)]   # dirn=+1 heavy on right (interface1), -1 heavy on left (interface2)
def Hmat(t1,t2,ex,withT=True):
    H=zeros((N,N),ex)
    for i in range(N): H[i,i]=num(RHO_L,ex)
    # heavy cells 9..23 ; cut cells C1 (heavy right), C2 (heavy left)
    for i in range(C1+1,C2): H[i,i]=num(RHO_H,ex)
    H[C1,C1]=num(RHO_L,ex)+num(DRHO,ex)*t1
    H[C2,C2]=num(RHO_L,ex)+num(DRHO,ex)*t2
    if withT:
        for cut,dirn,t in ((C1,1,t1),(C2,-1,t2)):
            T=Tnum(t,ex); cl=cells(cut,dirn)
            for a in range(3):
                for b in range(3): H[cl[a],cl[b]]+=num(DRHO,ex)*T[a,b]
    return H
def Hdot(t1,t2,ex,withT=True):
    # dt1/dtau=-1 (heavy fraction of interface 1 cut cell falls), dt2/dtau=+1  (both interfaces move right with U=1)
    H=zeros((N,N),ex)
    H[C1,C1]+=-num(DRHO,ex); H[C2,C2]+=num(DRHO,ex)
    if withT:
        for cut,dirn,t,sg in ((C1,1,t1,-1),(C2,-1,t2,+1)):
            dT=Tnum(t,ex,d=True); cl=cells(cut,dirn)
            for a in range(3):
                for b in range(3): H[cl[a],cl[b]]+=num(DRHO,ex)*sg*dT[a,b]
    return H

def Wblock(cut,ex,deg=2):
    nodes=[(cut+k)%N for k in range(-BH,BH+1)]; xs=[num(k,ex) for k in range(-BH,BH+1)]
    cols=[[num(1,ex)]*len(xs), xs, [x*x-num(8,ex)/15 for x in xs]]
    if deg>=3: cols.append([x**3-num(8,ex)/5*x for x in xs])
    return nodes, np.array(cols,dtype=object if ex else float).T
def proj(W,ex):
    G=W.T @ W
    return W @ solve(G,W.T)

def build(ops,t1,t2,ex,withT=True,withR=True):
    Q,P=ops['Q'],ops['P']
    H=Hmat(t1,t2,ex,withT); Hd=Hdot(t1,t2,ex,withT)
    M=Q @ H @ Q; Md=Q @ Hd @ Q; K0=Q @ H @ P
    E=Md-K0-K0.T
    R=zeros((N,N),ex); inside=np.zeros((N,N),bool)
    for cut in (C1,C2):
        nodes,W=Wblock(cut,ex)
        Eb=E[np.ix_(nodes,nodes)]; Pi=proj(W,ex)
        Rb=(Eb+Pi @ Eb-Eb @ Pi)*(num(1,ex)/2)
        if withR:
            for a,i in enumerate(nodes):
                for b,j in enumerate(nodes): R[i,j]+=Rb[a,b]
        for i in nodes:
            for j in nodes: inside[i,j]=True
    return dict(H=H,Hd=Hd,M=M,Md=Md,K0=K0,E=E,R=R,inside=inside)

def absmax(X): return max(abs(float(x)) for x in np.ravel(X)) if X.size else 0.0
def zmax(X,ex): return absmax(X)
