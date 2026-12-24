import sys, math; sys.dont_write_bytecode=True
from fractions import Fraction as Q
import sympy as sp
src=open("EXT_A/scratch-ba/a14.py").read().split("L = sp.Matrix")[0].replace("print(","(lambda *a,**k:None)(")
ns={}; exec(src,ns); F=ns["F"]                       # F[p,a]: coefficient of xi^p, node offset a-2 relative to the cell
x=sp.symbols("x"); 
# piece on [t,t+1] (t=-3..2) of phi~(x - 0): cell i with node offset a-2 => x = xi-(a-2), t=-(a-2)
pc={-(a-2):sum(sp.Rational(F[p,a])*x**p for p in range(6)) for a in range(6)}  # in local xi
val=lambda t,xi,d: sp.diff(pc[t],x,d).subs(x,xi) if t in pc else sp.Integer(0)
print("support cells",sorted(pc),"jumps d0,d1,d2",[[val(t,0,d)-val(t-1,1,d) for t in range(-3,4)] for d in (0,1,2)])
J={t:val(t,0,3)-val(t-1,1,3) for t in range(-3,4)}; print("J3",J)
# S(x)=sum_m psi(m) phi~(x-m): jump at x=0 is sum_m psi(m) J_{-m}
print("A1 moments",[sum(sp.Integer(-t)**m*J[t] for t in J)/sp.factorial(m) for m in range(8)])
# A2
n=4; B=[x**2/2, sp.Rational(1,2)+x-x**2, (1-x)**2/2]  # quadratic B-spline pieces on 3 cells
nd=[sp.Rational(k,10) for k in (1,3,5,7,9)]; w=[sp.integrate(sp.prod([(x-b)/(a-b) for b in nd if b!=a]),(x,0,1)) for a in nd]; print("weights",w)
def phi(i,X):
    c=math.floor(X)%n; xi=X-math.floor(X); k=(c-i)%n; return B[k].subs(x,xi) if k<3 else sp.Integer(0)
def mats(shift):   # shift[cell][q]
    P=sp.zeros(n,1); G=sp.zeros(n,n)
    for c in range(n):
        for q in range(5):
            v=sp.Matrix([phi(i,c+nd[q]+shift(c,q)) for i in range(n)]); P+=w[q]*v; G+=w[q]*v*v.T
    return P,G
P0,G0=mats(lambda c,q:0); D=sp.Rational(1,20)
P1,G1=mats(lambda c,q:D); print("uniform: dP",list(P0-P1)); E=G0-G1; print("G+ - G- first row",list(E[0,:]),"E*1",list(E*sp.ones(n,1))); print("eig",{k:v for k,v in E.eigenvals().items()})
# shift varying by cell: rigid shift D_c of the whole tile c (crosses line c+1)
Dc=[sp.Rational(1,20),sp.Rational(1,40),0,0]; P2,G2=mats(lambda c,q:Dc[c]); 
JB=[1,-3,3,-1]; pred=[sum(JB[(c+1-i)%n]*Dc[c]**3/6 for c in range(n) if (c+1-i)%n<4) for i in range(n)]
ex=[sum(sp.integrate((B[(c-i)%n] if (c-i)%n<3 else 0*x),(x,Dc[c],1))+sp.integrate((B[(c+1-i)%n] if (c+1-i)%n<3 else 0*x),(x,0,Dc[c])) for c in range(n)) for i in range(n)]  # exact integral over moved tiles
print("nonuniform: exact over moved tiles - points",[ex[i]-P2[i] for i in range(n)],"pred",pred,"mass",sum(ex)-n,sum(P2)-n)
