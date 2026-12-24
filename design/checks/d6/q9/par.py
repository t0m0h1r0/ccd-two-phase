from fractions import Fraction as F
from math import comb
import numpy as np
def phi(x,d=0):
    x=F(x);s=F(0)
    for i in range(7):
        t=x-(i-3)
        if t>0:
            c=(-1)**i*comb(6,i)
            s+=c*((t**3/360+t**5/120) if d==0 else (t**2/120+t**4/24))
    return s
print('known', [str(phi(k)) for k in (0,1,2,3,4)], 'sum', sum(phi(F(1,2)+k) for k in range(-4,4)), 'lin', sum(-k*phi(k,1)for k in range(-3,4)))
def E(p,nodes):
    w=[]
    for a in nodes:
        r=F(1)
        for b in nodes:
            if b!=a: r*=F(p-b,a-b)
        w.append(r)
    return w
nd=[-1,-2,-3,-4,-5,-6]
def row(d):
    r=[phi(-j,d) for j in nd]
    for o in (0,1,2):
        c=phi(-o,d); e=E(o,nd); r=[x+c*y for x,y in zip(r,e)]
    return r
rows=[row(0),row(1),E(0,nd)]
A=np.array([[float(x) for x in r] for r in rows]); G=A@A.T
n=np.sqrt(np.diag(G)); C=G/np.outer(n,n)
print(C); print('min eig 3 rows', np.linalg.eigvalsh(C), 'trace only', np.linalg.eigvalsh(C[:2,:2]))
g=[[sum(x*y for x,y in zip(a,b)) for b in rows] for a in rows]
det=g[0][0]*(g[1][1]*g[2][2]-g[1][2]**2)-g[0][1]*(g[0][1]*g[2][2]-g[1][2]*g[0][2])+g[0][2]*(g[0][1]*g[1][2]-g[1][1]*g[0][2])
print('exact det>0', det>0, float(det/(g[0][0]*g[1][1]*g[2][2])))
