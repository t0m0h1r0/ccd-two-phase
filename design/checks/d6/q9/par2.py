import runpy,numpy as np
from fractions import Fraction as F
m=runpy.run_path('par.py'); phi,E=m['phi'],m['E']
def go(name,inn,line,extra):
    outs=[o for o in range(-9,10) if o>max(inn) and abs(line-o)<3]
    def row(d):
        r=[phi(F(line)-j,d) for j in inn]
        for o in outs:
            c=phi(F(line)-o,d); e=E(o,inn); r=[x+c*y for x,y in zip(r,e)]
        return r
    A=np.array([[float(x) for x in r] for r in [row(0),row(1)]+[E(p,inn) for p in extra]]);G=A@A.T;n=np.sqrt(np.diag(G))
    print(name,'norm min eig %.3g'%np.linalg.eigvalsh(G/np.outer(n,n))[0],'raw min eig %.3g'%np.linalg.eigvalsh(G)[0])
i6=lambda t:[t-k for k in range(6)]
go('T_out, E0',i6(-1),0,[0]); go('T_out, E0,E1',i6(-1),0,[0,1]); go('row0 inside, E1',i6(0),0,[1]); go('more layers (12 inner)',i6(-1),0,[0])
# raw rows with inner nodes beyond 6 do not enter
