from h import *
t=np.array([.13,.7]); a,da=o3.B(t)
print('basis',max(abs(sum(float(PH[j][p])*x**p for p in range(6))-a[i,j]) for i,x in enumerate(t) for j in range(6)), max(abs(sum(float(FL[e][p])*x**p for p in range(6))-o3.flat(da)[i,e]) for i,x in enumerate(t) for e in range(5)))
