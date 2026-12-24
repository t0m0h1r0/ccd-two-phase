from r import *
import r
G[12]=np.polynomial.legendre.leggauss(12);G[16]=np.polynomial.legendre.leggauss(16)
def pick(rule,X,Y,n):
  # keep left piece only
  x,y,w=rule(X,Y,n); m=x<X(y); return x[m],y[m],w[m]
for f in(0,.1,.3,1):
  for ru in(N,S):
    T=[];A=[]
    ns=(8,12,24,30)
    for NN in(24,48,96,192):
      d,k=1.8/NN,2*np.pi/NN; X=XC(d,k,.4,f);Y=XC(d,k,.3,f)
      ref=pick(S,X,Y,40); rf=form(*ref); R=[pick(ru,X,Y,n) for n in ns]
      T.append([sup(form(*q),rf) for q in R]); A.append(abs(R[2][2].sum()-ref[2].sum()))
    T=np.array(T); print('phi',f,ru.__name__,*(f"| n={n} "+' '.join(f'{v:.1e}' for v in T[:,j])+' slope '+str(np.round(np.log2(T[:-1,j]/T[1:,j]),1)) for j,n in enumerate(ns)),'area24',f'{max(A):.0e}',flush=True)
