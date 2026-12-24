import sys;sys.path.insert(0,__file__.rsplit("/",2)[0]+"/q1")
from m1 import *
def th(N,sh,x):
    s=Sp(N,np.arange(N)/N,10);Z=s.space([3]*N);f=lambda y:A(y+sh)+Bf(y+sh)
    c=Z @ (Z.T @ s.load(f));y=(x-sh)%1.;i=np.minimum((y*N).astype(int),N-1);xi=2*(y*N-i)-1
    v=sum(c[i*P+k]*Lg.legval(xi,np.eye(P)[k])*np.sqrt((2*k+1)*N) for k in range(P));return A(x)+Bf(x)-v
x=(np.arange(40000)+.5)/40000;n2=lambda v:np.sqrt((v*v).mean());R=[]
for N in(24,48,96,192):
    h=1/N;d=.35*h*h;s0=.3*h;a,b,c,e=[th(N,t,x) for t in(s0,s0+d/2,s0+d,s0+d/2+.1*h*h)]
    R.append([n2(a),n2(b-a),n2(2*b-a-c),n2(2*e-a-c)])
R=np.array(R)
for j,q in enumerate(("theta","1階","2階","2階・中点を外す")):print(q,*[f"{v:.2e}" for v in R[:,j]],"傾き",*[f"{v:.2f}" for v in np.log2(R[:-1,j]/R[1:,j])])
