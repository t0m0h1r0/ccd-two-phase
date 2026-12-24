import sys; sys.path.insert(0,"EXT_A/scratch-ba")
import numpy as np, sympy as sp
src=open("EXT_A/scratch-ba/a14.py").read().split("L = sp.Matrix")[0].replace("print(","(lambda *a,**k:None)("); ns={}; exec(src,ns); F=ns["F"]
x=sp.symbols("x"); pc={-(a-2):sum(sp.Rational(F[p,a])*x**p for p in range(6)) for a in range(6)}   # piece on [t,t+1], local
I=lambda t,a,b: sp.integrate(pc[t],(x,a,b)) if t in pc else sp.Integer(0)
H=sp.Rational(1,2); node={k:I(k,0,1) for k in range(-3,3)}; half={k:I(k-1,H,1)+I(k,0,H) for k in range(-3,4)}
gram={k:sum(sp.integrate(pc[t]*pc[t-k],(x,0,1)) for t in pc if t-k in pc) for k in range(-5,6)}
print("half b_k",half,"\ngram",gram)
th=np.linspace(0,np.pi,20001); sy=lambda d,s=0: sum(float(v)*np.cos((k+s)*th) for k,v in d.items())
A,B,G=sy(node,.5),sy(half),sy(gram); print("S1 node at pi",sum(v*sp.cos(sp.pi*(k+H)) for k,v in node.items())); print("S2 min half",B.min(),th[B.argmin()]/np.pi,"at pi",sum(v*(-1)**k for k,v in half.items())); print("S3 min gram",G.min(),th[G.argmin()]/np.pi)
print("half diag dominance: b0 - sum|bk|",half[0]-sum(abs(v) for k,v in half.items() if k))
# Fourier transform of phi~ and moments
g,w=np.polynomial.legendre.leggauss(40); g=(g+1)/2; w=w/2; P={t:np.poly1d([float(c) for c in sp.Poly(pc[t],x).all_coeffs()]) for t in pc}
def mom(f,d=0): return sum((w*(P[t].deriv(d) if d else P[t])(g)*f(t+g)).sum() for t in P)
hat=lambda om: mom(lambda s:np.cos(om*s))
print("phihat(2pi),(4pi)",hat(2*np.pi),hat(4*np.pi))
def rem(om):    # v=cos(om s) (aliased theta): K* v = c sum_m cos(om m) phi~(s-m), c=hat(om)/gram; average over [-1/2,1/2] of v-K*v
    c=hat(om)/sum(float(v)*np.cos(k*om) for k,v in gram.items()); return np.sinc(om/2/np.pi)-c*sum(float(v)*np.cos(k*om) for k,v in half.items())
r=[rem(np.pi/8),rem(np.pi/4),rem(np.pi/2),rem(np.pi)]; print("S4 rem pi/8,pi/4,pi/2,pi",r,"slope",np.log2(abs(r[1]/r[0])),"om=3pi/2, 2pi",rem(1.5*np.pi),rem(2*np.pi)); o=np.linspace(0,2*np.pi,2001); R=[abs(rem(q)) for q in o]; print("max over om<=2pi",max(R),o[int(np.argmax(R))]/np.pi)
for t in (np.pi/4,np.pi/2,np.pi): print("S5 th/pi",t/np.pi,"moment of phi' sin(th s)cos(2 pi s)/2 (m=0)",mom(lambda s:np.sin(t*s)*np.cos(2*np.pi*s),1)/2,"check moment of a",mom(lambda s:np.cos(2*np.pi*s)))
n=64; M=np.array([[sum(float(v) for k,v in half.items() if (i-j-k)%n==0) for j in range(n)] for i in range(n)]); iv=np.linalg.inv(M)[0]; print("S6 inverse row",np.round(iv[:7],5),"ratios",np.abs(iv[1:12]/iv[:11]).round(3),"inf norm",np.abs(iv).sum())
