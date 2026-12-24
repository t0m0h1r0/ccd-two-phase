from mpmath import *; import gen; from fractions import Fraction as F; import random
mp.dps=40; random.seed(3); N=12; c=[mpf(random.uniform(-1,1)) for _ in range(N)]
import numpy as np
def gl(n):
    xs=[findroot(lambda x:legendre(n,x),mpf(float(x))) for x in np.polynomial.legendre.leggauss(n)[0]]
    return [((x+1)/2,1/((1-x*x)*diff(lambda y:legendre(n,y),x)**2)) for x in xs]
G=gl(12); print('端の点',nstr(G[0][0],5))
for nm,al in (('ccd',F(-1,60)),('c4',F(0))):
    P=[[mpf(q.numerator)/q.denominator for q in p] for p in gen.pieces(al)]
    def v(x):
        e=int(floor(x)); u=x-e; return sum(c[(e-(2-a))%N]*sum(i*P[a][i]*u**(i-1) for i in range(1,6)) for a in range(6))
    I=sum(w*v(j+x)**2 for j in range(N) for x,w in G); D=[mpf('0.008')/2**k for k in range(4)]; M=I
    e=[abs(sum(w*v(j+x+d)**2 for j in range(N) for x,w in G)-I) for d in D]; print('D',nm,[nstr(y,4) for y in e],'傾き',[nstr(log(e[i]/e[i+1],2),4) for i in range(3)])

    X=lambda j,d:d*(1+cos(2*pi*j/N)/2)
    e=[abs(sum(w*(v(j+x+X(j,d))**2) for j in range(N) for x,w in G)-0) for d in D]
    # 剛体の移動では厳密な積分も替わるので、折れの分だけ：セルごとに、多項式を延ばした値との差
    def vext(j,x):
        return sum(c[(j-(2-a))%N]*sum(i*P[a][i]*x**(i-1) for i in range(1,6)) for a in range(6))
    def I2(j,d):   # ∫_0^1 v(j+x+d)^2 dx 厳密（折れで割る）
        return sum(w*(1-d)*vext(j,d+(1-d)*x)**2 for x,w in G)+sum(w*d*vext((j+1)%N,d*x)**2 for x,w in G)
    e=[abs(sum(sum(w*v(j+x+X(j,d))**2 for x,w in G)-I2(j,X(j,d)) for j in range(N))) for d in [y/2 for y in D]]
    print('D2',nm,[nstr(y,4) for y in e],'傾き',[nstr(log(e[i]/e[i+1],2),4) for i in range(3)])
