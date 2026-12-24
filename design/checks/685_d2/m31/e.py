import mpmath as mp, random, sys
mp.mp.dps=50
random.seed(3)
C=[[mp.mpf(random.uniform(-1,1))/4 for b in range(6)] for a in range(6)]
R=[[mp.mpf(random.uniform(-1,1))/4 for b in range(6)] for a in range(6)]
def gl(n):
    xs=[];
    for i in range(1,n+1):
        x=mp.cos(mp.pi*(i-mp.mpf(1)/4)/(n+mp.mpf(1)/2))
        for _ in range(12):
            p0,p1=mp.mpf(1),x
            for k in range(2,n+1): p0,p1=p1,((2*k-1)*x*p1-(k-1)*p0)/k
            d=n*(x*p1-p0)/(x*x-1); x-=p1/d
        xs.append((x/2,1/((1-x*x)*d*d)))
    return xs
def vel(c,x,y):
    X=[mp.mpf(1)];Y=[mp.mpf(1)]
    for _ in range(5): X.append(X[-1]*x);Y.append(Y[-1]*y)
    u=mp.fsum(c[a][b]*X[a]*b*Y[b-1] for a in range(6) for b in range(1,6))
    v=-mp.fsum(c[a][b]*a*X[a-1]*Y[b] for a in range(1,6) for b in range(6))
    return u,v
def Phi(c,d,x,y):
    X,Y=x,y
    for _ in range(200):
        u,v=vel(c,(x+X)/2,(y+Y)/2); A,B=x+d*u,y+d*v
        e=abs(A-X)+abs(B-Y); X,Y=A,B
        if e<mp.mpf(10)**-46: break
    return X,Y
def q(c,d,n):
    g=gl(n); s=mp.mpf(0)
    for x,w in g:
        for y,z in g:
            X,Y=Phi(c,d,x,y); s+=w*z*(X*X+mp.mpf('.7')*X*Y-mp.mpf('.4')*Y*Y+mp.mpf('.3')*X)
    return s
for kind in ('rough','induct'):
    prev={}
    for h in (8,16,32,64):
        h=mp.mpf(1)/h
        c=C if kind=='rough' else [[C[a][b]*h**max(a+b-1,0)+R[a][b]*h**3 for b in range(6)] for a in range(6)]
        ref=q(c,h,24)
        for n in (8,10,12):
            e=abs(q(c,h,n)-ref); s=mp.log(prev[n]/e,2) if n in prev else mp.nan
            prev[n]=e; print(kind,'1/%d'%int(1/h),n,mp.nstr(e,4),mp.nstr(s,4),flush=True)
