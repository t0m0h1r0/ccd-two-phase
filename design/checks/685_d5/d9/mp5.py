import numpy as np, mpmath as mp
mp.mp.dps=35
src=open('../r9/fh.py').read().split('def ell')[0];exec(src)
f=mp.mpf
V={0:(f(8)/15,0,f(-9)/10),1:(f(2)/9,f(-2)/5,f(4)/15),2:(f(1)/90,f(-1)/20,f(11)/60),3:(0,0,0)}
def nm(j):a=V[min(abs(j),3)];return [a[0],(j>0)*a[1]-(j<0)*a[1],a[2]]
Mi=mp.matrix(M.tolist())**-1
Cm={j:list(Mi*mp.matrix(nm(j)+nm(j+1))) for j in range(-3,3)}
n=12;gx=[]
for x in np.polynomial.legendre.leggauss(n)[0]:
    x=mp.findroot(lambda z:mp.legendre(n,z),f(float(x)));d=n*(x*mp.legendre(n,x)-mp.legendre(n-1,x))/(x*x-1);gx.append(((x+1)/2,1/((1-x*x)*d*d)))
G=[]
for t,w in gx:
    G.append((w,{-j:(mp.fsum(Cm[j][k]*t**k for k in range(6)),mp.fsum(k*Cm[j][k]*t**(k-1) for k in range(1,6))) for j in range(-3,3)}))
a0,a1,a2=V[0][0],V[1][0],V[2][0]
def ex(N,e):
    T=[2*mp.pi*mp.mpf(i)/N for i in range(N)];T=[t+e*(f('.2')*mp.sin(t)+f('.08')*mp.cos(2*t)) for t in T]
    A=np.zeros((N,N))
    for i in range(N):
        for j in range(-2,3):A[i,(i+j)%N]=nd(j)[0]
    Ai=np.linalg.inv(A);cs=[]
    for F in(mp.cos,mp.sin):
        b=[F(t) for t in T];c=[f(0)]*N
        for _ in range(4):
            r=[b[i]-a0*c[i]-a1*(c[i-1]+c[(i+1)%N])-a2*(c[i-2]+c[(i+2)%N]) for i in range(N)];s=max(map(abs,r))
            if s==0:break
            d=Ai @ np.array([float(x/s) for x in r]);c=[c[i]+s*f(float(d[i])) for i in range(N)]
        cs.append(c)
    L=A2=f(0)
    for i in range(N):
        for w,tb in G:
            q=[mp.fsum(cs[a][(i+m)%N]*tb[m][k] for m in tb) for k in(0,1) for a in(0,1)]
            L+=w*mp.sqrt(q[2]**2+q[3]**2);A2+=w*(q[0]*q[3]-q[1]*q[2])/2
    return float(mp.sqrt(L/(2*mp.sqrt(mp.pi*A2))-1))
Ns=(36,54,81,122,183);o=np.array([[ex(N,1),ex(N,0)] for N in Ns])
print(o.T);print(np.round((np.log(o[:-1]/o[1:]).T/np.log(np.array(Ns[1:])/np.array(Ns[:-1]))),2))
