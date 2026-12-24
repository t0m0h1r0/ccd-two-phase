import numpy as np
from numpy.polynomial.legendre import leggauss
n=256;s=2*np.pi*np.arange(n)/n;k=np.fft.fftfreq(n,1/n)*1j
D=lambda f:np.real(np.fft.ifft(k*np.fft.fft(f)))
cr=lambda a,b:a[0]*b[1]-a[1]*b[0]
def ip(f,t):  # 三角補間
    F=np.fft.fft(f)/n;return np.real(np.exp(np.outer(t,k))@F)
class Flow:
    def __init__(S,rigid):S.r=rigid
    def psi(S,x,y):return -(x*x+y*y)/2 if S.r else np.sin(x+.3)*np.cos(1.3*y)+.4*x*y+.3*y
    def u(S,x,y):
        if S.r:return np.array([-y,x])
        return np.array([-1.3*np.sin(x+.3)*np.sin(1.3*y)+.4*x+.3,-(np.cos(x+.3)*np.cos(1.3*y)+.4*y)])
def filt(c,K):
    F=np.fft.fft(c,axis=1);F[:,abs(k)>K]=0;return np.real(np.fft.ifft(F,axis=1))
def run(tau,rigid=False,slip=True):
    K=min(40,1.2/tau)
    fl=Flow(rigid);c0=np.array([np.cos(s),np.sin(s)]) if rigid else np.array([np.cos(s)+.1*np.cos(2*s),.8*np.sin(s)])
    c1=c0.copy()
    for _ in range(200):
        X=(c0+c1)/2;Xp=np.array([D(X[0]),D(X[1])]);L=np.hypot(*Xp);N=np.array([Xp[1],-Xp[0]])/L;T=Xp/L
        U=fl.u(*X);c1=c0+tau*((U*N).sum(0)*N+(0 if slip else 1)*(U*T).sum(0)*T);c1=c0+filt(c1-c0,K)
    I=c0.copy()
    for _ in range(200):I=c0+tau*fl.u(*((c0+I)/2))
    # I の点から c1 への足 t と符号つきの距離
    t=s.copy();cp=[D(c1[0]),D(c1[1])];cq=[D(cp[0]),D(cp[1])]
    for _ in range(30):
        P=np.array([ip(c1[0],t),ip(c1[1],t)]);V=np.array([ip(cp[0],t),ip(cp[1],t)]);A=np.array([ip(cq[0],t),ip(cq[1],t)])
        r=I-P;t=t+(r*V).sum(0)/((V*V).sum(0)-(r*A).sum(0))
    V=np.array([ip(cp[0],t),ip(cp[1],t)]);l=np.hypot(*V);nn=np.array([V[1],-V[0]])/l
    e=((I-np.array([ip(c1[0],t),ip(c1[1],t)]))*nn).sum(0)
    # E(s)=∫ e |c1'| dt を番号 s で積む（e の 2 次は略）
    dt=1+D(t-s);g=e*l*dt;h=np.fft.fft(g);h0=abs(h[0])/n;q=np.zeros(n,complex);m=abs(k)>0;q[m]=h[m]/k[m];q[n//2]=0;E=np.real(np.fft.ifft(q))
    dU=np.array([D(U[0]),D(U[1])])/L;kap=(D(T[0])*T[1]*0+cr(T,np.array([D(T[0]),D(T[1])])))/L
    de=tau*(U*T).sum(0)*(1 if slip else 0);F=-tau*de**2*(dU*N).sum(0)/8-kap*de**3/12
    return e,E,F-F.mean(),h0
e,E,F,_=run(.1,rigid=True);print('道具 円の剛体の回転: |e|=%.1e'%abs(e).max())
for sl in (True,False):
    p=None
    for tau in (.04,.02,.01,.005):
        e,E,F,h0=run(tau,slip=sl);a=np.ptp(E)
        print('すべり' if sl else '対照','tau',tau,'E の振れ %.3e'%a,'傾き %.2f'%(np.log2(p/a)) if p else '','差/F %.3f'%(abs(E-F).max()/np.ptp(F)) if sl else '','隙間 %.2e'%abs(e).max(),'隙間の平均 %.0e'%h0);p=a
# 1 次元の割合
g,w=leggauss(40);sig=lambda v:140*v**3*(1-v)**3
for r in (2,4):
  for deg in (1,2,3):
    out=[]
    for off in np.linspace(0,.95,20):
        num=den=0;edges=[0]+[x for x in np.arange(0,r+1)+off if 0<x<r]+[r]
        for a,b in zip(edges,edges[1:]):
            cuts=[a]+[c for c in (r/2,) if a<c<b]+[b];y=[];W=[]
            for p,q in zip(cuts,cuts[1:]):y+=list(p+(g+1)/2*(q-p));W+=list(w/2*(q-p))
            y=np.array(y);W=np.array(W);v=(y-r/2)/(r/2);f=np.where(v>0,sig(np.clip(v,0,1)),0)
            Q=np.polynomial.legendre.legvander(2*(y-a)/(b-a)-1,deg);c=(Q*W[:,None]).T@f*(2*np.arange(deg+1)+1)/(b-a)
            num+=((Q@c)**2*W).sum();den+=(f*f*W).sum()
        out.append(np.sqrt(num/den))
    print('W=%dh 次数 %d 残る割合の最小 %.3f'%(r,deg,min(out)))
