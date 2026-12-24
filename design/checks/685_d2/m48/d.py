import sys; sys.argv.append('x')
from a import *
for n in(16,): pass
df=lambda f,z: np.imag(f(z+1e-30j))/1e-30
def blend(L,R,B,T,n,m=None):
  m=m or n; s,ws=(G[n][0]+1)/2,G[n][1]/2; t,wt=(G[m][0]+1)/2,G[m][1]/2
  s=s[:,None]*np.ones(m);t=np.ones(n)[:,None]*t; x=.5+0*s;y=.5+0*s
  for _ in range(60): x=L(y)+s*(R(y)-L(y)); y=B(x)+t*(T(x)-B(x))
  a=(1-s)*df(L,y)+s*df(R,y); b=(1-t)*df(B,x)+t*df(T,x)
  J=(R(y)-L(y))*(T(x)-B(x))/(1-a*b); global last; last=(J.min(),abs(a*b).max()); return x.ravel(),y.ravel(),(J*np.outer(ws,wt)).ravel()
def lens(a,b,lo,hi,n,swap): return inner(*seg(a,b,n),lo,hi,n,swap)
def rep(name,mk,ref):
  rf=form(*ref); A=ref[2].sum(); o=[]
  for n in(8,12,16,24):
    q=mk(n); o.append(f'{n}:{sup(form(*q),rf):.1e}({sup(form(*q),rf)/A:.0e})'+('' if q[2].min()>0 else ' NEG'))
  print(name,'area %.1e'%A,' '.join(o),flush=True)
d,k=.075,2*np.pi/24
Yc=XC(d,k,.3,0.)
if __name__=='__main__':
  q=blend(K0(0.),XC(d,k,.4,0.),K0(0.),Yc,12); print('tool: vs diag ref',sup(form(*q),form(*pick(S,XC(d,k,.4,0.),Yc,40))))
  print('-- thin strip between X(y) and x=1, top y=1 / curved')
  for dl in(1e-2,1e-4,1e-8,1e-12):
    X=lambda y,dl=dl:1-dl*(1+.8*np.sin(3*y)); 
    rep(f'thin {dl:g} straight top',lambda n:blend(X,K0(1.),K0(0.),K0(1.),n),lens(0,1,X,K0(1.),40,True))
    # curved top: strip under Yc, ref inner x: y up to Yc(1)..; integrate y in [0,min] with inner y,outer via s param
    Xc=lambda y,dl=dl:1-dl
    rep(f'thin {dl:g} curved top',lambda n:blend(Xc,K0(1.),K0(0.),Yc,n),lens(1-dl,1,K0(0.),Yc,40,False))
  print('-- triangle / pentagon: line crosses x=1 at yc')
  for yc in(.9,.5,.1,1e-3):
    X=lambda y,yc=yc:1+d*np.sin(k*(y-yc)*3)          # x<1 for y<yc
    rep(f'tri yc={yc}',lambda n:blend(X,K0(1.),K0(0.),K0(yc),n),lens(0,yc,X,K0(1.),40,True))
    under=lens(0,1,K0(0.),Yc,40,False); tr=lens(0,yc,X,K0(1.),40,True); ref=(np.r_[under[0],tr[0]],np.r_[under[1],tr[1]],np.r_[under[2],-tr[2]])
    rep(f'penta yc={yc}',lambda n:cat([blend(K0(0.),X,K0(0.),K0(yc),n),blend(K0(0.),K0(1.),K0(yc),Yc,n)]),ref) if yc<Yc(np.linspace(0,1,99)).min() else print('skip')
  print('-- interface pieces')
  for sl in(.2,1.):
    for kap in(1/6,1/20):
      for xe in(1.,.5,.05):
        # T(xe)=0 slope -sl at xe, curvature
        T=lambda x:sl*(xe-x)+0*x-.5*kap*(1+sl**2)**1.5*(x-xe)**2*(-1 if sl*xe<.5*kap*2.9*xe**2 else 1)+.0*x
        T2=lambda x:(lambda R,th:-R*np.cos(th)+np.sqrt(R*R-(x-xe+R*np.sin(th)*1.)**2))(1/kap,np.arctan(sl))
        if min(np.real(T2(np.linspace(0,xe,50)[:-1])))<=0 or max(np.real(T2(np.linspace(0,xe,50))))>1: print('skip',sl,kap,xe); continue
        rep(f'if-tri slope {sl} hk {kap:.2f} xe {xe}',lambda n:blend(K0(0.),K0(xe),K0(0.),T2,n),lens(0,xe,K0(0.),T2,40,False))
        # left side curved line crossing
        XL=lambda y:.3*xe-d*.3*np.cos(k*(y-.05)); xs=cross(XL,T2) if False else None
        rep('   + curved left side',lambda n:blend(XL,K0(xe),K0(0.),T2,n),blend(XL,K0(xe),K0(0.),T2,40))
