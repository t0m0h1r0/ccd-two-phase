import sys; sys.path.insert(0,'../m46')
from r3 import *
import c as C, c2p, scipy.linalg as sl
G[10]=np.polynomial.legendre.leggauss(10)
def coons(L,R,Bo,To,n,m=None):
  """L,R: x of left/right side as functions of y ; Bo,To: y of bottom/top as functions of x"""
  m=m or n
  def corner(X,Y):
    x=.5;y=.5
    for _ in range(100): x=X(y);y=Y(x)
    return x,y
  P00,P10,P01,P11=corner(L,Bo),corner(R,Bo),corner(L,To),corner(R,To)
  s,ws=(G[n][0]+1)/2,G[n][1]/2; t,wt=(G[m][0]+1)/2,G[m][1]/2
  def df(f,z): return np.imag(f(z+1e-30j))/1e-30
  yl=P00[1]+(P01[1]-P00[1])*t; yr=P10[1]+(P11[1]-P10[1])*t; xb=P00[0]+(P10[0]-P00[0])*s; xt=P01[0]+(P11[0]-P01[0])*s
  one=np.ones; f=lambda F,z:F(z)*one(len(z))
  Lp=np.c_[f(L,yl),yl];Rp=np.c_[f(R,yr),yr];Bp=np.c_[xb,f(Bo,xb)];Tp=np.c_[xt,f(To,xt)]
  dL=(P01[1]-P00[1])*np.c_[df(lambda z:f(L,z),yl),one(m)];dR=(P11[1]-P10[1])*np.c_[df(lambda z:f(R,z),yr),one(m)]
  dB=(P10[0]-P00[0])*np.c_[one(n),df(lambda z:f(Bo,z),xb)];dT=(P11[0]-P01[0])*np.c_[one(n),df(lambda z:f(To,z),xt)]
  P=[np.array(p) for p in(P00,P10,P01,P11)]
  S=s[:,None,None];Tt=t[None,:,None]
  bl=(1-S)*(1-Tt)*P[0]+S*(1-Tt)*P[1]+(1-S)*Tt*P[2]+S*Tt*P[3]
  bs=(1-Tt)*(P[1]-P[0])+Tt*(P[3]-P[2]); bt=(1-S)*(P[2]-P[0])+S*(P[3]-P[1])
  Z=(1-S)*Lp[None]+S*Rp[None]+(1-Tt)*Bp[:,None]+Tt*Tp[:,None]-bl
  Zs=-Lp[None]+Rp[None]+(1-Tt)*dB[:,None]+Tt*dT[:,None]-bs
  Zt=(1-S)*dL[None]+S*dR[None]-Bp[:,None]+Tp[:,None]-bt
  J=Zs[...,0]*Zt[...,1]-Zs[...,1]*Zt[...,0]
  return Z[...,0].ravel(),Z[...,1].ravel(),(J*np.outer(ws,wt)).ravel()
K0=lambda v:(lambda z:v+0*z)
if __name__=="__main__" and len(sys.argv)<2:
  mn=9
  for f in(0,.1,.3,1):
    for name in('LL','RL','LU','RU'):
      T=[]
      for NN in(24,48,96,192):
        d,k=1.8/NN,2*np.pi/NN; X=XC(d,k,.4,f);Y=XC(d,k,.3,f)
        if name[1]=='L':
          q=S(X,Y,40); m=(q[0]<X(q[1])) if name[0]=='L' else (q[0]>X(q[1])); ref=tuple(z[m] for z in q)
        else:
          q=S(XC(d,k,.6,-f),lambda x:1-Y(x),40); q=(q[0],1-q[1],q[2]); m=(q[0]<X(q[1])) if name[0]=='L' else (q[0]>X(q[1])); ref=tuple(z[m] for z in q)
        rf=form(*ref); lr=(K0(0.),X) if name[0]=='L' else (X,K0(1.)); bt=(K0(0.),Y) if name[1]=='L' else (Y,K0(1.)); row=[]
        for n in(8,10,12):
          r=coons(*lr,*bt,n); mn=min(mn,(r[2]/r[2].sum()*n*n).min()); row.append(sup(form(*r),rf))
        T.append(row)
      T=np.array(T); print('phi',f,name,*(f'| n={n} '+' '.join(f'{v:.1e}' for v in T[:,j])+' '+str(np.round(np.log2(T[:-1,j]/T[1:,j]),1)) for j,n in enumerate((8,10,12))),flush=True)
  print('min weight ratio',mn)
  print('--- one direction, gap g')
  for g_ in(.1,.25,.5,1,2,4):
    for n in(8,24):
      v=[]
      for NN in(24,48,96,192):
        d,k=1.8/NN,2*np.pi/NN; X=XC(d,k,-g_,0.);Y=XC(d,k,-g_,0.); v.append(sup(form(*pick(N,X,Y,n)),form(*pick(S,X,Y,40))))
      print('g',g_,'n',n,' '.join(f'{x:.1e}' for x in v))
  # cut cell
  r0=20;best={}
  for ee in(.018,.053):
    for cx in(.17,.33,.5):
      cy=ee-r0;a,b=3,-1; fu,_=C.circle(r0,cx,cy,True); S2,co,_n=C.C2(fu,(a,b),True); cf=lambda x:cy+np.sqrt(r0**2-(x+a-cx)**2)-b
      def M(q):
        bx,by=[np.array([p(t) for p in C.Pn]) for t in q[:2]];dx,dy=[np.array([p.deriv()(t) for p in C.Pn]) for t in q[:2]]
        c=co.T.reshape(-1,6,6);u=np.einsum('kij,ip,jp->kp',c,bx,dy);v=np.einsum('kij,ip,jp->kp',c,dx,by); return (u*q[2])@u.T+(v*q[2])@v.T
      for NN in(24,48,72,128):
        d,k=1.8/NN,2*np.pi/NN
        for y0 in(.1,.3,.5,.65,.7,.75):
          X=XC(d,k,y0,0.); rf=M(pick(S,X,cf,40))
          for n in(12,16,24):
            e=np.abs(np.linalg.eigvalsh(M(coons(K0(0.),X,K0(0.),cf,n))-rf)).max(); best[NN,n]=max(best.get((NN,n),0),e)
  print('cut mu (upper)',{k:f'{v:.1e}' for k,v in best.items()})
