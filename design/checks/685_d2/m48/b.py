import sys; sys.argv.append("x")
from a import *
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
