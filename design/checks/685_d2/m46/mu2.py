from r3 import *
import c as C, c2p, scipy.linalg as sl
r0=20
def run(K,cx,ee,out,N0s,y0s):
  cy=ee-r0;a,b=K; fu,_=C.circle(r0,cx,cy,True); G_,E,nod,P=c2p.GE(fu,K)
  z=np.array(nod,float); z=(z-z.mean(0))/6
  # polynomial stream functions deg<=3 (node offset: value poly reproduces)
  Q=np.column_stack([z[:,0]**i*z[:,1]**j for i in range(4) for j in range(4-i)])
  H=(G_@Q)[:,1:]; H=H/np.linalg.norm(H,axis=0); V=sl.null_space(np.vstack([H.T,np.ones(len(nod))/len(nod)**.5]),rcond=1e-9)
  g=V.T@G_@V; w,U=sl.eigh(g); keep=w>1e-13*w[-1]; B=V@(U[:,keep]/np.sqrt(w[keep])); co=E@B
  out['poly']=max(out.get('poly',0),np.abs(co@(B.T@G_@Q)).max()/np.abs(co).max()/np.abs(G_@Q).max())
  A=C.V; c2=np.linalg.svd(co.T@A,compute_uv=False)[0]**2; out['c2']=max(out.get('c2',0),c2)
  cf=lambda x:cy+np.sqrt(r0**2-(x+a-cx)**2)-b
  def M(q):
    bx,by=[np.array([p(t) for p in C.Pn]) for t in q[:2]];dx,dy=[np.array([p.deriv()(t) for p in C.Pn]) for t in q[:2]]
    F1=np.einsum('ip,jp->ijp',bx,dy).reshape(36,-1);F2=np.einsum('ip,jp->ijp',dx,by).reshape(36,-1); return (F1*q[2])@F1.T+(F2*q[2])@F2.T
  for NN in N0s:
    d,k=1.8/NN,2*np.pi/NN
    for y0 in y0s:
      X=XC(d,k,y0,0.); ref=M(pick(S,X,cf,40))
      for ru,n in((N,24),(S,24)):
        l=np.linalg.eigvalsh(co.T@(ref-M(pick(ru,X,cf,n)))@co); key=(NN,ru.__name__,n)
        if l[-1]>out.get(key,(0,))[0]: out[key]=(l[-1],-l[0],round(ee,3),y0)
  return int((~keep).sum())
out={}
for ee in(.018,.053):
  for cx in(0,.17,.33,.5):
    K=(3,-1); fu,act=C.circle(r0,cx,ee-r0,True)
    if fu(*K) or not act(*K): continue
    h=ee-r0+np.sqrt(r0**2-(np.array([3.,4.])-cx)**2)+1
    if h.min()<=0.02 or h.max()>=1: continue
    print('cfg',ee,cx,'dropped',run(K,cx,ee,out,(24,48,72,128),(.1,.3,.5,.7,.8)),'C2 so far %.2e'%out['c2'],flush=True)
for k,v in out.items(): print(k,v)
