import numpy as np
c,s,e=np.meshgrid(np.linspace(1,3,201),np.linspace(.05,1,476),np.linspace(.02,.9,177),indexing='ij')
l=c*s
ok=(l<2)&((2-l)*(1-e)*c-(1+(2-l)*(1/e-1)*l)*s>=1)
m=np.where(ok,s,0);i=np.unravel_index(m.argmax(),m.shape);print('最適 c,s,eps,lam,倍率',c[i],s[i],e[i],l[i],(s[i]*16)**(1/3))
for a,b in((.125,.125),(.5,.01),(.5,.05)):
    q=(2-a)-6*b*a*(2-b);E=1+6*b*(2-b)+3*a*q;print(a,b,1.5*q-1-.5*(a+b)*E,1.5*(2-b)-1-.5*(a+b)*E)
for lam,S in((.125,2.8e4),(.125,1.5e6),(.5,2.8e4),(.5,1.5e6)):
    x=(lam/2/S)**(1/3);print(lam,S,x,1.8/x)
g=np.polynomial.legendre.leggauss(6)
pts=[];w=[]
for i in range(4):
  for j in range(3):
    for a,u in zip(*g):
      for b,v in zip(*g): pts.append((i+a/2,j+b/2));w.append(u*v)
pts=np.array(pts);w=np.array(w);cell=np.floor(pts[:,0]+.5)
V=np.stack([pts[:,0]**a*pts[:,1]**b for a in range(3) for b in range(3-a)],1)*np.sqrt(w)[:,None]
B=0;t=(.3,.5)
for th,I in zip(t,(cell<=2,cell>=1)):
    q,_=np.linalg.qr(V*I[:,None]);B=B+th*(np.diag(I*1.)-q @ q.T)
print('norm B',np.linalg.eigvalsh(B)[-1],'和',sum(t))
