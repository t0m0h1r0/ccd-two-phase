import numpy as np
g=1-1/np.sqrt(2)
R1=lambda z:(1-z/2)/(1+z/2)
R2=lambda z:(1-(1-2*g)*z)/(1+g*z)**2
def run(N,p,R,co):
    k=np.arange(1,N+1.);lam=k*k;c=co(k);tau=N**-float(p);n=int(round(1/tau));r=R(tau*lam)
    # max_n: 全歩（多い時は対数に間引いた歩）
    ns=np.unique(np.concatenate([np.arange(1,min(n,400)+1),np.geomspace(1,n,400).astype(int)]))
    e=lambda m:c*(np.sign(r)**m*np.abs(r)**m-np.exp(-lam*m*tau))
    mx=max(np.linalg.norm(e(m)) for m in ns);eT=e(n)
    return mx,np.linalg.norm(eT),np.linalg.norm(eT[N//2:]),np.linalg.norm((e(n)-e(n-1))/tau)
z=.013*9;v=1.
for i in range(50): v=v-z*(v+v*R1(z))/2
t=abs(v-R1(z)**50);print("道具",t,"OK" if t<1e-13 else "NG")
Ns=[32,64,128,256,512,1024];rough=lambda k:k**-3.;sm=lambda k:np.exp(-k)
for nm,p,R,co in(("rough tau=h CN",1,R1,rough),("rough tau=h 対照",1,R2,rough),("rough tau=h^2 CN",2,R1,rough),("smooth tau=h CN",1,R1,sm)):
    a=np.array([run(N,p,R,co) for N in Ns]);print("==",nm)
    for j,q in enumerate(("max","T","T 高い半分","T 加速度")):
        s=np.log2(np.maximum(a[:-1,j],1e-300)/np.maximum(a[1:,j],1e-300));print(f"  {q:8s}",*[f"{x:.2e}" for x in a[:,j]]," 傾き",*[f"{x:.2f}" for x in s])
for nu in(.1,0.):
  for p in(1.5,1.):
    print("反復 nu",nu,"tau=h^",p,*[f"{(h**p)**2/4*(np.pi/h)**3/(1+h**p*nu*(np.pi/h)**2):.3g}" for h in 1/np.array(Ns)],"極限",np.pi/4/nu if nu and p==1 else "")
