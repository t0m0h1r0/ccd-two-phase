import numpy as np
src=open('../r9/fh.py').read().split('def ell')[0];exec(src)
W=lambda N:np.tile(ws,N)
def I(N):return np.array([[nd((i-j+N//2)%N-N//2)[0] if abs((i-j+N//2)%N-N//2)<3 else 0 for j in range(N)] for i in range(N)])
o=[]
def quant(N,e):
    s=np.arange(N)/N;t=2*np.pi*s+e*(.2*np.sin(2*np.pi*s)+.08*np.cos(4*np.pi*s))
    c=solve(I(N),np.c_[np.cos(t),np.sin(t)]);B0,B1=B(N,0),B(N,1);w=W(N)
    X,Y=B0@c,B1@c;r=norm(Y,axis=1);L=w@r;A=.5*w@(X[:,0]*Y[:,1]-X[:,1]*Y[:,0])
    gL=np.c_[B1.T@(w*Y[:,0]/r),B1.T@(w*Y[:,1]/r)];gA=np.c_[B0.T@(w*Y[:,1]),-B0.T@(w*Y[:,0])]
    R=gL-L/(2*A)*gA;K=(B1.T*w)@B1*N;K+=np.ones((N,N))/N
    return c,L,A,gA,np.sqrt((R*solve(K,R)).sum()),B0,B1,w
for N in(16,24,36,54,81):
    q=quant(N,1);u=quant(N,0);o.append((1/N,q[4],np.sqrt(abs(q[1]/(2*np.sqrt(np.pi*q[2]))-1)),u[4],q[1]/(2*np.sqrt(np.pi*q[2]))-1))
o=np.array(o);sl=np.log(o[:-1]/o[1:])/np.log(o[:-1,:1]/o[1:,:1])
for j in(1,2,3,4):print(j,["%.2e"%z for z in o[:,j]],np.round(sl[:,j],2))
rng=np.random.default_rng(1);m=9e9;rat=[]
for N in(16,24):
    c,L,A,gA,_,B0,B1,w=quant(N,0);p=L/(2*A)
    ar=lambda z:.5*w@((B0@z)[:,0]*(B1@z)[:,1]-(B0@z)[:,1]*(B1@z)[:,0])
    ln=lambda z:w@norm(B1@z,axis=1)
    d=c.copy()
    for k in range(3000):
        z=rng.normal(size=c.shape)*10**rng.uniform(-3,-.7)*(rng.random()<.5 or np.r_[1,np.zeros(N-1)][:,None])
        a2,a1,a0=ar(d),(gA*d).sum()+ar(z+d)-ar(z)-ar(d),(gA*z).sum()+ar(z)
        D=a1*a1-4*a2*a0
        if D<0:continue
        lam=-2*a0/(a1+np.sqrt(D));q=z+lam*d
        m=min(m,ln(c+q)-L+p*ar(q));rat.append(abs(ar(c+q)-A))
print("min gap",m,"area",max(rat),len(rat))
