import numpy as np
def J(X,w):
    a=np.minimum(X[:-1],X[1:])-w; b=np.maximum(X[:-1],X[1:])+w
    p=np.concatenate([a,b]); s=np.concatenate([np.ones(a.size),-np.ones(b.size)])
    o=np.argsort(p,kind='stable'); p=p[o]; c=np.cumsum(s[o])
    return float(np.sum(c[:-1]**2*np.diff(p)))
def chirp(t):
    u=np.where(t==.5,1.,t-.5); return np.where(t==.5,0.,u**4*np.sin(1/u))*16
F={'const':lambda t:0*t,'t':lambda t:t,'(t-.5)^2':lambda t:(t-.5)**2,'(t-.5)^3':lambda t:(t-.5)**3,'cos2pit':lambda t:np.cos(2*np.pi*t),'chirp':chirp}
E=(10,12,14,16,18)
def row(name,v): print(f'{name:16s}',' '.join(f'{x:8.3f}' for x in v),' ratio',' '.join(f'{b/a:.3f}' for a,b in zip(v,v[1:])))
for k,f in F.items():
    row(k,[J(f(np.linspace(0,1,2**e+1)),4.0**-e) for e in E])
row('CONTROL w=t^1.5',[J(np.zeros(2**e+1),2.0**(-1.5*e)) for e in E])
v=[]
for e in (10,12,14,16):
    t=np.linspace(0,1,2**e+1); c=np.cos(2*np.pi*t); z=np.linspace(np.log(4.0**-e*1e-2),0,120); x=np.exp(z)
    j=np.array([J(xx*c,4.0**-e) for xx in x]); g=j*x
    v.append(float(np.sum((g[1:]+g[:-1])/2*np.diff(z))+j[0]*x[0]))
row('node',v)
