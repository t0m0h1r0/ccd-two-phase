import numpy as np
def L(F,slope,h,ox=0,oy=0,xr=(-.5,.5)):
    t=np.arange(-.5,.5+h*h/2,h*h);tot=0;w=h**4
    i=np.arange(np.ceil((xr[0]-ox)/h-1e-9),np.floor((xr[1]-ox)/h+1e-9)+1)
    for x in i*h+ox:
        y=F(x,t);js=np.arange(np.floor((y.min()-oy)/h)-0,np.ceil((y.max()-oy)/h)+1)
        for j in js:
            b=abs(j*h+oy-y)<=w*np.sqrt(1+slope(x,t)**2)*(1+1e-7)+1e-15
            if b.sum()<2:continue
            r=np.diff(np.flatnonzero(np.diff(np.r_[0,b.astype(int),0])))[::2];tot+=r[r>1].sum()
    return tot*h*h
rng=np.random.default_rng(3);sh=rng.random((8,2))
F=lambda x,t:.15*np.cos(2*np.pi*x+.4)+x*t-t**3/3;s=lambda x,t:-.3*np.pi*np.sin(2*np.pi*x+.4)+t
H=[1/24,1/48,1/96,1/192];A=[max(L(F,s,h,a*h,b*h) for a,b in sh) for h in H];A0=[L(F,s,h) for h in H]
sl=lambda H,v:np.round(np.diff(np.log(v))/np.diff(np.log(H)),2)
print('a 最大',A,'L/h',np.array(A)/H,sl(H,A),'角が原点',np.array(A0)/H)
B=[L(lambda x,t:x/2+t**3/3,lambda x,t:.5,h) for h in H];print('b',B,sl(H,B),np.polyfit(np.log(H),np.log(B),1)[0])
H=[1/n**2 for n in(5,7,10,14)];C=[L(lambda x,t:x*x+t**3/3,lambda x,t:2*x,h,xr=(0,1))*n/(n+1) for h,n in zip(H,(5,7,10,14))];print('c',C,sl(H,C),np.polyfit(np.log(H),np.log(C),1)[0])
