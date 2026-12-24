import numpy as np
def L(F,slope,h,ox=0,oy=0,xr=(-.5,.5)):
    t=np.arange(-.5,.5+h*h/2,h*h);tot=0;w=h**4
    i=np.arange(np.ceil((xr[0]-ox)/h-1e-9),np.floor((xr[1]-ox)/h+1e-9)+1)
    for x in i*h+ox:
        y=F(x,t);js=np.arange(np.floor((y.min()-oy)/h)-0,np.ceil((y.max()-oy)/h)+1)
        for j in js:
            b=abs(j*h+oy-y)<=w*np.sqrt(1+slope(x,t)**2)*(1+1e-7)+1e-15
            if b.sum()<2:continue
            r=np.diff(np.flatnonzero(np.diff(np.r_[0,b.astype(int),0])))[::2];tot+=(r[r>1]**2).sum()
    return tot
sl=lambda H,v:(np.round(np.diff(np.log(v))/np.diff(np.log(H)),2),round(np.polyfit(np.log(H),np.log(v),1)[0],3))
H=[1/24,1/48,1/96,1/192]
A=[L(lambda x,t:x/2-(2/3)*abs(x)**1.5+x*t-t**3/3,lambda x,t:.5-abs(x)**.5+t,h,xr=(0,.25)) for h in H];print('a h2倍',np.array(A)*np.array(H)**2,*sl(H,A))
B=[L(lambda x,t:x/2+t**3/3,lambda x,t:.5,h) for h in H];print('b h2倍',np.array(B)*np.array(H)**2,*sl(H,B))
H=[1/n**2 for n in(5,7,10,14)];C=[L(lambda x,t:x*x+t**3/3,lambda x,t:2*x,h,xr=(0,1))*n/(n+1) for h,n in zip(H,(5,7,10,14))];print('c h2倍',np.array(C)*np.array(H)**2,*sl(H,C))
