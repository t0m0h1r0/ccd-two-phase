import sys; sys.path[:0]=['../pk']; import numpy as np, scipy.linalg as sl
from c import B
n=8; g,w=np.polynomial.legendre.leggauss(12); g=(g+1)/2; w=w/2
def ev(x,y):   # 周期の場の行
    x=x%n;y=y%n; i=np.minimum(np.floor(x).astype(int),n-1);k=np.minimum(np.floor(y).astype(int),n-1); a=B(x-i)[0];b=B(y-k)[0]; M=np.zeros((len(x),n*n)); r=np.arange(len(x))
    for p in range(6):
        for q in range(6): np.add.at(M,(r,((i+p-2)%n)*n+(k+q-2)%n),a[:,p]*b[:,q])
    return M
s=lambda y:np.sin(2*np.pi*y/n)
def std():
    X,Y=np.meshgrid((np.arange(n)[:,None]+g).ravel(),(np.arange(n)[:,None]+g).ravel(),indexing='ij'); W=np.outer(np.tile(w,n),np.tile(w,n)); return X.ravel(),Y.ravel(),W.ravel()
def over(d):   # 旧い座標の点。セル [i,i+1] を x = 整数 - d s(y) で切る
    X=[];Y=[];W=[]
    for k in range(n):
        for t,wt in zip(g,w):
            y=k+t; c=-d*s(y); c=c%1.
            for i in range(n):
                for lo,hi in ((i,i+c),(i+c,i+1)): X.append(lo+(hi-lo)*g);Y.append(0*g+y);W.append(wt*(hi-lo)*w)
    return tuple(map(np.concatenate,(X,Y,W)))
G=lambda M,W:(M.T*W)@M
def sup(H,A): e=sl.eigvalsh(H,A); return e[-1]-1,e[0]-1
x,y,W=std(); G0=G(ev(x,y),W)
for d in (.04,.02,.01):
    A=sup(G(ev(x-d*s(y),y),W),G0); xo,yo,Wo=over(d); GB=G(ev(xo,yo),Wo); Bv=sup(GB,G0)
    x2,y2,W2=over(.7*d+.003); C=sup(G(ev(x2,y2),W2),GB)
    Gn=G(ev(xo+d*s(yo),yo),Wo)
    print('d %.3f A max %.2e min %.2e | B %.1e %.1e | C %.1e %.1e | D %.1e'%(d,*A,*Bv,*C,np.abs(sl.eigvalsh(Gn-G0,G0)).max()))
