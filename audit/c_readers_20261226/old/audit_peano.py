import numpy as np
from math import factorial
def tp(t,x,m): return np.where(x>t, (x-t)**m, 0.0)
ts=np.linspace(-1,1,200001)[1:-1]
def L1(f,df,d2): return 7/16*(df(-1)+df(1))+df(0)-1/16*(d2(1)-d2(-1))-15/16*(f(1)-f(-1))
def L2(f,df,d2): return -1/8*(d2(-1)+d2(1))+d2(0)+9/8*(df(1)-df(-1))-3*(f(-1)-2*f(0)+f(1))
for name,L,m in (("K1",L1,6),("K2 ord8",L2,7),("K2 ord7",L2,6),("K1 ord6 row2",None,0)):
    if L is None: continue
    K=L(lambda x:tp(ts,x,m)/factorial(m), lambda x:tp(ts,x,m-1)/factorial(m-1), lambda x:tp(ts,x,m-2)/factorial(m-2))
    print(name,"min %.3e max %.3e"%(K.min(),K.max()),"int",K.sum()*(ts[1]-ts[0]),"abs int",np.abs(K).sum()*(ts[1]-ts[0]))
print(-1/5040,-1/20160)
