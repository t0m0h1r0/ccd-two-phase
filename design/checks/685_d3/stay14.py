import numpy as np
src=open('stay13.py').read().split("rng=")[0];exec(src)
F=lambda x,t:x/2-(2/3)*abs(x)**1.5+x*t-t**3/3;s=lambda x,t:.5-abs(x)**.5+t
H=[1/24,1/48,1/96,1/192];A=[L(F,s,h,xr=(0,.25)) for h in H]
print('a2',A,np.array(A)/H,np.round(np.diff(np.log(A))/np.diff(np.log(H)),2),np.polyfit(np.log(H),np.log(A),1)[0])
