from g2 import *
print('gauss',[mp.nstr(abs(mp.fsum(w*x**k for x,w in zip(G,W))-mp.mpf(1)/(k+1)),3) for k in (0,5,19,20,23,24)])
e=mp.mpf(10)**-30
for n in (-3,-2,-1,0,1,2,3):
    a,b,c,dd=[phi(n+k*e) for k in (-2,-1,1,2)]
    print('node',n,'jump f %s f1 %s'%(mp.nstr(abs(b-c),2),mp.nstr(abs((b-a)/e-(dd-c)/e),2)))
t=mp.mpf(1); 
def Fx(x):
    return [mp.fsum(mp.expj(-t*m)*phi(x-m)*phi(x-m-j) for m in range(-12,13)) for j in range(6)]
u=Fx(mp.mpf(1)/3+1); v=Fx(mp.mpf(1)/3); print('quasi',mp.nstr(max(abs(a-mp.expj(-t)*b) for a,b in zip(u,v)),3))
F0=Fm(T0,t); print('trunc',mp.nstr(max(abs(F0[j,q]-Fx(G[q])[j]) for j in range(6) for q in range(12)),3))
h=mp.mpf(10)**-25; Td=tab(h); M=(A(h,t,Td)-mp.eye(6))/h
print('generator: hermitian part',mp.nstr(mp.svd_c((M+M.H)/2,compute_uv=False)[0],5),'skew',mp.nstr(mp.svd_c((M-M.H)/2,compute_uv=False)[0],5))
