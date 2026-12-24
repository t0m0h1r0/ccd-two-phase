from mpmath import *
mp.dps=40
def D1(al,th):
    sm=(2-2*cos(th))**3; ph=lambda w:sm/w**6*(1+al*w*w)
    S=lambda f:f(th)*ph(th)+nsum(lambda l:f(th+2*pi*l)*ph(th+2*pi*l)+f(th-2*pi*l)*ph(th-2*pi*l),[1,inf])
    return S(lambda w:w)/S(lambda w:1)-th
for al in (mpf(0),-mpf(1)/60,mpf(1)/30):
    print(nstr(al,5),[nstr(D1(al,t)/t**7/(-mpf(1)/5040-al/180),8) for t in (mpf(1)/8,mpf(1)/32)])
