from m1 import *
mu=(.1,1.)
# 厳密：相ごと 3 次 × 時間 1 次、±1 で流束 0、0 で連続
U=lambda k,x,t,d=0:(1+2*t)*{0:.3+(x-x**3/3)*.1/mu[k],1:(1-x**2)*.1/mu[k],2:-2*x*.1/mu[k]}[d]
F=lambda k,x,t:1.*2*(.3+(x-x**3/3)*.1/mu[k])-mu[k]*U(k,x,t,2)
for m in('fix','sweep','toggle'):
    r=run(12,mu,(1.,1.),0.,m,T=.1,exact=(U,F)); print('exact',m,{k:'%.1e'%v for k,v in r.items()})
for m in('fix','sweep','toggle'):
    r=run(12,mu,(1.,3.),1.,m,T=.1,verbose=True); print('ident',m,'%.1e'%r['id'])
