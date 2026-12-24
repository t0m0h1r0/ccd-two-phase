import numpy as np
# タイル [0,1]（薄さ s で割った物）、折れ a。E/(折れの係数 s^2) の最大
for n in(8,24):
    x,w=np.polynomial.legendre.leggauss(n); x=(x+1)/2; w=w/2
    a=np.linspace(0,1,200001); e=np.array([ (w*np.clip(x-t,0,None)**2/2).sum()-(1-t)**3/6 for t in a])
    print(n,'max|E| %.2e at 1-a=%.4f'%(abs(e).max(),1-a[abs(e).argmax()]),'端の点までの距離 %.5f'%x.min())
