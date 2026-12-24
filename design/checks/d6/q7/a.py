from l import *
# A の外れの見分け：最大を与える波と、一番低い波 (|k|=2π) だけの値
for r in(10,1000):
  for N in(64,128,256,512):
    M=Mod(N,r,.5);h=M.h;best=(0,);low=0
    for m0 in list(range(1,5))+list(range(5,N//2+1,max(1,N//64))):
        ks,kap,F,c=M.solve(m0,4);wt=1/np.sqrt(1+abs(ks))
        E=(np.diag([h*(r-1)**2/M.ab(k)[0] for k in ks])-F.T@c)*np.outer(wt,wt)/h/(1+r)
        w,v=np.linalg.eigh(E);k=abs(ks[np.argmax(abs(v[:,-1]))])
        if m0==1:low=np.sqrt(E[4,4])
        if w[-1]>best[0]:best=(w[-1],k)
    print(r,N,'A %.5f 最大の波 |k|h=%.3f |k|/2π=%.0f'%(best[0]**.5,best[1]*h,best[1]/2/np.pi),'低い波だけ %.5f ÷h^.5 %.4f'%(low,low/h**.5),'A/h %.3f'%(best[0]**.5/h),flush=True)
