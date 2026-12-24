src=open('win.py').read().split("q=(np.arange(24)")[0]; exec(src)
d=np.array([np.cos(.3),np.sin(.3)])
for k in(1,2):
    for t in(.4,.2,.1,.05):
        th=t*d; M,N,G,H=mats(th,k); b=ph(th[None],k)[0]*th; print(k,t,'rest %.4f'%np.sqrt(max(0,1-(b.conj()@np.linalg.solve(G,b)).real)))
