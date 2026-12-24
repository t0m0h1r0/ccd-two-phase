from m import *
R=np.random.default_rng(21)
for r in (20.,5.):
    q=[]
    for z in range(36):
        c0=tuple(R.random(2)); a=R.random()*np.pi/2; ph=Ph(c0,r,True); ct=(int(np.floor(c0[0]+r*np.cos(a))),int(np.floor(c0[1]+r*np.sin(a))))
        q.append(need(ph,ct,3,(.002*np.cos(a),.002*np.sin(a)))[0])
    q=np.array(q); print(r,'c_need min %.1e med %.1e 90%% %.1e max %.1e frac>8 %.2f'%(q.min(),np.median(q),np.quantile(q,.9),q.max(),(q>8).mean()),flush=True)
