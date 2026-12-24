import tie,numpy as np,sys,time
R=float(sys.argv[1]); C=np.random.default_rng(20261224).random((5,2)); p=2147483629
for i,(x,y) in enumerate(C):
    for v in 'AB':
        t=time.time()
        try: r=tie.run(R,x,y,v,p,np.random.default_rng(i))
        except AssertionError as e: print(R,i,v,'stop',e,flush=True); continue
        N=r['N']; pos=[z for z in N if z[1]>0]; thin=[z for z in N if z[3]<1e-2]; one=[z[1] for z in N if z[4] and z[2]==1]
        print('R',R,'c%d %.3f %.3f'%(i,x,y),v,'E',r['E'],'cut',len(N),'N_K>0:',len(pos),'max',max(z[1] for z in N),'min area with N_K>0 %.5f'%min([z[3] for z in pos] or [9]),'thin<1e-2: %d, of them N_K>0: %d'%(len(thin),sum(z[1]>0 for z in thin)),'T3 cells',one,'%.0fs'%(time.time()-t),flush=True)
