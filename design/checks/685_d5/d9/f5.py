exec(open('fh.py').read().split('def show')[0])
src=open('fh.py').read().split('def exk')[1].split('for nm,bp')[0].replace(".max()\n","\n").replace("return abs(","return (");exec('def exk'+src)
o=[]
for N in(24,48,96,192):
    CUR=(True,False);H,fn,Pk,b,kt,chk,x=run(N,True,False);d=exk(N,fn)
    d=d[0] if isinstance(d,tuple) else d
    s=np.arange(N)[:,None]+gs;s=s.ravel()/N;w=np.tile(ws,N)/N
    k=np.arange(1,4*N);c=np.exp(-2j*np.pi*np.outer(k,s))@(w*d);d0=d-w@d
    o.append((1/N,abs(d).max(),np.sqrt(w@d0**2),np.sqrt(2*(abs(c)**2/k).sum()),np.sqrt(2*(abs(c)**2/k**2).sum())))
o=np.array(o);print(o[:,1:].T);print(np.round((np.log(o[:-1,1:]/o[1:,1:])/np.log(2)).T,2))
for N in(24,48,96):
    B0=B(N,0);w=np.tile(ws,N)/N;s=((np.arange(N)[:,None]+gs).ravel())/N
    k=np.r_[-np.arange(1,4*N)[::-1],np.arange(1,4*N)];E=np.exp(2j*np.pi*np.outer(s,k))
    P=B0@solve((B0.T*w)@B0,(B0.T*w)@E);T=(E.conj().T*w)@P
    print(N,np.linalg.norm(T*np.sqrt(abs(k))[None,:]/np.sqrt(abs(k))[:,None],2))
