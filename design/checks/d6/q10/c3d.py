import numpy as np
src=open('c3c.py').read().split("exec(src);")[0].replace("range(3*ns//4+1,ns+1,st)","range(1,ns+1,st)").replace("ns//4//150","2")
exec(src); exec(src.split('@@')[0]) if False else None
src2=globals()['src']; exec(src2)
for N in (32,48):
    o,res,mn,ns=run(N,c=.2); per=5*N; n=o[:,0]
    # 1 列めが歩の番号か時刻かを確かめて使う
    if n.max()<2: n=np.round(n*ns/n.max())
    b=((n-1)//per).astype(int)
    print(N,'ns',ns,[(int(k),'%.2e'%np.sqrt(np.mean(o[b==k,1]**2))) for k in np.unique(b)],flush=True)
