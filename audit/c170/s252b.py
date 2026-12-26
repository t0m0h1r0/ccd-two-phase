import numpy as np
exec(open('s252_sj.py').read().split("if __name__")[0])
T=0.1; r=10.0
res=[]
lam,V,bh=eig(32,r)
for m in (2048,4096,8192,16384):
    e2,em,_=err(lam,V,bh,T,m); res.append((m,e2,em)); print("N=32 m=%d ντ/h²=%.3f：L2=%.3e 最大=%.3e"%(m,T*32*32/m,e2,em),flush=True)
for a,b in zip(res[:-1],res[1:]): print("  傾き %d→%d：L2 %.2f 最大 %.2f"%(a[0],b[0],-slope(a[1],b[1],a[0],b[0]),-slope(a[2],b[2],a[0],b[0])))
rr=[]
for N in (16,32,64,128):
    lam,V,bh=eig(N,r); e2,em,_=err(lam,V,bh,T,16384); rr.append((N,e2,em)); print("m=16384 N=%d ντ/h²=%.4f：L2=%.3e 最大=%.3e"%(N,T*N*N/16384,e2,em),flush=True)
for a,b in zip(rr[:-1],rr[1:]): print("  N の傾き %d→%d：L2 %.2f 最大 %.2f"%(a[0],b[0],slope(a[1],b[1],a[0],b[0]),slope(a[2],b[2],a[0],b[0])))
