import sys
src=open('s260_acc.py').read().split("for N in (16,32):")[0]; exec(src)
N=int(sys.argv[1]); sp=int(sys.argv[2]); nper=int(sys.argv[3])
h,Th,out=run(N,nper,sp)
sel=[1,2,4,8,16,24,32]
print("N=%d 刻み h/%dV："%(N,sp)+" ".join("n=%d:%.4e"%(n,out[n-1][0]) for n in sel if n<=nper),flush=True)
print("全 n："+" ".join("%d:%.4e"%(i+1,en) for i,(en,pr) in enumerate(out)))
