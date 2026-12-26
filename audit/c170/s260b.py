import sys
src=open('s260_acc.py').read().split("for N in (16,32):")[0]; exec(src)
N=int(sys.argv[1]) if len(sys.argv)>1 else 16
for sp in (50,100,200,400,800):
    h,Th,out=run(N,6,sp)
    print("N=%d 刻み h/%dV："%(N,sp)+" ".join("n=%d R=%.3f e=%.3e"%(i+1,en/((i+1)*Th*pr),en) for i,(en,pr) in enumerate(out)),flush=True)
