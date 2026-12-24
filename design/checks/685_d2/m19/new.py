import numpy as np, sys; sys.dont_write_bytecode=True
sys.path.insert(0,"."); import sform as s
K=s.K; A=lambda x:np.sin(K*x)+.3*np.sin(2*K*x+.7); B=lambda y:np.sin(K*y)+.25*np.cos(3*K*y+.4)
t=np.arange(20000)/20000; Ap=lambda x:np.cos(K*x)+.6*np.cos(2*K*x+.7); Bp=lambda y:np.cos(K*y)-.75*np.sin(3*K*y+.4); U=np.abs(A(t)).max()*np.abs(Bp(t)).max(); V=np.abs(Ap(t)).max()*np.abs(B(t)).max(); print("U %.5f V %.5f"%(U,V))
E0=s.E
for d in (.008,.03,.06):
    for N in (12,24,48):
        tau=d/N/U; p=s.sform(A,B,N,tau); s.E=lambda q:np.asarray(q)**3/6; r=s.sform(A,B,N,tau); s.E=E0; print(d,N,"x %.4e y %.4e | no-node x %.4e y %.4e"%(p+r))
