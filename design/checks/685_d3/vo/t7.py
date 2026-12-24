import sys; sys.argv=['x']; from t6 import *
for N in NS:
    B=meas(N,'vortex'); T=meas(N,'theta'); D=1.8/N
    for i,nm in ((0,'eps'),(1,'s')):
        k=sorted(T,key=lambda K:-T[K][i])[:3]; kb=max(B,key=lambda K:B[K][i]); print(N,nm,'| max K of B',kb,'%.2e'%B[kb][i],'|',' '.join('%s T %.2e B %.2e B/T %.2f (T-B)N^4 %.2e'%(K,T[K][i],B[K][i],B[K][i]/T[K][i],(T[K][i]-B[K][i])*N**4) for K in k+[K for K in ((0,18),(1,18)) if K not in k]),flush=True)
