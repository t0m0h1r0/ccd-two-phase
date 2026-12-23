import numpy as np
exec(open('design/checks/685_a8_spacing.py').read().split('def march')[0].replace('__file__','__file__'))
for N in (64,128,256):
    P,Q,R,Ph,W=basis(N,10)
    M=(Ph*W[:,None]).T @ Ph; B=(Ph*W[:,None]).T @ Q; G=(Q*W[:,None]).T @ Q
    S=B.T @ np.linalg.solve(M,B)
    ew,ev=np.linalg.eigh(G); k=ew>1e-12*ew[-1]; T=ev[:,k]/np.sqrt(ew[k])
    lam=np.linalg.eigvalsh(T.T @ S @ T)
    B2=(P*W[:,None]).T @ Q; S2=B2.T @ np.linalg.solve((P*W[:,None]).T @ P,B2); l2=np.linalg.eigvalsh(T.T @ S2 @ T)
    print(N,"beta half-shift %.6f"%np.sqrt(lam.min()),"unshifted %.1e"%np.sqrt(max(l2.min(),0)))
