import sys; a=sys.argv[1:]; sys.argv=['x']; from t6 import *
for N,j in ((48,3),(72,1),(72,2),(72,3)):
    o=meas(N,'theta',j/8); k=max(o,key=lambda K:o[K][0]); q=max(o,key=lambda K:o[K][1]); print(N,j/8,'eps %.2e'%o[k][0],k,'s %.2e'%o[q][1],q,flush=True)
