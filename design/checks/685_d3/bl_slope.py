from bl import *
S=[.003,.01,.02,.04,.07,.11,.16,.22,.28,.34,.4,.46,.499,.501,.56,.62,.68,.74,.8,.86,.92,.96,.985,.997]; al=[]
for s in S:
    v=[(o[1],o[1]/o[0],r,k/8) for r in(2.346,3.066) for k in range(8) for o in[model(s,1.,r,k/8,16,True)]]; m=min(v); al.append(m[0]); print(s,'%.4f 比 %.3f'%(m[0],min(x[1] for x in v)),m[2:],flush=True)
print('最小',min(al),'MB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024)
