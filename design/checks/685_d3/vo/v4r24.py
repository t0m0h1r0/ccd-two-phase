# driver (N=24 only: closing instruction of 2026-12-24); if (c) is exceeded anywhere, finish the 8 line positions of that placement and N, then stop
import subprocess,sys,json,os
for N in ('24',):
    for p in '0123':
        r=subprocess.run([sys.executable,'v4.py',p,N]).returncode
        if r: sys.exit(r)
        V=json.load(open('val4.json')); ex=[k for k,v in V.items() if max(v['theta'],v['theta0'])>1/8]
        if ex: print('STOP: (c) exceeded in',len(ex),'rows',flush=True); sys.exit(3)
