"""run_ratio.py crest190.py N 密度比 出力の所：台本を 1 字も替えずに、引数 rhoL = 1/密度比 で全部の歩。誤差は計算しない"""
import sys, os, time, hashlib, resource, importlib.util, numpy as np
SRC, N, ratio, out = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
print(hashlib.sha256(open(SRC, 'rb').read()).hexdigest(), flush=True)
s = importlib.util.spec_from_file_location('m', SRC); C = importlib.util.module_from_spec(s); s.loader.exec_module(C)
os.makedirs(out, exist_ok=True); r = C.Run(N, C.Prob(rhoL=1/ratio)); t0 = time.time()
sv = lambda: np.savez(f'{out}/s_{r.n:03d}.npz', c=r.c, y=r.y, t=r.t, N=N, ratio=ratio); sv(); print('rho', r.pr.rho, 'mu', r.pr.mu, 'w', r.wK, 'steps', r.nstep, flush=True)
for _ in range(r.nstep):
    L = r.step(); sv(); print(r.n, '%.0fs' % (time.time()-t0), 'newton', L['newton'][0], 'theta', [len(h)-1 for h in L['theta']], flush=True)
print('done peak MB %.0f' % (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024))
