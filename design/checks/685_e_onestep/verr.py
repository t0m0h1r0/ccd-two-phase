"""E: velocity error of the end field of one step.  usage (env as run.sh): verr.py DIR..."""
import os, sys, json, math, numpy as np
RUNS = sys.argv[1:]; sys.argv = ['ta.py', '--lib']; A = os.environ['TADIR']
if int(os.environ.get('EXT3', 0)): import ext3
src = open(A + '/ta.py').read(); exec(src[:src.index("def check():")].replace("T3.NTH == 64*NC", "T3.NTH == int(os.environ['NTH'])"))
for d in RUNS:
    z = np.load(d + '/s_001.npz'); S = RM.space(z['c1'])['S']; o = {}
    for p in 'LH':
        x, zz, w = S.pts[p]; u, v, bad = T3.vel(S, p, z['y1'], x, zz); a, b = D.uref(x, zz, TAU); o[p] = (math.sqrt(w @ ((u-a)**2 + (v-b)**2)), float(np.hypot(u-a, v-b).max()))
    print(d.split('/')[-1], ' '.join('%s L2 %.6e max %.3e' % (p, *o[p]) for p in 'LH'))
