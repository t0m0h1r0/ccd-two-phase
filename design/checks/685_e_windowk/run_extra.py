# R = 1.25: after mu0 = 0.003 did not close within 3e7 cells. (a) mu0 = 0.001 (the line of the reading table) with the same budget; (b) mu0 = 0.003 with 2e8 cells.
import json, k_check as k
M = k.all_M(1.25, 800)
for mu, mc in ((0.001, 30_000_000), (0.003, 200_000_000)):
    print('R=1.25 mu0=%g maxcells=%.0e:' % (mu, mc), json.dumps(k.certify(M, mu, maxcells=mc)), flush=True)
