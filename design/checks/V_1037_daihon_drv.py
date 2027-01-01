"""V の確かめ：env.sh theoremA 24 1 と同じ環境を置き、メモリの上限を付け、門（envgate.py）を通して、台本の写しを流す。  drv.py STEP 写し 出力 動き 上限MB"""
import os, resource, sys
step, sc, out, mode, mb = sys.argv[1:6]
resource.setrlimit(resource.RLIMIT_AS, (int(mb)*2**20,)*2)
for k in list(os.environ):
    if k not in ("PATH", "HOME", "LANG"): del os.environ[k]
os.environ.update(N="24", NC="16", NTH="1024", M="24", RHO="1e2", RV="1", CASE="tgs", WT="mass", PAD="1", NGQ="12", NGCT="24", XCROSS="1", R2DROPN="1", FINALPROJ="ne", R2ETA="0", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
assert "D.uref = None" in open(sc, encoding="utf-8").read(), "一定の速度の写しでない"
sys.path[:0] = ["", step]
# 決められた仮想環境に scipy が無いので、読み込まれる所で使う 6 つだけを numpy で置く（ほかを呼べば止まる）
import types, numpy as np
def _nashi(*a, **k): raise RuntimeError("scipy の代わりに無い関数")
def _eigh(K, M): L = np.linalg.cholesky(M); A = np.linalg.solve(L, np.linalg.solve(L, K).T); w, Q = np.linalg.eigh((A + A.T)/2); return w, np.linalg.solve(L.T, Q)
s, la, sps, ig = (types.ModuleType(n) for n in ("scipy", "scipy.linalg", "scipy.sparse", "scipy.integrate"))
la.lu_factor = lambda A: A; la.lu_solve = np.linalg.solve; la.cho_factor = lambda A: A; la.cho_solve = np.linalg.solve; la.eigh = _eigh; la.qr = _nashi; sps.csr_matrix = sps.diags = sps.vstack = _nashi; ig.solve_ivp = _nashi
s.__version__ = "numpy での代わり"; s.linalg, s.sparse, s.integrate = la, sps, ig; sys.modules.update({"scipy": s, "scipy.linalg": la, "scipy.sparse": sps, "scipy.integrate": ig})
import envgate
sys.exit(envgate.main([sc, out, mode]))
