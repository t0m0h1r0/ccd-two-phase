"""n = 64 variant of q1_run.flow (same code path, n = 64)."""
import json, os, sys
sys.path.insert(0, os.getcwd()); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from prototypes.mac_v3 import q1_curvature as Q
Q.install()
from prototypes.mac_v3.stage1 import drop_run
est, out = sys.argv[1], sys.argv[2]
Q._STATS.update(cells=0, fallback=0)
rec, _ = drop_run(n=64, curvature="q1:" + est, advect=True)
keep = {k: rec.get(k) for k in ("status", "blew", "steps", "steps_planned", "dt", "parasitic_all", "parasitic", "parasitic_t1", "drift_all", "div_max", "seconds", "rho")}
keep.update(est=est, advect=True, n=64, window_cells=Q._STATS["cells"], window_fallback=Q._STATS["fallback"])
json.dump(keep, open(out, "w"), indent=1); print(json.dumps(keep))
