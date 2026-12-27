"""why does the start shape of S1 made again differ from the saved one? s1_start.py ROOT NAME [fast]: "fast" loads fastA first, as run145.py does. Start shape only, nothing measured. Environment: source crest/step/env.sh theoremA N 1"""
import os, sys; D = os.environ["TREE"] + "/design/checks/145_teki_run"; sys.path.insert(0, D)
import numpy as np
if "fast" in sys.argv: import fastA, r3t
import start145 as ST
n = {"S1_24": 16, "S1_36": 24}[sys.argv[2]]; real = np.load(f"{sys.argv[1]}/{sys.argv[2]}/s_000.npz")["c1"]; S2 = ST.uneven(n); mine = ST.equil(S2); d = lambda a, b: float(np.abs(a - b).max()); r = np.random.default_rng(0)
q = [ST.parts(ST.vec(c)) for c in (real, mine, S2)]; other = [ST.equil(S2 + 1e-16*(r.standard_normal(n) + 1j*r.standard_normal(n))) for _ in range(3)]
print(sys.argv[2], "fast" if "fast" in sys.argv else "plain", f"| saved - made again {d(real, mine):.1e} | made again from S2 + 1e-16 noise, against made again:", " ".join(f"{d(o, mine):.1e}" for o in other), f"| force left: saved {ST.left(real):.0e}, made again {ST.left(mine):.0e} | F_m against S2: saved {np.abs(q[0][3] - q[2][3]).max():.0e}, made again {np.abs(q[1][3] - q[2][3]).max():.0e} | area against S2, relative: saved {abs(q[0][4]/q[2][4] - 1):.0e}, made again {abs(q[1][4]/q[2][4] - 1):.0e} | mean: saved {abs((real - S2).mean()):.0e}, made again {abs((mine - S2).mean()):.0e} | S2 - saved {d(S2, real):.1e}")
