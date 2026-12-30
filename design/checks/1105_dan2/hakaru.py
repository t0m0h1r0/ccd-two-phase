# 格子 48 の作った状態 1 つの秒と最大メモリ（台本 1 本ずつ別の過程で測る）
import sys, json, time, resource, importlib.util
import numpy as np
def load(name, path):
    s = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
which, root, kazu = sys.argv[1], sys.argv[2], sys.argv[3]  # root：1105a-1230・1105b-1230（各枝の作業の木）を置いた所
B = load("yb", root + "/1105b-1230/design/checks/1105_yomi_b/yomi.py")
T = load("tb", root + "/1105b-1230/design/checks/1105_yomi_b/tameshi.py") if which == "b" else None
kz = json.load(open(kazu))
if which == "b":
    c = T.shape980(48, kz); y = T.y_random(c, 48); rho = T.RHO
    t = time.time(); T.Y.read_state(c, y, 48, rho); dt = time.time() - t
else:
    sys.path.insert(0, root + "/1105a-1230/design/checks/1105_yomi_a")
    import yomi as A, tameshi as TA
    c = TA.katachi(48); y = TA.noise(c, 48, 1105, 3e-2)
    t = time.time(); A.read_state(c, y, 48, TA.RHO); dt = time.time() - t
print("script %s grid48 sec %.2f maxrss_MB %.0f" % (which, dt, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024))
