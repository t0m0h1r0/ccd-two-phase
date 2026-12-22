"""研究 #482 B 7959927105：K* の読みの重み w_L を替えた時の、界面の力の偽の速度（C、代用の S。482_nc_check.py を読み込む）。
荷重 ∮G (w_L v_L + (1−w_L) v_H)·n、G = q（滑らかな周期の関数）。参照は同じ w の Nc = 96。N = 32・固定の円・射影 1 回。
既知の答えの行：r = 1 は β = ½ なので w = β と w = ½ が同じ。"""
import importlib.util
import numpy as np
from scipy.linalg import svd

s = importlib.util.spec_from_file_location("m", __file__.replace("482_kstar_weights", "482_nc_check"))
m = importlib.util.module_from_spec(s); s.loader.exec_module(m)
N = 32
M, _ = m.assemble(N, lambda x, y: (0 * x, 0 * x))
T = [m.whiten(M[0], 1e-12), m.whiten(M[1], 1e-12)]
cache = {}


def solve(Nc, r, w):
    if Nc not in cache:
        Bn, _, load = m.curve(N, Nc, False)
        Qc = np.linalg.qr(np.column_stack([np.ones(Nc), np.eye(Nc)[:, :-1]]))[0][:, 1:]
        cache[Nc] = (Qc.T @ Bn, load)
    B, load = cache[Nc]
    C = np.hstack([B @ T[0], -B @ T[1] / np.sqrt(r)])
    _, _, Vt = svd(C, full_matrices=False)
    d = np.concatenate([w * T[0].T @ load, (1 - w) * T[1].T @ load / np.sqrt(r)])
    a = d - Vt.T @ (Vt @ d)
    n0 = T[0].shape[1]
    return a[:n0], a[n0:] / np.sqrt(r)


for r in (1.0, 1e3, 1e6):
    beta = 1.0 / (1.0 + r)
    for name, w in (("1/2", 0.5), ("0(重い側)", 0.0), ("beta", beta)):
        ref = solve(96, r, w)
        line = f"r={r:.0e} w_L={name:10s} |u_L|={np.linalg.norm(ref[0]):.3e}"
        for Nc in (16, 32, 48):
            u = solve(Nc, r, w)
            line += f" | Nc={Nc} dL={np.linalg.norm(u[0] - ref[0]):.2e} dH={np.linalg.norm(u[1] - ref[1]):.2e}"
        print(line)
