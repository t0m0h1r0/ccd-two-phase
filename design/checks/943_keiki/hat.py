"""結びの表 E（r2space.build_ext）から：残した列の行、作り直した係数 ŷ = E y_r、外の節点の外れ z、試しの側の 2 つの相対値。読むだけ（空間に何も書かない）。"""
import numpy as np, r2space as R
def kept(S):
    """E の列ごとの、残した行の番号（E のその行は恒等）"""
    r = np.full(S.E.shape[1], -1)
    for p in ("L", "H"):
        for j, c in S.ext_rows[p][0].items(): r[c] = S.off[p] + (len(S.nodes[p]) + j[1] if j[0] == "const" else S.nodes[p][j])
    if (r < 0).any() or not np.array_equal(S.E[r], np.eye(len(r))): raise RuntimeError("the kept rows of E are not the identity")
    return r
def hat(S, y): return S.E @ y[kept(S)]
def z(S, y):
    """[(Σ_外 |z_j|²)^{1/2}, 比べる大きさ (Σ_外 |ŷ_j|²)^{1/2}]"""
    r = kept(S); o = np.ones(S.ndof, bool); o[r] = False; h = S.E @ y[r]; return [float(np.linalg.norm((y - h)[o])), float(np.linalg.norm(h[o]))]
def trial(S, V):
    """[‖V − E V_r‖/‖V‖, ‖C V‖/(‖C‖ ‖V‖)]（フロベニウス。C は核を作る時と同じ、1 行を除いた拘束の行）。V は列の束か 1 本"""
    n = np.linalg.norm(V); C = R.rows_for_kernel(S.C, S.cv.Nc); return [float(np.linalg.norm(V - S.E @ V[kept(S)])/n), float(np.linalg.norm(C @ V)/(np.linalg.norm(C)*n))]
