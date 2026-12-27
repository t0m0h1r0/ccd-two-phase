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
def _comp(r, d): q = d > 0; return float((np.abs(r)[q]/d[q]).max()) if q.any() else 0.
def trial(S, V):
    """dict(E=[‖V − E V_r‖/‖V‖, 成分ごとの最大 |V − E V_r|/(|E||V_r|)], C=[‖C V‖/(‖C‖‖V‖), 成分ごとの最大 |C V|/(|C||V|)])。ノルムはフロベニウス。C は核を作る時と同じ、1 行を除いた拘束の行。V は列の束か 1 本。
    成分ごとの形を足したのは、V の列の大きさがまちまちで、C の掛からない大きい成分がノルムの相対値を小さく見せるから（記録の sat と同じ形）"""
    Vr = V[kept(S)]; C = R.rows_for_kernel(S.C, S.cv.Nc); e, c = V - S.E @ Vr, C @ V; n = np.linalg.norm(V)
    return dict(E=[float(np.linalg.norm(e)/n), _comp(e, np.abs(S.E) @ np.abs(Vr))], C=[float(np.linalg.norm(c)/(np.linalg.norm(C)*n)), _comp(c, np.abs(C) @ np.abs(V))])
