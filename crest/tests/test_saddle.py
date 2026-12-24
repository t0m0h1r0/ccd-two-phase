"""Saddle against a dense null-space solution on a random problem, and its stops."""
import numpy as np, pytest, scipy.linalg as sl
sd = pytest.importorskip("crest_proto.saddle")
def problem(n=60, k=50, m=7, seed=1): r = np.random.default_rng(seed); A = r.standard_normal((n, n)); return A @ A.T + n*np.eye(n), r.standard_normal((n, k)), r.standard_normal((m, n)), r.standard_normal(n)
def test_solution_and_dual_norm():
    G, E, C, b = problem(); Z = E @ sl.null_space(C @ E); H = Z.T @ G @ Z; y = Z @ np.linalg.solve(H, Z.T @ b); s = sd.Saddle(G, E, C); z, h = s.solve(lambda v: b - G @ v, C, np.zeros(len(b)), 3)
    assert np.abs(z - y).max() < 1e-12*np.abs(y).max() and np.abs(C @ z).max() < 1e-12 and h[-1] < 1e-12
    B = np.stack([b, 2*b], 1); assert np.abs(s.apply(B)[:, 1] - 2*y).max() < 1e-11*np.abs(y).max()
    q = np.sqrt((Z.T @ b) @ np.linalg.solve(H, Z.T @ b)); assert abs(s.dual(b)/q - 1) < 1e-10; assert s.dual(C.T @ np.full(len(C), 1e6)) < 1e-7       # a pure multiplier has no dual norm
def test_start_off_the_constraint():
    G, E, C, b = problem(); Z = E @ sl.null_space(C @ E); y = Z @ np.linalg.solve(Z.T @ G @ Z, Z.T @ b); y0 = E @ np.random.default_rng(2).standard_normal(E.shape[1]); assert np.abs(C @ y0).max() > 1
    z, h = sd.Saddle(G, E, C).solve(lambda v: b - G @ v, C, y0, 4); assert np.abs(z - y).max() < 1e-10*np.abs(y).max() and np.abs(C @ z).max() < 1e-11
def test_stops():
    G, E, C, b = problem(); C[3] = C[2]*(1 + 1e-9)
    with pytest.raises((sd.Singular, np.linalg.LinAlgError)): sd.Saddle(G, E, C)
    G, E, C, b = problem(); G = G - 1e4*np.outer(E[:, 0], E[:, 0])
    with pytest.raises(sd.Singular): sd.Saddle(G, E, C)
