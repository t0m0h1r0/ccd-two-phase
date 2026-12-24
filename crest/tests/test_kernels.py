"""The point-work kernels against the definition (sum over the 36 + 2 local functions in 80-bit arithmetic) on a small artificial space. No research script is needed. Variants whose module is missing are skipped."""
import importlib
import numpy as np, pytest
LD = np.longdouble
F = np.array([[4, 80, 192, 80, 4, 0], [-18, -144, 0, 144, 18, 0], [33, 48, -162, 48, 33, 0], [-31, 65, -10, -50, 25, 1], [15, -60, 90, -60, 15, 0], [-3, 15, -30, 30, -15, 3]])/360   # xi^p coefficients of phi~ (offsets -2..3)
N = 8; RNG = np.random.default_rng(3); LUT = np.arange(N*N).reshape(N, N); X, Z, W = RNG.random((3, 400)); MU, RHO, TAU = .3, 2.5, .02
SPACES = {"outer": (LUT, 5, 2, 5 + N*N + 2), "inner": (LUT, 0, 0, N*N)}
Y = {k: RNG.standard_normal(s[3])*.03 for k, s in SPACES.items()}
@pytest.fixture(params=["k_numpy", "k_numba", "k_rust"])
def K(request):
    try: return importlib.import_module("crest_proto." + request.param)
    except ImportError: pytest.skip(request.param + " is not installed")
def rows(s, x, z, d=0):
    """columns u, v (d = 0) or u_x, u_y + v_x (d = 1) at the points, from the definition"""
    lut, off, nc, nd = s; i, k = np.floor(x*N).astype(int), np.floor(z*N).astype(int); f = F.astype(LD); fall = lambda p, e: LD(np.prod(np.arange(p - e + 1, p + 1))) if p >= e else LD(0)
    b = lambda t, e: sum(fall(p, e)*t[:, None]**max(p - e, 0)*f[p] for p in range(6))*LD(N)**e; a, c = [b(x*LD(N) - i, e) for e in range(3)], [b(z*LD(N) - k, e) for e in range(3)]; U, V = np.zeros((2, len(x), nd), LD)
    for p in range(6):
        for q in range(6):
            j = lut[(i + p - 2) % N, (k + q - 2) % N]; on = j >= 0; r = np.flatnonzero(on); j = off + j   # a node without a number contributes nothing
            if d: U[r, j[on]] += (a[1][:, p]*c[1][:, q])[on]; V[r, j[on]] += (a[0][:, p]*c[2][:, q] - a[2][:, p]*c[0][:, q])[on]
            else: U[r, j[on]] += (a[0][:, p]*c[1][:, q])[on]; V[r, j[on]] -= (a[1][:, p]*c[0][:, q])[on]
    if nc and not d: U[:, off + N*N] = 1; V[:, off + N*N + 1] = 1
    return U, V
close = lambda a, b, tol=1e-13: np.abs(np.asarray(a) - b).max() <= tol*np.abs(b).max()
@pytest.mark.parametrize("ph", SPACES)
def test_velocity_and_carry(K, ph):
    s, y = SPACES[ph], Y[ph]; U, V = rows(s, X, Z); u, v, bad = K.vel(s, y, X, Z, F); assert close(u, U @ y) and close(v, V @ y) and not np.any(bad)
    x, z = X.astype(LD), Z.astype(LD)
    for _ in range(60): U, V = rows(s, (X + x)/2, (Z + z)/2); x, z = X + LD(TAU)*(U @ y), Z + LD(TAU)*(V @ y)
    a, b, ch, it, bad = K.carry(s, y, X, Z, TAU, F); assert np.abs(a - x).max() < 1e-15 and np.abs(b - z).max() < 1e-15 and ch < 8e-16
@pytest.mark.parametrize("holes", [0, 2])
@pytest.mark.parametrize("ph", SPACES)
def test_matrices_and_load(K, ph, holes):
    s, y = SPACES[ph], Y[ph]; q = LUT.copy(); q[3, 3:3 + holes] = -1; s = (q,) + s[1:]; nd = s[3]; U, V = rows(s, X, Z); w = W.astype(LD)[:, None]; M = np.zeros((nd, nd)); K.assemble(s, X, Z, W, RHO, F, M); assert close(M, RHO*(U.T @ (w*U) + V.T @ (w*V)))
    D, S = rows(s, X, Z, 1); A = np.zeros((nd, nd)); K.viscous(s, X, Z, W, MU, F, A); assert close(A, 4*MU*(D.T @ (w*D)) + MU*(S.T @ (w*S)))
    tu, tv = RNG.random((2, len(X))); r = np.zeros(nd); K.load(s, X, Z, W, RHO, tu, tv, y, F, r); assert close(r, RHO*(U.T @ (W*(tu - U @ y)) + V.T @ (W*(tv - V @ y))))
def test_missing_node_is_reported(K):
    s, y = SPACES["inner"], Y["inner"]; q = LUT.copy(); q[3, 3] = -1; assert np.any(K.vel((q,) + s[1:], y, X, Z, F)[2])
    q = F.copy(); q[3, 2] *= 1 + 1e-8; U, V = rows(s, X, Z); assert not close(K.vel(s, y, X, Z, q)[0], U @ y)                # the test sees a wrong table
