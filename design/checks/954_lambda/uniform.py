"""Known-answer examples without an interface: one phase on a periodic N x N grid, the scheme's own basis (Space.evalv),
assembly (Space._acc) and mass (G.Pts.gram); and the same discrete space by a 1-D Fourier formula that uses no assembly."""
import math

def matrices(E, N, ph="L"):
    np, R, G = E["np"], E["R"], E["G"]; S = R.Space.__new__(R.Space); S.N = N
    nd = {(i, k): i*N + k for i in range(N) for k in range(N)}; S.nodes = {ph: nd}; S.off = {ph: 0}; S.lut = {ph: np.arange(N*N).reshape(N, N)}
    S.ndof = N*N + (2 if ph == "H" else 0); mu = E["RM"].MU[ph]
    def pts(ng):
        g, w = R.gauss(ng); a = ((np.arange(N)[:, None] + g)/N).ravel(); wa = np.tile(w/N, N)
        X, Y = np.meshgrid(a, a, indexing="ij"); return X.ravel(), Y.ravel(), np.outer(wa, wa).ravel()
    x, y, w = pts(8); u, v, ux, uy, vx, vy, cols = S.evalv(ph, x, y, grads=True)
    A = np.zeros((S.ndof,)*2); S._acc(A, cols, [(ux, ux, 2*mu*w), (vy, vy, 2*mu*w), (uy + vx, uy + vx, mu*w)])
    Mu = np.zeros((S.ndof,)*2); S._acc(Mu, cols, [(u, u, w), (v, v, w)])          # no density (what Space.M is)
    q = G.Pts.__new__(G.Pts); q.p = {ph: pts(12)}; q.w = {ph: np.tile(q.p[ph][2], 2)}
    M = q.gram({ph: G.bmat(S, ph, *q.p[ph][:2])[0]}).toarray()
    Z = np.eye(S.ndof)[:, 1:]                                                    # drop one psi column (constant psi)
    return dict(A=A, M=M, Munweighted=Mu, Z=Z)

def symbol(E, N, nu):
    """largest nu * viscous Rayleigh quotient over the Fourier modes of the same discrete space (h = 1/N)."""
    np, R = E["np"], E["R"]; g, w = R.gauss(8); th = 2*np.pi*np.arange(N)/N; ph = np.exp(1j*np.outer(th, np.arange(-2, 4)))
    f = [ph @ R.S1(g, d).T for d in range(3)]
    m0, m1, m2 = [(np.abs(a)**2) @ w for a in f]; c = ((np.conj(f[0])*f[2]).real) @ w
    num = 4*np.outer(m1, m1) + np.outer(m0, m2) + np.outer(m2, m0) - 2*np.outer(c, c); den = np.outer(m1, m0) + np.outer(m0, m1)
    num[0, 0], den[0, 0] = 0, 1
    q = num/den*N**2*nu; j = np.unravel_index(np.argmax(q), q.shape)
    return float(q[j]), [float(th[j[0]]/math.pi), float(th[j[1]]/math.pi)]
