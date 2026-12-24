"""#685 task j (B 8039026619): is the term linear in the tangential residual in lemma (K-c) sharp?  Curve-only model, no flow.
usage: 685_row3.py tools|static|dynamic
K* (note 186): zeta in curve space, (a) <phi_m, zeta.n> = <phi_m, a d_s g>, (b) int zeta.X' dsigma = 0, (c) int (mu_m - mu_{m+1}) X'.zeta' dsigma = 0, mu = phi shifted by half a node.
q = tangential node values; E[q] = (sum q_j t_j phi_j).n  (the normal part that a tangential error makes, proof step 4); f in V (node values of nu^h).
C(f,q) = <d_s f, d_s eta(E[q])> + <d_s E[q], d_s eta(f)>,  eta(g)=zeta(g).n.   sup |C| / (|d_s f| |d_s q|) over f (no constant), q (no constant): exact, by SVD."""
import sys, numpy as np, scipy.linalg as sl
PIECE = np.array([[1/90,-1/20,11/120,-31/360,1/24,-1/120],[2/9,-2/5,2/15,13/72,-1/6,1/24],[8/15,0,-9/20,-1/36,1/4,-1/12],[2/9,2/5,2/15,-5/36,-1/6,1/12],[1/90,1/20,11/120,5/72,1/24,-1/24],[0,0,0,1/360,0,1/120]])
def phi(t, d=0):
    t = np.asarray(t, float); j = np.floor(t).astype(int); a = 2 - j; ok = (a >= 0) & (a <= 5); out = np.zeros(t.shape); x = (t - j)[ok]
    out[ok] = (np.stack([np.prod(range(p - d + 1, p + 1))*x**max(p - d, 0) if p >= d else 0*x for p in range(6)], -1)*PIECE[a[ok]]).sum(-1); return out
NG = 8; gx, gw = np.polynomial.legendre.leggauss(NG)
def grid(N):
    s = (np.arange(N)[:, None] + (gx + 1)/2).ravel(); w = np.tile(gw/2, N); return s, w
def basis(s, N, shift=0.):
    d = (s[:, None] - np.arange(N)[None, :] - shift + N/2) % N - N/2; return phi(d), phi(d, 1)
def curve(N, kind):
    th = 2*np.pi*np.arange(N)/N
    z = {'circle': np.exp(1j*th), 'ellipse': 1.3*np.cos(th) + .8j*np.sin(th)}[kind]
    B, _ = basis(np.arange(N).astype(float), N); return np.linalg.solve(B, z)   # interpolates the exact curve at the nodes
def setup(N, kind, amode, half=.5):
    s, w = grid(N); P, dP = basis(s, N); c = curve(N, kind); X = P @ c; Xp = dP @ c; rho = np.abs(Xp); t = Xp/rho; n = -1j*t
    a = {'one': np.ones_like(s), 'cos': np.cos(2*np.pi*s/N), 'mix': 1 + np.cos(2*2*np.pi*s/N)}[amode]
    M1, dM = basis(s, N, half); ds = w*rho
    # unknown z = (zx, zy)
    A1 = np.hstack([P.T @ (ds[:, None]*(n.real[:, None]*P)), P.T @ (ds[:, None]*(n.imag[:, None]*P))])
    A2 = np.hstack([(w*Xp.real) @ P, (w*Xp.imag) @ P])[None, :]
    D = M1 - np.roll(M1, -1, axis=1)
    A3 = np.hstack([D.T @ (w[:, None]*(Xp.real[:, None]*dP)), D.T @ (w[:, None]*(Xp.imag[:, None]*dP))])[:-1]
    Amat = np.vstack([A1, A2, A3]); lu = sl.lu_factor(Amat)
    Pn, dPn = basis(np.arange(N).astype(float), N); cp = dPn @ c; tn = cp/np.abs(cp)
    def eta(G, dG):   # G, dG: columns of g and d g / d sigma on the quadrature points
        rhs = np.zeros((Amat.shape[0], G.shape[1])); rhs[:N] = P.T @ (ds[:, None]*(a/rho)[:, None]*dG); z = sl.lu_solve(lu, rhs)
        zn = n.real[:, None]*(P @ z[:N]) + n.imag[:, None]*(P @ z[N:])
        return zn, z
    # d_sigma of zeta.n = zeta'.n + zeta.n'
    Xpp = dd(s, N) @ c
    tp = Xpp/rho - Xp*(np.conj(Xp)*Xpp).real/rho**3; npr = -1j*tp
    def deta(z):
        zx, zy = P @ z[:N], P @ z[N:]; dzx, dzy = dP @ z[:N], dP @ z[N:]
        return n.real[:, None]*dzx + n.imag[:, None]*dzy + npr.real[:, None]*zx + npr.imag[:, None]*zy
    # E[q]_j = (t_j . n(sigma)) phi_j
    dot = (tn[None, :].real*n.real[:, None] + tn[None, :].imag*n.imag[:, None]); ddot = tn[None, :].real*npr.real[:, None] + tn[None, :].imag*npr.imag[:, None]
    E = dot*P; dE = ddot*P + dot*dP
    return dict(s=s, w=w, rho=rho, ds=ds, P=P, dP=dP, E=E, dE=dE, eta=eta, deta=deta, lu=lu, A=Amat, N=N)
def dd(s, N):
    d = (s[:, None] - np.arange(N)[None, :] + N/2) % N - N/2; return phi(d, 2)
def gram_inv_half(G):
    lam, V = np.linalg.eigh(G); keep = lam > 1e-10*lam.max(); assert (~keep).sum() == 1, "only the constant is dropped"; return V[:, keep]/np.sqrt(lam[keep])
def forms(S, which='cross'):
    w, rho = S['w'], S['rho']; dsig = (w/rho)          # <d_s f, d_s g> ds = f' g' / rho dsigma
    zP = S['eta'](S['P'], S['dP'])[1]; zE = S['eta'](S['E'], S['dE'])[1]; dhP, dhE = S['deta'](zP), S['deta'](zE)
    G = S['dP'].T @ (dsig[:, None]*S['dP']); W = gram_inv_half(G)
    if which == 'cross': M = S['dP'].T @ (dsig[:, None]*dhE) + (S['dE'].T @ (dsig[:, None]*dhP)).T
    else: M = S['dP'].T @ (dsig[:, None]*dhP); M = (M + M.T)/2
    return np.linalg.svd(W.T @ M @ W, compute_uv=False)[0]
def tools():
    for half, name in ((.5, 'half shift'), (0., 'no shift (control: must grow like N)')):
        print('T0 sup |<f, eta f>|/|d_s f|^2, ellipse, a=mix,', name, ['%.3f' % forms(setup(N, 'ellipse', 'mix', half), 'self') for N in (32, 64, 128, 256)])
    S = setup(64, 'circle', 'one'); f = np.random.default_rng(0).standard_normal((64, 1)); G, dG = S['P'] @ f, S['dP'] @ f; z = S['eta'](G, dG)[1]
    print('T1 solve residual', float(np.abs(S['A'] @ z - np.vstack([S['P'].T @ (S['ds'][:, None]*dG/S['rho'][:, None]), np.zeros((64, 1))])).max()))
    q = np.ones((64, 1)); print('T2 constant tangential q on the circle: |E| max %.2e (a rotation; its normal part must be near 0)' % np.abs(S['E'] @ q).max())
def static():
    for kind in ('circle', 'ellipse'):
        for am in ('one', 'cos', 'mix'):
            v = {N: forms(setup(N, kind, am)) for N in (32, 64, 128, 256, 384)}
            sl_ = [np.log(v[a]/v[b])/np.log(b/a) for a, b in ((64, 128), (128, 256), (256, 384))]
            print(kind, am, ' '.join('N%d %.3e' % kv for kv in v.items()), '| slope vs h:', ' '.join('%.2f' % x for x in sl_))
def dynamic():
    for kind, am in (('circle', 'cos'), ('ellipse', 'mix')):
        for mode in ('coherent-worst', 'random'):
            out = []
            for N in (32, 64, 128, 256):
                S = setup(N, kind, am); w, rho = S['w'], S['rho']; dsig = w/rho; H = 2*np.pi/N
                zP = S['eta'](S['P'], S['dP'])[1]; zE = S['eta'](S['E'], S['dE'])[1]; M = S['P'].T @ (S['ds'][:, None]*S['P']); PT = S['P'].T @ (S['ds'][:, None]*np.ones_like(S['ds'])[:, None])
                S_ = S
                def proj(z):      # L2(ds) projection of zeta.n onto V, as node values
                    s_ = S_
                    c = curve(N, kind); Xp = s_['dP'] @ c; t = Xp/np.abs(Xp); n = -1j*t
                    val = n.real[:, None]*(s_['P'] @ z[:N]) + n.imag[:, None]*(s_['P'] @ z[N:])
                    return np.linalg.solve(M, s_['P'].T @ (s_['ds'][:, None]*val))
                A = proj(zP); B = proj(zE)          # d nu/dt = -(A nu + B q),  nu_total = P nu + E q
                G = S['dP'].T @ (dsig[:, None]*S['dP']); W = gram_inv_half(G)
                if mode == 'coherent-worst':
                    Mx = S['dP'].T @ (dsig[:, None]*S['deta'](zE)) + (S['dE'].T @ (dsig[:, None]*S['deta'](zP))).T
                    q1 = W @ np.linalg.svd(W.T @ Mx @ W)[2][0]
                rng = np.random.default_rng(1); T = 1.0; steps = int(np.ceil(T/(0.45*H*H)))
                tau = T/steps; lhs = np.eye(N) + tau/2*A; lu = sl.lu_factor(lhs); nu = np.zeros(N); q = np.zeros(N); St = 0.; worst = 0.
                for k in range(steps):
                    if mode == 'random': r = W @ rng.standard_normal(W.shape[1]); r /= np.sqrt(r @ G @ r)
                    else: r = q1
                    sig = r/steps; qn = q + sig; St += np.sqrt(sig @ G @ sig + sig @ sig*H)
                    nu = sl.lu_solve(lu, nu - tau/2*(A @ nu) - tau*(B @ ((q + qn)/2))); q = qn
                    tot_d = S['dP'] @ nu + S['dE'] @ q; worst = max(worst, float(np.sqrt(dsig @ tot_d**2)))
                out.append((N, worst/St))
            sl_ = [np.log(out[i][1]/out[i + 1][1])/np.log(2) for i in range(len(out) - 1)]
            print(kind, am, mode, ' '.join('N%d %.3e' % o for o in out), '| slope vs h:', ' '.join('%.2f' % x for x in sl_))
if __name__ == '__main__': dict(tools=tools, static=static, dynamic=dynamic)[sys.argv[1]]()
