import sys; src = open(sys.argv.pop(1)).read(); i = src.index("for k in (dict(outer_split"); j = src.index("def pat("); k = src.index("pat('全部"); exec(src[:i]+src[j:k])
def pi(shift):
    def f(o):
        def init(s, *a, **k):
            o(s, *a, **k); th = 2*np.pi*(np.arange(s.n)+shift)/s.n; s.z = np.concatenate([s.ctr[0]+s.R*np.cos(th), s.ctr[1]+s.R*np.sin(th)])
        return init
    return f
pat('界面の 1024 点の始めを半分ずらす', C.Prob, '__init__', pi(.5))
pat('常微分方程式 rtol 1e-8', C, 'solve_ivp', lambda o: (lambda *a, **k: o(*a, **{**k, 'rtol': 1e-8, 'atol': 1e-8})))
def sd(o):
    def init(s, c, *a, **k):
        o(s, c, *a, **k); q = C.op(len(c)); D = q.B1 @ c; M = q.B.T @ ((q.w*np.hypot(*D.T))[:, None]*q.B); g = C.gradA(c); n = len(c); s.d = np.concatenate([np.linalg.solve(M, g[:n]), np.linalg.solve(M, g[n:])])
    return init
pat('M_Γ を作用素の点で', C.Space, '__init__', sd)
