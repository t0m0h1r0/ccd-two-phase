"""#980 の問題の作り。数は kotei980.Kazu からだけ取る（ここには書かない）。場は全部、滴の始めの中心からの座標 X, Y で書く（位置を替えると、解はずれるだけ）。
S0・S1・S2・S3：start145.py の形。M*：ゆがめた滴と渦（MD は力も）。P*：一様な流れに乗った等間隔の円と擾乱。W：nami980 の直した波。
戻り：Mondai（ctr, c 曲線の係数, U, field(相, x, y) か None, force(Pm, t, cells) か None, nami）"""
import types, numpy as np, start145 as ST, kotei980 as KO
from curve import evalz
def koutouka(th2z, n):
    """閉じた曲線 z(th) の、弧長で等間隔の n 点（1 点めは th = 0）"""
    m = 1024; t = 2*np.pi*np.arange(m)/m; k = np.fft.fftfreq(m, 1/m); k[m//2] = 0; F = np.fft.fft(np.abs(np.fft.ifft(1j*k*np.fft.fft(th2z(t)))))/m; L = F[0].real; j = np.r_[1:200]; per = lambda q, d: (np.exp(1j*np.outer(q, j))*(F[j]/(1j*j) if d == 0 else F[j])).sum(1).real*2; s0 = per(np.zeros(1), 0)[0]; q = 2*np.pi*np.arange(n)/n; g = q.copy()
    for _ in range(12): q = q - (L*q + per(q, 0) - s0 - L*g)/(L + per(q, 1))
    assert np.abs(L*q + per(q, 0) - s0 - L*g).max() < 1e-13; return th2z(q)
def cell(X, Y, k, a, b): w = 2*np.pi*k; return np.sin(w*X + a)*np.cos(w*Y + b), -np.cos(w*X + a)*np.sin(w*Y + b)      # rot of sin sin/(2 pi k)：大きさ 1
def ps(X, Y, k): return cell(X, Y, k, 0., 0.)
def pl(X, Y, side, R, d, w, m):
    """軽い相の中だけの擾乱：(1 - q^2)^4 cos(m th) の rot、q = (r - rc)/w、rc = R - d（中が軽い、side = -1）か R + d（side = 1）。界面で 0、最大の速さ約 1"""
    assert d >= w > 0; r, t = np.hypot(X, Y), np.arctan2(Y, X); q = (r - R - side*d)/w; b = np.where(np.abs(q) < 1, 1 - q*q, 0.); f, g = b**4*np.cos(m*t), -8*q*b**3/w*np.cos(m*t); h = -m*np.sin(m*t)*b**4/np.maximum(r, 1e-9); n = w/(8*7**-.5*(6/7)**3); return n*(g*np.sin(t) + h*np.cos(t)), -n*(g*np.cos(t) - h*np.sin(t))
def make(name, kz, G=None):
    """G：r3g（MD の力と、渦の平均を引く時だけ使う）"""
    kind, drop, N, pos, _ = KO.parse(name); f, b, v = KO.KINDS[kind]; n = 2*N//3; ctr = .5 + np.array(kz["kyotsu.ichi"][pos])/N; B = kz.bussei(name); R = kz[f + ".R"]; ST.CTR = ctr; ST.Z0 = complex(*ctr); assert ST.R == R or f in "MP"; o = types.SimpleNamespace(ctr=ctr, U=np.zeros(2), field=None, force=None, nami=None, B=B, R=R, notes={}); rel = lambda x, y: ((np.asarray(x) - ctr[0] + .5) % 1 - .5, (np.asarray(y) - ctr[1] + .5) % 1 - .5); circle = lambda: ST.interp(ST.Z0 + R*np.exp(2j*np.pi*np.arange(n)/n))
    if f == "S": 
        a, m, p = kz["S.fukintou"] if b != "S0" else (0., 1, 0.); t = 2*np.pi*np.arange(n)/n; c = ST.interp(ST.Z0 + R*np.exp(1j*(t + a*np.sin(m*t + p)))) if a else circle(); o.c = ST.equil(c) if b == "S1" else c
    elif f == "P":
        o.U = np.array(kz["P.U"], float); o.c = circle(); e = 0. if b == "P0" else kz["P.epsPLl" if kind == "PL" and drop == "l" else "P.eps2" if b[-1] == "e" else "P.eps"]*float(np.hypot(*o.U)); light = {"l": "L", "h": "H"}[drop]
        def field(ph, x, y):
            X, Y = rel(x, y); u = w = 0*X
            if b[:2] == "PS": u, w = ps(X, Y, **kz["P.PS"])
            if b[:2] == "PL" and ph == light: u, w = pl(X, Y, -1 if drop == "l" else 1, R, **kz["P.PL"])
            return o.U[0] + e*u, o.U[1] + e*w
        o.field = field
    elif f == "M":
        ka = kz["M.katachi"]; q = 1/np.sqrt(1 + sum(a*a for _, a, _ in ka)/2); assert len({m for m, *_ in ka}) == len(ka) and all(m >= 1 for m, *_ in ka); zf = lambda t: ST.Z0 + R*q*(1 + sum(a*np.cos(m*(t - p)) for m, a, p in ka))*np.exp(1j*t)      # 面積は pi R^2
        o.c = ST.interp({"ko": lambda: koutouka(zf, n), "kakudo": lambda: zf(2*np.pi*np.arange(n)/n)}[kz["M.setten"]]()); rho = dict(L=B["rL"], H=B["rH"])
        def uzu(x, y): X, Y = rel(x, y); a = [cell(X, Y, k, a, b) for _, k, a, b in kz["M.uzu"]]; return sum(q[0]*w[0] for q, w in zip(kz["M.uzu"], a)), sum(q[0]*w[1] for q, w in zip(kz["M.uzu"], a))
        def mean(F, pts):
            """密度の重みの平均"""
            s = np.zeros(2); M = 0.
            for p in "LH": x, y, w = pts[p][:3]; u = F(x, y); s += rho[p]*np.array([w @ u[0], w @ u[1]]); M += rho[p]*w.sum()
            return s/M
        m0 = mean(uzu, G.points(o.c, [(0, 0)], 12)); o.notes["uzu_heikin"] = m0.tolist(); o.field = lambda p, x, y: tuple(a - q for a, q in zip(uzu(x, y), m0))      # 全運動量 0
        if b == "MD":
            K = kz["M.chikara"]; g = lambda t: K["C"]*np.cos(2*np.pi*t/K["shuki"] + K["iso"])
            def force(Pm, t, cells=(0, 0)):
                S = Pm["S"]; F = lambda x, y: tuple(g(t)*a for a in cell(*rel(x + cells[0]/N, y + cells[1]/N), K["k"], K["a"], K["b"])); m = mean(F, S.pts); return G.own_load(S, lambda p, x, y: tuple(rho[p]*(a - q) for a, q in zip(F(x, y), m)))      # 単位の質量あたりの力。全運動量を替えない
            o.force = force
    else:
        import nami980; w = o.nami = nami980.Nami(N, R, kz["W.eps"], B["rL"], B["rH"], B["muL"], B["gamma"], kz["W.sou"], kz["W.chi_soto"], kz["W.chi_kai"], ctr); o.c = ST.interp(koutouka(lambda t: complex(*ctr) + w.rho_(t, 0.)*np.exp(1j*t), n)); o.field = lambda p, x, y: tuple(w.velocity(p, x, y, 0.))
    return o
