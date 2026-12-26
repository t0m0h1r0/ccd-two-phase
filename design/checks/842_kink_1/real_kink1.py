"""実の値の側（9 欄の差・Q1・Q2）と、厳密解を当てはめた場の部品。部品は main の crest/step から書いた（E の読みの台本は使っていない）。
1 つの Python 処理は 1 つの格子 N だけ（crest/step は環境の N で空間の大きさを決める）。scipy が要る（py_sp.sh）。
曲線の使い方：evalz(c, s, d)（crest/step/curve.py）、空間 R.Space(c, N, MU, ngc)（r2space.py）、点での速度 G.ev（r3g.py 25-31）。"""
import os, sys, math, json
import numpy as np

STEP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "crest", "step")
X0 = np.array([.5473, .5119]); UD = np.array([.6, .8]); RAD = .26; R2 = .32; R1 = .45; OMEGA = 4.; MU = {"L": 1e-4, "H": 1e-2}; GAM = .1; TEND = .075
BL = OMEGA / RAD ** 2; BH = BL * MU["L"] / MU["H"]
TIMES = ("T/3", "2T/3", "T")
_L = {}


def lib(N):
    """crest/step の部品を、格子 N の環境で 1 度だけ読む。"""
    if _L:
        assert _L["N"] == N, "1 つの処理は 1 つの格子だけ"
        return _L
    os.environ.update(N=str(N), NC=str(2 * N // 3), RHO="1e3", RV="100", CASE="tgs", WT="mass", PAD="1", NGQ="12", NGCT="24", XCROSS="1", R2DROPN="1", FINALPROJ="ne", R2ETA="0", M="24")
    sys.path.insert(0, STEP)
    import r3g as G, r2move as RM, r2space as R, t4
    from curve import evalz, area_quad
    RM.MU = {"L": MU["L"], "H": MU["H"]}; G.rho = {"L": 1e-3, "H": 1.}; t4.R0 = RAD
    _L.update(N=N, NC=RM.NC, G=G, RM=RM, R=R, t4=t4, evalz=evalz, area_quad=area_quad); return _L


# ---- 厳密解（TABLE_KINK.md の問題の字から）：u = U + g(r, t)(-(y - cy), (x - cx)) ----
def smooth(x):
    """13 次の段：両端で 6 階までの微分が 0。S' = (13!/(6!)^2)(x(1-x))^6 の積分（多項式で書く）。"""
    x = np.clip(x, 0., 1.); k = np.arange(7); c = [math.comb(6 + j, j) * math.comb(13, 6 - j) * (-1) ** j for j in k]
    return x ** 7 * sum(cj * x ** j for cj, j in zip(c, k))


def dsmooth(x):
    x = np.clip(x, 0., 1.); return math.factorial(13) / math.factorial(6) ** 2 * (x * (1 - x)) ** 6


def centre(t): return X0 + UD * t


def gfun(ph, r, t):
    """g と dg/dr。軽：A(ω + β_L(r²-R²))、重：同じ形に β_H と χ = 1 - S((r - R₂)/(r₁ - R₂))。"""
    A = math.exp(-4 * t)
    if ph == "L": return A * (OMEGA + BL * (r * r - RAD ** 2)), A * 2 * BL * r
    x = (r - R2) / (R1 - R2); chi = 1 - smooth(x); dchi = -dsmooth(x) / (R1 - R2); p = OMEGA + BH * (r * r - RAD ** 2)
    return A * p * chi, A * (2 * BH * r * chi + p * dchi)


def exact_u(ph, x, z, t):
    c = centre(t); dx, dy = x - c[0], z - c[1]; r = np.hypot(dx, dy); g, _ = gfun(ph, r, t); return UD[0] - g * dy, UD[1] + g * dx


def exact_grad(ph, x, z, t):
    """(ux, uy, vx, vy)（∂x u, ∂y u, ∂x v, ∂y v）の解析の式。"""
    c = centre(t); dx, dy = x - c[0], z - c[1]; r = np.maximum(np.hypot(dx, dy), 1e-300); g, gp = gfun(ph, r, t)
    return -gp * dx * dy / r, -g - gp * dy * dy / r, g + gp * dx * dx / r, gp * dx * dy / r


def jump_a(t=0.):
    """界面で速度の勾配の跳び a = [∂_r V - V/r] = 2 A R² (β_H - β_L)（表の約 -7.9）。"""
    return 2 * math.exp(-4 * t) * RAD ** 2 * (BH - BL)


# ---- 空間と当てはめ ----
def curve_at(N, t):
    L = lib(N); off = (centre(t) - .5) * N; return np.asarray(L["RM"].make_c(L["NC"], tuple(off), N))


def space_of(N, c):
    L = lib(N); return L["R"].Space(c, N, L["RM"].MU, ngc=L["RM"].NGC)


def fit_exact(N, t):
    """時刻 t の厳密な曲線の上に、空間（核 Z）への最小二乗の当てはめ（setups/ta_run.py 23 と同じ書き方）。返り値 (c, P, y)。"""
    L = lib(N); G, RM = L["G"], L["RM"]; c = curve_at(N, t); P = RM.space(c); S, Z = P["S"], P["Z"]
    q = G.Pts(c, [(0, 0)]); B = q.B(S, (0, 0)); tg = {p: np.concatenate(exact_u(p, q.p[p][0], q.p[p][1], t)) for p in q.p}
    y, _ = G.solve(Z.T @ q.gram(B).toarray() @ Z, Z, lambda y: q.load(B, {p: tg[p] - B[p] @ y for p in B}), np.zeros(S.ndof), 5); return c, P, y


def vel_at(S, ph, y, x, z):
    u, v, cols, bad = lib(S.N)["G"].ev(S, ph, x, z); return (u * y[cols]).sum(1), (v * y[cols]).sum(1), bad


def grad_at(S, ph, y, x, z):
    """その相の多項式の勾配（ux, uy, vx, vy）。係数の外の点は S.evalv が落ちる：先に G.ev の bad で見る。"""
    _, _, _, bad = lib(S.N)["G"].ev(S, ph, x, z)
    if bad.any(): raise ValueError("係数の外の点：重みを確かめる")
    _, _, ux, uy, vx, vy, cols = S.evalv(ph, x, z, grads=True); q = y[cols]; return tuple((a * q).sum(1) for a in (ux, uy, vx, vy))


# ---- 9 欄の差 ----
def vel_diff(Sa, ya, Sb, yb, Sref):
    """相ごと：(Σ w |u_a - u_b|²)^(1/2)、点は ref の空間の求積の点。係数の外に落ちる点の重みが 0 でなければ読めない。"""
    out = {}
    for ph in "LH":
        x, z, w = Sref.pts[ph]; ua, va, ba = vel_at(Sa, ph, ya, x, z); ub, vb, bb = vel_at(Sb, ph, yb, x, z)
        if w[ba | bb].sum() > 0: raise ValueError(f"係数の外に落ちる点の重みが 0 でない（{ph}）：読めない")
        out[ph] = float(np.sqrt(w @ ((ua - ub) ** 2 + (va - vb) ** 2)))
    return out


def dsnu_field(c, s):
    """∂_s ν（弧長の微分、複素数）と |z'|。ν = -i t。"""
    from curve import evalz
    z1, z2 = evalz(c, s, 1), evalz(c, s, 2); L = np.abs(z1); tp = (z2 / L - z1 * (np.conj(z1) * z2).real / L ** 3) / L; return -1j * tp, L


def foot(c, z):
    """点 z の c の上の足の媒介（crest/step r3o2.signed と同じ Newton）。"""
    from curve import evalz
    n = len(c); sg = np.arange(0, n, 1 / 64); zc = evalz(c, sg); s = sg[np.abs(z[:, None] - zc[None]).argmin(1)]
    for _ in range(12):
        d = evalz(c, s) - z; p = evalz(c, s, 1); q = evalz(c, s, 2); s = s - np.clip((np.conj(d) * p).real / (np.abs(p) ** 2 + (np.conj(d) * q).real), -.05, .05)
    return s


def dsnu_diff(ca, cb):
    """差の場のノルム √γ (∫ |∂_sν_a(foot) - ∂_sν_b|² ds)^(1/2)。z_b は細かい側の曲線 cb の媒介の等間隔 1024 点、重み |z'|Δs。"""
    from curve import evalz
    n = len(cb); s = np.arange(1024) * n / 1024; zb = evalz(cb, s); fb, Lb = dsnu_field(cb, s); fa, _ = dsnu_field(ca, foot(ca, zb)); ds = n / 1024
    return float(math.sqrt(GAM) * np.sqrt((np.abs(fa - fb) ** 2 * Lb * ds).sum()))


# ---- Q1・Q2 ----
def gradm(S, ys, t, ph):
    """∫_{Ω_ph(c_m)} |∇y_m - ∇u_ph|²（点は S の相 ph の求積の点）。Q1 の元（記録の grad_L・grad_H と同じ量を、厳密解で自分で組む）。"""
    x, z, w = S.pts[ph]; a = grad_at(S, ph, ys, x, z); e = exact_grad(ph, x, z, t); return float(w @ sum((p - q) ** 2 for p, q in zip(a, e)))


def q2_resid(c, grads, ngrid=1024):
    """r = μ_L t·(∇y + ∇yᵀ)n|_L - μ_H t·(…)|_H の L²(c)。grads(ph, x, z) → (ux, uy, vx, vy)。n = -i t、t = z'/|z'|（向きは両相で同じ：r の大きさは向きに依らない）。"""
    from curve import evalz
    n = len(c); s = np.arange(ngrid) * n / ngrid; z = evalz(c, s); z1 = evalz(c, s, 1); L = np.abs(z1); t = z1 / L; nn = -1j * t; tx, ty, nx, ny = t.real, t.imag, nn.real, nn.imag
    def tau(ph):
        ux, uy, vx, vy = grads(ph, z.real, z.imag); sxx, sxy, syy = 2 * ux, uy + vx, 2 * vy
        return tx * (sxx * nx + sxy * ny) + ty * (sxy * nx + syy * ny)
    r = MU["L"] * tau("L") - MU["H"] * tau("H"); return float(np.sqrt((r * r * L).sum() * n / ngrid)), r


def q2_of_state(N, cm, ym):
    S = space_of(N, cm); return q2_resid(cm, lambda ph, x, z: grad_at(S, ph, ym, x, z))[0]


def q2_value(per_stage):
    """Q2 = (Σ τ‖r_k‖² / Σ τ)^(1/2) ÷ μ_重（τ が一定：平均）。"""
    return float(math.sqrt(np.mean(np.square(per_stage)))) / MU["H"]


def q1_value(rows, tau):
    """Q1_p = (Σ_k τ grad_p)^(1/2)、T まで（記録の grad_L・grad_H）。"""
    return {p: float(math.sqrt(sum(tau * r["grad_" + p] for r in rows))) for p in "LH"}
