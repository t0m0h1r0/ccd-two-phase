"""#980 G7 の読みの台本 a の、D(t) の部分（980_LINES_G7.md 1d153bfa の 3.3 節）。保存した状態 s_*.npz（c1 曲線の係数、y1 速度の係数、cells）だけから出す。
D = 1/2 ∫ rho |u' - u|^2 + (gamma/2) ∮ (eta_s^2 - eta^2/R^2) ds。u・rho・曲線は無しの走り、u' は乱れつきの走りの同じ相の多項式。
面の積分は、無しの走りの状態の自分の点（crest/step の r2space.cell_points。走りの Space の S.pts と同じ引数）。線の積分は、無しの曲線の 1 区間 64 点の等間隔（媒介変数）の台形則。
2 つの走りの cells の差は、セルの整数の番号のずらしで戻す（小数の足し算を通さない）。面の点の作りだけ crest/step を使い、速度の当て方・eta・和はこのファイルで書いた。"""
import os, sys, numpy as np
STEP = os.path.abspath(os.path.dirname(os.path.abspath(__file__)) + "/../../../crest/step")
if STEP not in sys.path: sys.path.insert(0, STEP)
import types, ba, curve, t4, r2space as R
_s = open(STEP + "/r3fast.py", encoding="utf-8").read(); assert _s.count("import numpy as np, scipy.sparse as sps\n") == 1; r3fast = types.ModuleType("r3fast"); exec(compile(_s.replace(", scipy.sparse as sps", ""), "r3fast.py (scipy の行だけ抜いた。行列の和 acc は使わない)", "exec"), r3fast.__dict__)
F = ba.F; TEN_SEN = 64                       # 線の積分の、1 区間の点（表の「64 点の台形則のまま」）
class Kake(Exception): "状態が無い・読めない・D が出せない（行 1 の「欠け」）"
class HiYuugen(Exception): "状態に有限でない数"
def S1(xi, d=0):
    """phi~ の d 階の微分、ずれ -2..3（走りの fastA と同じ式：べきをかけ算で作る。点の切れ目の丸めを走りにそろえるため）"""
    xi = np.asarray(xi, float); P = np.ones(xi.shape + (6,))
    for p in range(1, 6): P[..., p] = P[..., p - 1]*xi
    return P @ np.vstack([np.array([np.prod(np.arange(p - d + 1, p + 1), dtype=float) for p in range(d, 6)])[:, None]*F[d:], np.zeros((d, 6))])
for m in (ba, curve, t4, R): m.S1 = S1
r3fast.install()
class Kuukan:
    """状態 1 つの、自分の点と、節点の番号の表（走りの Space と同じ並び：相 L、相 H、H の定数 2 つ）。行列は作らない"""
    def __init__(s, c, N):
        s.N, s.c = N, c; s.pts = R.cell_points(R.Curve(c, N), 8, 6, 55, 16)[0]; s.lut, s.off, n = {}, {}, 0
        for p in "LH":
            x, y, _ = s.pts[p]; a = np.zeros((N, N), bool); a[np.floor(x*N).astype(int) % N, np.floor(y*N).astype(int) % N] = True
            b = np.logical_or.reduce([np.roll(a, (i, k), (0, 1)) for i in (-1, 0, 1) for k in (-1, 0, 1)])          # PAD = 1：となりのセルも
            v = np.logical_or.reduce([np.roll(b, (i, k), (0, 1)) for i in range(-2, 4) for k in range(-2, 4)]); l = -np.ones((N, N), int); l[v] = np.arange(v.sum()); s.lut[p] = l; s.off[p] = n; n += int(v.sum()) + (2 if p == "H" else 0)
        s.ndof = n
    def ireru(s, y):
        """係数の並び y を、相ごとの N x N の表（無い節点は NaN）と、足す定数に直す"""
        if y.shape != (s.ndof,): raise Kake(f"係数の数が、作り直した空間と違う（{y.shape}・{s.ndof}）")
        o = {}
        for p in "LH": l = s.lut[p]; Y = np.full((s.N, s.N), np.nan); Y[l >= 0] = y[s.off[p] + l[l >= 0]]; o[p] = (Y, y[-2:] if p == "H" else np.zeros(2))
        return o
def hayasa(Y, N, i, k, X, E):
    """速度 = 流れの関数の rot ＋ 定数。点はセル (i, k) の中の (xi, eta)、X = [S1(xi), S1'(xi)]、E = 同じく eta"""
    a = np.arange(6) - 2; Y, u0 = Y; u, v = np.empty(len(i)), np.empty(len(i))
    for b in range(0, len(i), 8000): q = slice(b, b + 8000); C = Y[((i[q, None] + a) % N)[:, :, None], ((k[q, None] + a) % N)[:, None, :]]; u[q] = np.einsum("pa,pab,pb->p", X[0][q], C, E[1][q])*N + u0[0]; v[q] = -np.einsum("pa,pab,pb->p", X[1][q], C, E[0][q])*N + u0[1]
    return u, v
def kyori(c0, c1, n=TEN_SEN):
    """曲線 c0 の点から、法線に沿った c1 までの隔たり eta と、弧長の微分 eta_s、重み ds"""
    z, a, b = (curve.evalz(c0, np.arange(len(c0)*n)/n, d) for d in (0, 1, 2)); sp = np.abs(a); t = a/sp; nn = -1j*t; g = np.arange(len(c1)*16)/16; s = g[np.abs(z[:, None] - curve.evalz(c1, g)[None]).argmin(1)]
    for _ in range(30):
        q, dq = curve.evalz(c1, s) - z, curve.evalz(c1, s, 1); e = (np.conj(t)*q).real; ds = e/(np.conj(t)*dq).real; s = s - np.clip(ds, -.25, .25)
        if np.abs(ds).max() < 1e-14: break
    q, dq = curve.evalz(c1, s) - z, curve.evalz(c1, s, 1); et = (np.conj(nn)*q).real; qt, qn = (np.conj(t)*dq).real, (np.conj(nn)*dq).real
    if not (np.abs((np.conj(t)*q).real).max() < 1e-13 and qt.min() > 0): raise Kake("界面の隔たりが法線に沿って求まらない")
    kp = (np.conj(a)*b).imag/sp**2                       # 接線の向きの、媒介変数あたりの回り。n' = kp t
    return et, qn*(sp + et*kp)/qt/sp, sp/n
def jotai(d, k):
    f = f"{d}/s_{k:03d}.npz"
    try:
        with np.load(f, allow_pickle=False) as q: c, y, m = np.array(q["c1"]), np.array(q["y1"]), np.array(q["cells"])
    except Exception as e: raise Kake(f"状態 {k} が無いか、読めない（{type(e).__name__}）")
    if c.ndim != 1 or c.dtype != complex or y.ndim != 1 or y.dtype != float or m.shape != (2,) or m.dtype.kind != "i": raise Kake(f"状態 {k} の形が違う")
    if not (np.isfinite(c).all() and np.isfinite(y).all()): raise HiYuugen(f"状態 {k} に有限でない数")
    return c, y, m
def cells(d, k):
    """状態 k の cells だけ（記録との照らしに使う）。無い・読めない時は None"""
    try:
        with np.load(f"{d}/s_{k:03d}.npz", allow_pickle=False) as q: return [int(v) for v in q["cells"]]
    except Exception: return None
class Nashi:
    """無しの走りの状態 1 つ：自分の点での u、相ごとの、点のセルと基底の値"""
    def __init__(s, c, y, m, N):
        s.K = Kuukan(c, N); s.c, s.m, s.N, s.p = c, m, N, {}; Y = s.K.ireru(y)
        for p in "LH": x, z, w = s.K.pts[p]; i, k = np.floor(x*N).astype(int), np.floor(z*N).astype(int); X, E = [S1(x*N - i, d) for d in (0, 1)], [S1(z*N - k, d) for d in (0, 1)]; s.p[p] = (i, k, X, E, w, hayasa(Y[p], N, i, k, X, E))
def D(A, c, y, m, rho, gamma, Rr):
    """(D, 面の分, 線の分)。A = Nashi、(c, y, m) = 乱れつきの同じ歩の状態"""
    B = Kuukan(c, A.N).ireru(y); d = A.m - m; S = 0.
    for p in "LH":
        i, k, X, E, w, (u, v) = A.p[p]; a, b = hayasa(B[p], A.N, i + d[0], k + d[1], X, E)
        if not np.isfinite(a + b).all(): raise Kake("無しの走りの点に、乱れつきの走りの同じ相の多項式が無い")
        S += rho[p]*float(w @ ((a - u)**2 + (b - v)**2))/2
    e, es, ds = kyori(A.c, c - complex(*d)/A.N); L = gamma/2*float(ds @ (es**2 - e**2/Rr**2)); return S + L, S, L
def retsu(d0, runs, N, M, rho, gamma, Rr, ks=None):
    """無しの走りの置き場 d0 と、比べる走り runs = {名: 置き場} の、全部の歩の D。戻り {名: [D…] か Kake・HiYuugen}。無しの走りの側の外れは、全部の名に付く（Kake）"""
    o, ks = {n: [] for n in runs}, range(M + 1) if ks is None else ks
    for k in ks:
        ima = [n for n in runs if isinstance(o[n], list)]
        if not ima: break
        try: A = Nashi(*jotai(d0, k), N)
        except Exception as e:
            for n in ima: o[n] = Kake("無しの走り：" + str(e))
            break
        for n in ima:
            try: o[n].append(D(A, *jotai(runs[n], k), rho, gamma, Rr)[0])
            except (Kake, HiYuugen) as e: o[n] = e
            except Exception as e: o[n] = Kake(f"状態 {k}：{type(e).__name__}")
    return o
