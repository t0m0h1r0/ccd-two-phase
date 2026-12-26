"""実の値の側（V-842-kink2）：9 欄の差・Q1・Q2 を、走りの置き場の状態から読む部品。部品は main の crest/step だけから（E の前の台本・もう 1 人の台本は開いていない）。
決め（TABLE_KINK.md 足し書き 538c60c1）：
- 速度の欄：組（粗 a・細 b）ごとに、時刻 jT/3 の **参照（96 歩）の走りの空間の求積の点**（相ごと S.pts[p]、重み w）で、同じ相の多項式の値の差 (Σ w |u_a − u_b|²)^(1/2)。密度は掛けない。
  係数の外に落ちる点（G.ev の bad）の重みが 0 でなければ読めない（NaN にして notes に書く）。
- 界面の欄：√γ‖∂_s ν‖、ν ＝ 細かい側 b の点から粗い側 a の曲線への法線の向きの距離（E の点検 8098912383 の直し。単位法線の差ではない）。b の媒介の等間隔 1024 点。
- Q2：段の状態 st_k の（c_m, y_m）から。曲線 c_m の媒介の等間隔 1024 点、重み |dz/dσ|Δσ、各相の多項式の片側の勾配で r = μ_L t·(∇y+∇yᵀ) n|_L − μ_H t·(…)|_H。Q2 = (Σ_k τ‖r_k‖² / Σ_k τ)^(1/2) ÷ μ_H。
環境（N・Nc・NTH・RHO・RV…）は env.sh の theoremA の物に合わせる。1 つの処理で 1 つの N。"""
import os, sys, math, numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
STEP_DIR = os.environ.get("CREST_STEP_DIR") or os.path.normpath(os.path.join(HERE, "..", "..", "..", "crest", "step"))
GAMMA, MU_H = .1, .01


class Ctx:
    """crest/step を、環境を決めてから 1 度だけ読む。"""
    def __init__(self, N, M=96, rho=1000., rv=100., nth_per=128):
        NC = 2 * N // 3
        os.environ.update(N=str(N), NC=str(NC), RHO=repr(rho), RV=repr(rv), CASE="tgs", WT="mass", PAD="1", NGQ="12", NGCT="24", XCROSS="1", R2DROPN="1", FINALPROJ="ne", R2ETA="0", NTH=str(nth_per * NC), M=str(M))
        sys.path.insert(0, STEP_DIR); import version; T = version.load()
        self.T, self.D, self.RM, self.G, self.T3 = T, T.D, T.RM, T.G, T.D.T3
        import curve, t4; self.evalz, self.t4 = curve.evalz, t4
        self.N, self.NC = N, NC; self.RM.MU = {"L": MU_H / rv, "H": MU_H}; self.muL, self.muH = MU_H / rv, MU_H
        self._sp = {}
    def space(self, c):
        k = np.asarray(c).tobytes()
        if k not in self._sp:
            if len(self._sp) > 6: self._sp.pop(next(iter(self._sp)))
            self._sp[k] = self.RM.space(np.asarray(c))
        return self._sp[k]


def vel_diff(X, ca, ya, cb, yb, cref):
    """速度の欄：返す (軽の差, 重の差, 係数の外の重み)。参照の空間の点の上、同じ相の多項式の値の差の L²。"""
    Sr, Sa, Sb = X.space(cref)["S"], X.space(ca)["S"], X.space(cb)["S"]; out = []; badw = 0.
    for p in "LH":
        x, z, w = Sr.pts[p][:3]; ua, va, ba = X.T3.vel(Sa, p, ya, x, z); ub, vb, bb = X.T3.vel(Sb, p, yb, x, z)
        bad = np.asarray(ba, bool) | np.asarray(bb, bool); badw += float(w[bad].sum()); out.append(float(np.sqrt(w @ ((ua - ub) ** 2 + (va - vb) ** 2))))
    return out[0], out[1], badw


def dsnu(X, ca, cb, n=1024):
    """界面の欄：√γ‖∂_s ν‖。ν ＝ 細かい側 b の曲線の点から、粗い側 a の曲線への、法線の向きの符号つきの距離（「曲線の法線の向きの距離」。単位法線の差ではない）。
    b の媒介の等間隔 n 点の上で ν を取り、σ で（周期の）スペクトルの微分、弧長で割る。重み |z_b'|Δσ。答えの分かる例：同心の円→0、R + ε cos kθ（対 R）→ √γ ε k (π/R)^(1/2)。"""
    NCb, NCa = len(cb), len(ca); s = np.arange(n) * NCb / n; zb = X.evalz(cb, s); zb1 = X.evalz(cb, s, 1)
    sg = np.arange(0, NCa, 1 / 64); zc = X.evalz(ca, sg); sa = sg[np.abs(zb[:, None] - zc[None, :]).argmin(1)]
    for _ in range(12):
        d = X.evalz(ca, sa) - zb; p = X.evalz(ca, sa, 1); pp = X.evalz(ca, sa, 2); sa = sa - np.clip((np.conj(d) * p).real / (np.abs(p) ** 2 + (np.conj(d) * pp).real), -.05, .05)
    pa = X.evalz(ca, sa % NCa); p1 = X.evalz(ca, sa % NCa, 1); na = -1j * p1 / np.abs(p1); nu = ((zb - pa) * np.conj(na)).real
    m = np.fft.fftfreq(n, 1 / n); dnu = np.fft.ifft(1j * 2 * np.pi * m / NCb * np.fft.fft(nu)).real; ds = dnu / np.abs(zb1); wt = np.abs(zb1) * NCb / n
    return float(math.sqrt(GAMMA) * math.sqrt(wt @ ds ** 2))


def traction(a, b, cc, d, t, nn, kind="tangent"):
    """t·(∇u + ∇uᵀ)·n（kind="normal" は n·(…)·n）。a, b, cc, d = u_x, u_y, v_x, v_y。t, nn は複素の単位ベクトル（nn = −i t）。"""
    Dxx, Dxy, Dyy = 2 * a, b + cc, 2 * d; nx, ny = nn.real, nn.imag; l = nn if kind == "normal" else t
    return l.real * (Dxx * nx + Dxy * ny) + l.imag * (Dxy * nx + Dyy * ny)


def stress_jump(X, c, y, n=1024, variant="tangent"):
    """曲線 c の媒介の等間隔 n 点の上の r の値と重み。r = μ_L t·D_L n − μ_H t·D_H n（J_t = 0）。variant："normal"（n·D n の跳び。成分の取り違えを見る行用）、"swap_mu"（μ を入れ替える）。
    係数の外の点（evalv の assert）は例外 → 呼ぶ側が NaN にする。"""
    S = X.space(c)["S"]; s = np.arange(n) * len(c) / n; z1 = X.evalz(c, s, 1); sp = np.abs(z1); t = z1 / sp; nn = -1j * t; z = X.evalz(c, s); Dn = {}
    for p in "LH":
        _, _, ux, uy, vx, vy, cols = S.evalv(p, z.real, z.imag, grads=True); q = y[cols]; f = lambda m: (m * q).sum(1)
        Dn[p] = traction(f(ux), f(uy), f(vx), f(vy), t, nn, "normal" if variant == "normal" else "tangent")
    mL, mH = (X.muH, X.muL) if variant == "swap_mu" else (X.muL, X.muH)
    return mL * Dn["L"] - mH * Dn["H"], sp * len(c) / n


def q2_of(X, dirpath, M, tau, variant="tangent"):
    """Q2 = (Σ_k τ‖r_k‖²_{L²(c_m)} / Σ_k τ)^(1/2) ÷ μ_重。係数の外の点が在れば NaN。"""
    tot = 0.
    for k in range(1, M + 1):
        st = np.load("%s/st_%03d.npz" % (dirpath, k))
        try: r, w = stress_jump(X, st["cm"], st["ym"], variant=variant)
        except AssertionError: return float("nan")
        tot += tau * float(w @ r ** 2)
    return math.sqrt(tot / (M * tau)) / MU_H


def load_state(dirpath, k):
    a = np.load("%s/s_%03d.npz" % (dirpath, k)); return a["c1"], a["y1"]


class CrestBackend:
    """差の本物。a＝粗い側の走り、b＝細かい側の走り、ref＝参照（96 歩）の走り。置き場は log と s_%03d.npz。"""
    def __init__(self, X, read_log):
        self.X, self.read_log, self.notes = X, read_log, []
    def _M(self, d): return self.read_log(d + "/log")["head"]["M"]
    def diff9(self, a, b, ref):
        from read_kink2 import CN, COLS
        Ma, Mb, Mr = self._M(a), self._M(b), self._M(ref); out = {}
        for j in (1, 2, 3):
            ca, ya = load_state(a, Ma * j // 3); cb, yb = load_state(b, Mb * j // 3); cr, _ = load_state(ref, Mr * j // 3)
            eL, eH, bw = vel_diff(self.X, ca, ya, cb, yb, cr); I = dsnu(self.X, ca, cb)
            if bw > 0: self.notes.append("j=%d：係数の外の点の重み %.3g（0 でない：速度の欄は読めない）" % (j, bw)); eL = eH = float("nan")
            out[CN(("L", j))], out[CN(("H", j))], out[CN(("I", j))] = eL, eH, I
        return out
    def identical(self, a, b):
        Ma, Mb = self._M(a), self._M(b)
        if Ma != Mb: return False
        for k in range(1, Ma + 1):
            A, B = np.load("%s/s_%03d.npz" % (a, k)), np.load("%s/s_%03d.npz" % (b, k))
            if A["c1"].tobytes() != B["c1"].tobytes() or A["y1"].tobytes() != B["y1"].tobytes(): return False
        return True
