"""D(t) = 1/2 int rho |u' - u|^2 + (gamma/2) oint (eta_s^2 - eta^2/R^2) ds を、保存した状態 2 つ（無し・乱れつき）から出す（980_LINES_G7.md 3.3 節）。
状態の係数の持ち方は crest/step の r2space（PAD = 1）。行列は組まない：点と節点の並びだけを r2space の関数で作る。速さの式は r2space の evalv と同じ curl の形。
crest/step は、git の木 CREST_TREE から取り出した写しだけを読む（作業の木を読まない）。"""
import os, sys, shutil, subprocess, tempfile, atexit
import numpy as np

CREST_TREE = "ac216ce456f7f2872295358e4b956b1b650b760e"
NGC, NG, NS, NC_GAUSS = 16, 8, 6, 55        # r2move.NGC（環境に NG が無い時）と r2space.Space の既定
R_DROP, GAMMA = 0.26, 0.1
RHO = {"l": (1e-3, 1.0), "h": (1e3, 1.0)}   # (中 L, 外 H)


class Dame(Exception):
    """D が出せない（欄が欠けた扱い）。"""


class Yuugen(Exception):
    """状態に有限でない数。"""


def load_crest(repo):
    d = tempfile.mkdtemp(prefix="g7b_crest_")
    atexit.register(shutil.rmtree, d, True)
    a = subprocess.run(["git", "-C", repo, "archive", CREST_TREE], capture_output=True, check=True).stdout
    subprocess.run(["tar", "-x", "-C", d], input=a, check=True)
    sys.path.insert(0, d)
    sys.dont_write_bytecode = True
    import r2space, curve
    return r2space, curve


def hayai_ne(q, lo, hi, val):
    """cut._roots_monotone と同じ二分法を python の float の Horner で回す（np.polyval を呼ばない）。
    中点が端と同じになったら、後の回は何も動かさないので止める：結果は元とビットで同じ。"""
    p = [float(v) for v in q]
    p.reverse()
    a, b, val = float(lo), float(hi), float(val)

    def f(x):
        y = 0.0
        for c in p:
            y = y * x + c
        return y - val

    ue = f(a) > 0
    for _ in range(200):
        m = 0.5 * (a + b)
        tomaru = m == a or m == b
        if (f(m) > 0) == ue:
            a = m
        else:
            b = m
        if tomaru or b - a < 1e-17:
            break
    return 0.5 * (a + b)


class Dkyoku:
    def __init__(self, repo, hayai=True):
        self.R, self.C = load_crest(repo)
        import cut
        self.cut = cut
        self.osoi = cut._roots_monotone if cut._roots_monotone is not hayai_ne else self.R._osoi
        self.R._osoi = self.osoi
        self.ne = hayai_ne if hayai else self.osoi      # hayai=False は、照らしのための元の遅い根
        self.spaces, self.cache = {}, {}

    def space(self, c, n):
        """点と、相ごとの節点の番号表・係数の始まり（r2space.Space.__init__ の 146〜161 行と同じ並び）"""
        key = (n, c.tobytes())
        if key not in self.spaces:
            R = self.R
            R._roots_monotone = self.cut._roots_monotone = self.ne
            cv = R.Curve(c, n)
            pts, _ = R.cell_points(cv, NG, NS, NC_GAUSS, NGC)
            lut, off, count, n0 = {}, {}, {}, 0
            for ph in "LH":
                x, y, _ = pts[ph]
                i, k = np.floor(x * n).astype(int), np.floor(y * n).astype(int)
                cells = np.unique(np.stack([i, k], 1), axis=0)
                cells = np.unique(np.concatenate([(cells + np.array([p, q])) % n for p in (-1, 0, 1) for q in (-1, 0, 1)]), axis=0)
                on = np.zeros((n, n), bool)
                for a in range(6):
                    for b in range(6):
                        on[(cells[:, 0] + a - 2) % n, (cells[:, 1] + b - 2) % n] = True
                t = -np.ones((n, n), int)
                m = int(on.sum())
                t[on] = np.arange(m)          # (A, B) の辞書順
                lut[ph], off[ph], count[ph] = t, n0, m
                n0 += m + (2 if ph == "H" else 0)
            if len(self.spaces) >= 4:
                self.spaces.pop(next(iter(self.spaces)))
            self.spaces[key] = dict(pts=pts, lut=lut, off=off, count=count, ndof=n0)
        return self.spaces[key]

    def vel(self, S, ph, y, x, z, n):
        """相 ph の多項式を点に当てる。6x6 の節点が 1 つでも欠けた点が在れば、0 で埋めず「欠け」。戻りの 3 つめは 0"""
        t, o = S["lut"][ph], S["off"][ph]
        u, v = np.empty(len(x)), np.empty(len(x))
        for s in range(0, len(x), 4096):
            e = slice(s, s + 4096)
            i, k, Sx, Sy = self.R.local(x[e], z[e], n, 1)
            idx = t[((i[:, None] + np.arange(-2, 4)) % n)[:, :, None], ((k[:, None] + np.arange(-2, 4)) % n)[:, None, :]]
            if (idx < 0).any():
                raise Dame("点の速さに要る節点が、相の空間に無い")
            Y = y[o + idx]
            u[e] = np.einsum("pa,pab,pb->p", Sx[0], Y, Sy[1])
            v[e] = -np.einsum("pa,pab,pb->p", Sx[1], Y, Sy[0])
        if ph == "H":
            u += y[o + S["count"]["H"]]
            v += y[o + S["count"]["H"] + 1]
        return u, v, 0

    def line(self, c0, c1):
        """(gamma/2) oint (eta_s^2 - eta^2/R^2) ds。c0・c1 は同じ座標。eta は無しの曲線の外向き法線に沿った隔たり。
        1 区間 64 点の等間隔（媒介変数）の台形則。d eta / d sigma は周期の FFT（Nyquist は 0）。"""
        ev = self.C.evalz
        nc = len(c0)
        sg = np.arange(0, nc, 1 / 64)
        x0, d0 = ev(c0, sg), ev(c0, sg, 1)
        sp = np.abs(d0)
        near = ev(c1, sg)
        s = sg[np.concatenate([np.abs(x0[a:a + 128, None] - near[None]).argmin(1) for a in range(0, len(x0), 128)])]
        for _ in range(30):
            f = (np.conj(d0) * (ev(c1, s) - x0)).real
            fp = (np.conj(d0) * ev(c1, s, 1)).real
            if not np.all(fp != 0):
                raise Dame("eta：法線との交点が出ない")
            step = np.clip(f / fp, -0.25, 0.25)
            s = s - step
            if np.abs(step).max() < 1e-12:
                break
        else:
            raise Dame("eta：Newton が収まらない")
        eta = ((ev(c1, s) - x0) * np.conj(-1j * d0 / sp)).real
        if np.abs(eta).max() > 0.5 * R_DROP:
            raise Dame("eta：隔たりが大きすぎる")
        k = np.fft.fftfreq(len(sg), d=(1 / 64) / (2 * np.pi))
        k[len(sg) // 2] = 0
        eta_s = np.fft.ifft(1j * k * np.fft.fft(eta)).real / sp
        return float(GAMMA / 2 * np.sum((eta_s ** 2 - eta ** 2 / R_DROP ** 2) * sp) / 64)

    def state(self, f):
        """状態 1 つ：(c1・y1・cells が全部有限か, cells の 2 つの数)。読めなければ (None, None)。同じ中身は 1 回"""
        st = os.stat(f)
        key = ("s", st.st_dev, st.st_ino, st.st_mtime_ns, st.st_size)
        if key not in self.cache:
            try:
                a = np.load(f)
                v = [a["c1"], a["y1"], a["cells"]]
                fin = bool(all(np.isfinite(q).all() for q in v))
                self.cache[key] = (fin, [int(q) if np.isfinite(q) else None for q in v[2]])
            except Exception:
                self.cache[key] = (None, None)
        return self.cache[key]

    def one(self, f0, f1, n, drop):
        """状態のファイル 2 つ -> D と、点ごとの |u' - u| の最大。同じ中身（同じ inode の組）は 1 回だけ計る"""
        st = [os.stat(f) for f in (f0, f1)]
        key = (n, drop) + tuple((q.st_dev, q.st_ino, q.st_mtime_ns, q.st_size) for q in st)
        if key not in self.cache:
            try:
                a, b = (dict(np.load(f)) for f in (f0, f1))
                c0, y0, cl0 = a["c1"], a["y1"], a["cells"]
                c1, y1, cl1 = b["c1"], b["y1"], b["cells"]
            except Exception as e:
                raise Dame("状態が読めない：" + type(e).__name__)
            if not all(np.isfinite(q).all() for q in (c1, y1, cl1)):
                raise Yuugen("状態に有限でない数")
            if not all(np.isfinite(q).all() for q in (c0, y0, cl0)):
                raise Dame("比べる無しの走りの状態に有限でない数")
            if len(c0) != 2 * n // 3 or len(c1) != len(c0):
                raise Dame("状態の曲線の長さが違う")
            S0, S1 = self.space(c0, n), self.space(c1, n)
            if len(y0) != S0["ndof"] or len(y1) != S1["ndof"]:
                raise Dame("状態の係数の長さが、作り直した空間と違う")
            move = complex(*(cl0 - cl1)) / n      # 無しの座標 = 乱れつきの座標 + (cells1 - cells0)/N
            total, du = 0.0, 0.0
            for ph, rho in zip("LH", RHO[drop]):
                x, z, w = S0["pts"][ph]
                u0, v0, _ = self.vel(S0, ph, y0, x, z, n)
                u1, v1, _ = self.vel(S1, ph, y1, x + move.real, z + move.imag, n)
                q = (u1 - u0) ** 2 + (v1 - v0) ** 2
                total += 0.5 * rho * float(w @ q)
                du = max(du, float(np.sqrt(q.max())))
            line = self.line(c0, c1 - move)
            self.cache[key] = dict(D=total + line, D_men=total, D_sen=line, du_max=du)
        return self.cache[key]
