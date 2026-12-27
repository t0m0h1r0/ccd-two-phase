#!/usr/bin/env python3
"""#892：仮定 (E3)（design/checks/892_beta2.md の 2 節）を、厳密な界面と格子だけで数える。数値解・走りの記録は読まない。

定め（892_e3kazoe.md の 1 節で、値の前に固定）
  半歩 t_k = k·τ/2、τ = 1.8h²、T = .075。窓 w = C_w h^p（p = 4・3.5、C_w = 1・10・100）。
  悪い（場所・半歩 k）＝ |d(t_k)| ≤ w、または d の符号が t_k と t_{k+1} で違う。
  場所 ＝ 格子の角、または（軸に平行な接点・格子の線）の組（d は接点から線までの符号つきの距離）。
  足 ＝ 角から界面へ下ろした点／接点。位置は、法線に沿って運ぶ座標 s の、その時刻の弧長。
  M1 ＝ 続く 3 つの半歩を合わせた、悪い場所（別々の物）の個数の最大。
  M2 ＝ 同じ集まりの足が、間隔 ≤ 4r（r = c·h|log h|）で続く並び（鎖）の最大の個数。
  M3 ＝ 長さ a = A·h|log h| の弧 × 続く K = ceil(h^{-1/2}) 歩（2K 半歩）に入る悪い（場所・半歩）の組の最大。
計算：曲線は時間に Chebyshev 24 点、助変数に 2048 点の Fourier。角ごとの d は、長さ約 h の時間の塊の中の 6 点の補間。

使い方：--tools（答えの分かる例。先に流す）／--tools2（基の曲線で遅い数えと比べる）／--run 問題 格子,…  出力の JSON／--read JSON …／--judge JSON …
"""
import json
import sys
import time

import numpy as np

T = 0.075
M = 2048
PHI = 2 * np.pi * np.arange(M) / M
NCH = 24
KW = 2 * np.pi
NU = 0.01
CDEC = 2 * NU * KW * KW
CONF = [(4.0, 1.0), (4.0, 10.0), (4.0, 100.0), (3.5, 1.0), (3.5, 10.0), (3.5, 100.0)]      # (p, C_w)
CR = (0.25, 1.0)         # r = c h|log h|：鎖の間隔 4r
CA = (1.0, 4.0, 16.0)    # a = A h|log h|
BIG = 1 << 20


def cheb(a, b, n):
    return 0.5 * (a + b) - 0.5 * (b - a) * np.cos(np.pi * (np.arange(n) + 0.5) / n)


def lagrange(nodes, x):
    """行 ＝節点、列 ＝x の、Lagrange の基底の値。"""
    x = np.atleast_1d(x)
    L = np.ones((len(nodes), len(x)))
    for i in range(len(nodes)):
        for j in range(len(nodes)):
            if i != j:
                L[i] *= (x - nodes[j]) / (nodes[i] - nodes[j])
    return L


# ---------------------------------------------------------------- 界面
def tg_flow(z, s0, s1, ds=1e-4):
    f = lambda q: np.sin(KW * q.real) * np.cos(KW * q.imag) - 1j * np.cos(KW * q.real) * np.sin(KW * q.imag)
    n = max(1, int(np.ceil(abs(s1 - s0) / ds)))
    dt = (s1 - s0) / n
    for _ in range(n):
        k1 = f(z)
        k2 = f(z + 0.5 * dt * k1)
        k3 = f(z + 0.5 * dt * k2)
        k4 = f(z + dt * k3)
        z = z + dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return z


class Curve:
    """閉じた曲線 z(phi, t)（反時計回り）。kind：tg（基の問題）、trans（並進する円）、wave（1 つの形の振れ。運動学だけ）。"""

    def __init__(self, kind, **o):
        self.tn = cheb(0, T, NCH)
        e = np.exp(1j * PHI)
        if kind == "tg":
            S = lambda t: (1 - np.exp(-CDEC * t)) / CDEC
            z, s, rows = o["ctr"] + o["R"] * e, 0.0, []
            for t in self.tn:
                z = tg_flow(z, s, S(t))
                s = S(t)
                rows.append(z)
        elif kind == "trans":
            rows = [o["ctr"] + o["U"] * t + o["R"] * e for t in self.tn]
        elif kind == "wave":
            R, ep = o["R"], o["eps"]
            rows = []
            for t in self.tn:
                c = ep * np.cos(o["wT"] * t / T)
                rows.append(o["ctr"] + R * (np.sqrt(1 - c * c / 2) + c * np.cos(2 * PHI)) * e)
        F = np.fft.fft(np.array(rows), axis=1)
        k = np.fft.fftfreq(M, 1 / M)
        F[:, np.abs(k) > 128] = 0
        self.F, self.k = F, k
        D = np.zeros((NCH, NCH))                         # 時間の微分の行列
        for i in range(NCH):
            for j in range(NCH):
                if i != j:
                    D[i, j] = np.prod([(self.tn[i] - self.tn[m]) / (self.tn[j] - self.tn[m]) for m in range(NCH) if m not in (i, j)]) / (self.tn[j] - self.tn[i])
            D[i, i] = sum(1 / (self.tn[i] - self.tn[m]) for m in range(NCH) if m != i)
        self.Ft = D @ F
        self.labels()

    def at(self, t, nd=6):
        """時刻 t の z と phi の微分 nd 階まで、phi の標本の上で。"""
        c = lagrange(self.tn, t)[:, 0] @ self.F
        return np.array([np.fft.ifft((1j * self.k)**j * c) for j in range(nd + 1)])

    def vel(self, t):
        return np.fft.ifft(lagrange(self.tn, t)[:, 0] @ self.Ft)

    def labels(self, nt=257):
        """法線に沿って運ぶ座標：phi(s, t) は phi' = −(z_t·接線)/|z_phi|、phi(s, 0) = s。表：lab(phi, t) = s − phi、G(s, t) ＝s = 0 からの弧長。"""
        ts = np.linspace(0, T, nt)
        self.lt = ts
        half = np.linspace(0, T, 2 * nt - 1)
        q = []
        self.V, self.L, arc = [], [], []
        for i, t in enumerate(half):
            z = self.at(t, 1)
            g = np.abs(z[1])
            v = self.vel(t)
            tau = z[1] / g
            q.append(-(v * np.conj(tau)).real / g)
            if i % 2 == 0:
                self.V.append((v * np.conj(-1j * tau)).real)
                f = np.fft.fft(g) / M
                with np.errstate(all="ignore"):
                    h = np.where(self.k == 0, 0, f / (1j * np.where(self.k == 0, 1, self.k)))
                per = np.fft.ifft(h * M).real
                arc.append(per - per[0])                 # 弧長 − 平均の速さ × phi
                self.L.append(2 * np.pi * f[0].real)
        self.V, self.L = np.array(self.V), np.array(self.L)
        pv = lambda a, x: np.interp(x % (2 * np.pi), np.r_[PHI, 2 * np.pi], np.r_[a, a[0]])
        dt = ts[1] - ts[0]
        ph = PHI.copy()
        lab, G = [], []
        for i in range(nt):
            G.append(pv(arc[i], ph) + self.L[i] * ph / (2 * np.pi) - (self.L[i] / (2 * np.pi)) * PHI)
            G[-1] = G[-1] - G[-1][0]
            x = np.r_[ph - 2 * np.pi, ph, ph + 2 * np.pi]
            s = np.r_[PHI - 2 * np.pi, PHI, PHI + 2 * np.pi]
            lab.append(np.interp(PHI, x, s) - PHI)
            if i < nt - 1:
                k1 = pv(q[2 * i], ph)
                k2 = pv(q[2 * i + 1], ph + 0.5 * dt * k1)
                k3 = pv(q[2 * i + 1], ph + 0.5 * dt * k2)
                k4 = pv(q[2 * i + 2], ph + dt * k3)
                ph = ph + dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6
        self.lab, self.G = np.array(lab), np.array(G)     # G は周期の分（G + L s/2π が弧長）

    def _tab(self, tab, x, t):
        a = (x % (2 * np.pi)) * M / (2 * np.pi)
        i = np.floor(a).astype(int)
        f = a - i
        i %= M
        b = np.clip(t / self.lt[1], 0, len(self.lt) - 1 - 1e-9)
        j = b.astype(int)
        g = b - j
        i1 = (i + 1) % M
        return (1 - g) * ((1 - f) * tab[j, i] + f * tab[j, i1]) + g * ((1 - f) * tab[j + 1, i] + f * tab[j + 1, i1])

    def label(self, phi, t):
        return phi + self._tab(self.lab, phi, t)

    def length(self, t):
        return np.interp(t, self.lt, self.L)

    def arcpos(self, s, t):
        """座標 s（巻きは残す）の、時刻 t の弧長。"""
        return self.length(t) * s / (2 * np.pi) + self._tab(self.G, s, t)

    def vn(self, phi, t):
        return self._tab(self.V, phi, t)


def foot(Z, P, ph):
    """Z ＝at() の表。P の足 phi と符号つきの距離（外が正）。"""
    for it in range(6):
        j = np.rint(ph * M / (2 * np.pi)).astype(int)
        e = ph - j * 2 * np.pi / M
        W = Z[:, j % M]
        z = ((((((W[6] / 6) * e + W[5]) / 5 * e + W[4]) / 4 * e + W[3]) / 3 * e + W[2]) / 2 * e + W[1]) * e + W[0]
        z1 = (((((W[6] / 5) * e + W[5]) / 4 * e + W[4]) / 3 * e + W[3]) / 2 * e + W[2]) * e + W[1]
        if it == 5:
            break
        z2 = ((((W[6] / 4) * e + W[5]) / 3 * e + W[4]) / 2 * e + W[3]) * e + W[2]
        r = z - P
        g = (r * np.conj(z1)).real
        dg = np.abs(z1)**2 + (r * np.conj(z2)).real
        st = np.clip(-g / dg, -0.05, 0.05)
        ph = ph + st
    n = -1j * z1 / np.abs(z1)
    return ph, ((P - z) * np.conj(n)).real


def extremal(Z, axis, ph=None):
    """軸に平行な接点（axis 0：x の極値＝縦の線、1：y の極値）。phi と座標。"""
    part = (lambda a: a.real) if axis == 0 else (lambda a: a.imag)
    if ph is None:
        a = part(Z[1])
        i = np.flatnonzero((a > 0) != (np.roll(a, -1) > 0))
        ph = PHI[i] + 2 * np.pi / M * a[i] / (a[i] - a[(i + 1) % M])
    for it in range(6):
        j = np.rint(ph * M / (2 * np.pi)).astype(int)
        e = ph - j * 2 * np.pi / M
        W = part(Z[:, j % M])
        z = ((((((W[6] / 6) * e + W[5]) / 5 * e + W[4]) / 4 * e + W[3]) / 3 * e + W[2]) / 2 * e + W[1]) * e + W[0]
        if it == 5:
            return ph, z
        z1 = (((((W[6] / 5) * e + W[5]) / 4 * e + W[4]) / 3 * e + W[3]) / 2 * e + W[2]) * e + W[1]
        z2 = ((((W[6] / 4) * e + W[5]) / 3 * e + W[4]) / 2 * e + W[3]) * e + W[2]
        ph = ph - z1 / z2


# ---------------------------------------------------------------- 悪い組を全部出す
def grid(N):
    return 2 * round(T * N * N / 1.8)


def wmax(N):
    return max(c * N**-p for p, c in CONF)


def prepare(cv, N):
    """時間の塊ごとの曲線の表（置き方に依らないので使い回す）。"""
    nh = grid(N)
    vm = max(np.abs(cv.V).max(), 0.3)
    B = max(2, min(nh, int(0.9 * N / vm)))
    out = []
    for k0 in range(0, nh, B):
        k1 = min(k0 + B, nh)
        ks = np.arange(k0, k1 + 1)
        tn = cheb(ks[0] * T / nh, ks[-1] * T / nh, 6)
        Zs = [cv.at(t) for t in tn]
        ext = []
        for ax in (0, 1):
            pm, _ = extremal(Zs[3], ax)
            r = [extremal(Z, ax, pm) for Z in Zs]
            ext.append((np.array([a[0] for a in r]), np.array([a[1] for a in r])))
        out.append((ks, tn, Zs, lagrange(tn, ks * T / nh), ext))
    return out


def events(blocks, N, off):
    """悪い組の元：場所の番号・半歩・|d|・符号の替わり・足の phi。wmax(N) か符号の替わりで拾う。角は ((i+ox)h, (j+oy)h)。"""
    h, nh, wm = 1.0 / N, grid(N), wmax(N)
    o = off[0] + 1j * off[1]
    pid, kk, ad, fl, ph = [], [], [], [], []

    def take(d, phn, L, ks, ids):
        D = d @ L
        last = ks[-1] == nh
        s = D >= 0
        ch = np.zeros(D.shape, bool)
        ch[:, :-1] = s[:, 1:] != s[:, :-1]
        w = np.abs(D) <= wm
        if not last:
            w[:, -1] = False                             # 塊の継ぎ目は次の塊で数える
        a, b = np.nonzero(w | ch)
        pid.append(ids[a])
        kk.append(ks[b])
        ad.append(np.abs(D[a, b]))
        fl.append(ch[a, b])
        ph.append((phn[a] * L[:, b].T).sum(1))

    for ks, tn, Zs, L, ext in blocks:
        zm = Zs[3][0]
        c = zm / h - o
        fi, fj = np.floor(c.real).astype(int), np.floor(c.imag).astype(int)
        I = (fi[:, None, None] + np.arange(-1, 3)[None, :, None] + np.zeros((1, 1, 4), int)).ravel()
        J = (fj[:, None, None] + np.zeros((1, 4, 1), int) + np.arange(-1, 3)[None, None, :]).ravel()
        key = (I + 2 * N) * BIG + (J + 2 * N)
        dist = np.abs((I + 1j * J + o) * h - np.repeat(zm, 16))
        order = np.lexsort((dist, key))
        key, first = np.unique(key[order], return_index=True)
        sm = order[first] // 16
        P = ((key // BIG - 2 * N) + 1j * (key % BIG - 2 * N) + o) * h
        keep = dist[order[first]] < 1.3 * h
        key, sm, P = key[keep], sm[keep], P[keep]
        r = [foot(Z, P, PHI[sm]) for Z in Zs]
        take(np.array([a[1] for a in r]).T, np.array([a[0] for a in r]).T, L, ks, key)
        for ax in (0, 1):
            phn, X = ext[ax]
            oo = off[ax]
            for e in range(X.shape[1]):
                l0 = int(np.floor(X[3, e] * N - oo))
                ln = np.arange(l0 - 1, l0 + 3)
                up = 1 if (Zs[3][2][int(np.rint(phn[3, e] * M / 2 / np.pi)) % M].real if ax == 0 else Zs[3][2][int(np.rint(phn[3, e] * M / 2 / np.pi)) % M].imag) < 0 else 0
                ids = -((ax * 2 + up) * BIG * 4 + ln + 2 * N) - 1
                take(np.array([X[:, e] - (q + oo) * h for q in ln]), np.repeat(phn[:, e][None], 4, 0), L, ks, ids)
    return dict(pid=np.concatenate(pid), k=np.concatenate(kk), ad=np.concatenate(ad), fl=np.concatenate(fl), ph=np.concatenate(ph))


# ---------------------------------------------------------------- 数える量 3 つ
def m12(pid, k, s, pos, Lk, nh, gaps):
    """M1 と M2（間隔ごと）、3 半歩の組の平均。pos(s, k) ＝弧長、Lk(k) ＝全長（開いた線なら無限）。"""
    if len(k) == 0:
        return 0, [0] * len(gaps), 0.0, None
    g = np.concatenate([k, k - 1, k - 2])
    q = np.tile(pid, 3)
    ss = np.tile(s, 3)
    ok = (g >= 0) & (g <= nh - 1)
    g, q, ss = g[ok], q[ok], ss[ok]
    o = np.lexsort((q, g))
    g, q, ss = g[o], q[o], ss[o]
    u = np.r_[True, (g[1:] != g[:-1]) | (q[1:] != q[:-1])]
    g, ss = g[u], ss[u]
    cnt = np.bincount(g, minlength=nh)
    m1 = int(cnt.max())
    x = pos(ss, g)
    L = Lk(g)
    closed = np.isfinite(L).all()
    if closed:
        x = x % L
        G2, X2 = np.r_[g, g], np.r_[x, x + L]            # 閉じた曲線：1 周足して、続く並びを切らない
    else:
        G2, X2 = g, x
    o = np.lexsort((X2, G2))
    G2, X2 = G2[o], X2[o]
    m2 = []
    for d in gaps:
        br = np.r_[True, (G2[1:] != G2[:-1]) | (X2[1:] - X2[:-1] > d)]
        st = np.flatnonzero(br)
        ln = np.diff(np.r_[st, len(G2)])
        m2.append(int(np.minimum(ln, cnt[G2[st]]).max()))
    return m1, m2, float(cnt.mean()), int(cnt.argmax())


def m3(k, s, pos, Lk, W, arcs, gmin):
    """M3：左の端を悪い組 j に置いた弧（長さは j の時刻で測る）× 続く W 半歩。弧ごとに（最大、j）。"""
    n = len(k)
    if n == 0:
        return [(0, None)] * len(arcs)
    o = np.argsort(k, kind="stable")
    k, s = k[o], s[o]
    amax = max(arcs)
    closed = np.isfinite(Lk(k[:1])).all()
    pj, pi, pd = [np.arange(n)], [np.arange(n)], [np.zeros(n)]
    m = 1
    while m < n:
        near = k[m:] - k[:-m] < W
        if not near.any():
            break
        a = np.flatnonzero(near)
        b = a + m
        for j, i in ((a, b), (b, a)):                     # j ＝左の端
            ds = s[i] - s[j]
            if closed:
                ds = ds % (2 * np.pi)
            c = (ds >= 0) & (ds * gmin <= amax)
            if c.any():
                jj, ii, dd = j[c], i[c], ds[c]
                dist = pos(s[jj] + dd, k[jj]) - pos(s[jj], k[jj])
                e = dist <= amax
                pj.append(jj[e])
                pi.append(ii[e])
                pd.append(dist[e])
        m += 1
    pj, pi, pd = np.concatenate(pj), np.concatenate(pi), np.concatenate(pd)
    out = []
    span = int(k.max()) + 2 * W + 2
    for a in arcs:
        c = pd <= a
        key = np.sort(pj[c].astype(np.int64) * span + k[pi[c]])
        r = np.searchsorted(key, key + W, "left")         # 同じ j の中：span > k + W なので、別の j に入らない
        cnt = r - np.arange(len(key))
        b = int(cnt.argmax())
        out.append((int(cnt[b]), int(o[key[b] // span])))
    return out


def measure(cv, ev, N):
    h, nh = 1.0 / N, grid(N)
    lg = h * abs(np.log(h))
    W = 2 * int(np.ceil(N**0.5 - 1e-12))
    tt = lambda k: k * T / nh
    pos = lambda s, k: cv.arcpos(s, tt(k))
    Lk = lambda k: cv.length(tt(k))
    s = cv.label(ev["ph"], tt(ev["k"]))
    gmin = 0.98 * min((np.diff(np.r_[g, g[0]]) * M / (2 * np.pi) + L / (2 * np.pi)).min() for g, L in zip(cv.G[::16], cv.L[::16]))
    res = []
    for p, c in CONF:
        b = ev["fl"] | (ev["ad"] <= c * h**p)
        pid, k, ss, ph = ev["pid"][b], ev["k"][b], s[b], ev["ph"][b]
        co = pid >= 0
        m1, m2, mean, _ = m12(pid, k, ss, pos, Lk, nh, [4 * x * lg for x in CR])
        r3 = m3(k, ss, pos, Lk, W, [x * lg for x in CA], gmin)
        wh = []
        for v, j in r3:
            if j is not None:
                t = np.array([tt(k[j])])
                z = cv.at(t[0], 1)[1][int(np.rint(ph[j] * M / 2 / np.pi)) % M]
                wh.append([float(cv.vn(ph[j:j + 1], t)[0]), float(np.degrees(np.angle(-1j * z)) % 90)])
        stay = np.unique(pid, return_counts=True)[1].max() if len(pid) else 0
        res.append(dict(p=p, Cw=c, corners=int(co.sum()), lines=int((~co).sum()), M1=m1, mean3=mean, M2=m2, M3=[v for v, _ in r3], where3=wh, stay=int(stay)))
    return res


# ---------------------------------------------------------------- 答えの分かる例
def line_events(N, nv, d0, V, L0=1.6):
    """まっすぐな線 n·x = d0 + Vt、接線の座標 0〜L0。閉じた形：角ごとに、半歩の番号を式で出す。"""
    nh = grid(N)
    h, dt, wm = 1.0 / N, T / nh, wmax(N)
    n = np.array(nv) / np.hypot(*nv)
    r = int(2.2 * N)
    I, J = np.meshgrid(np.arange(-r, r + 1), np.arange(-r, r + 1), indexing="ij")
    a = (I * n[0] + J * n[1]) * h - d0
    s = (-I * n[1] + J * n[0]) * h
    c = (s >= 0) & (s <= L0) & (a >= -2 * wm) & (a <= V * T + 2 * wm)
    a, s, ids = a[c], s[c], np.flatnonzero(c.ravel())
    t = a / V                                            # 越える時刻
    kc = np.floor(t / dt).astype(int)
    pid, k, ad, fl, ss = [], [], [], [], []
    m = int(np.ceil(wm / (V * dt))) + 1
    for q in range(-m, m + 1):
        kq = kc + q
        d = np.abs(a - V * kq * dt)
        f = (q == 0) & (t > 0) & (kq < nh)
        g = (kq >= 0) & (kq <= nh) & ((d <= wm) | f)
        pid.append(ids[g]); k.append(kq[g]); ad.append(d[g]); fl.append(np.broadcast_to(f, g.shape)[g]); ss.append(s[g])
    return dict(pid=np.concatenate(pid), k=np.concatenate(k), ad=np.concatenate(ad), fl=np.concatenate(fl), s=np.concatenate(ss))


def line_measure(ev, N, p, c):
    h = 1.0 / N
    lg = h * abs(np.log(h))
    b = ev["fl"] | (ev["ad"] <= c * h**p)
    pos = lambda s, k: s
    Lk = lambda k: np.full(np.shape(k), np.inf)
    W = 2 * int(np.ceil(N**0.5 - 1e-12))
    m1, m2, mean, _ = m12(ev["pid"][b], ev["k"][b], ev["s"][b], pos, Lk, grid(N), [4 * x * lg for x in CR])
    return m1, m2, [v for v, _ in m3(ev["k"][b], ev["s"][b], pos, Lk, W, [x * lg for x in CA], 1.0)], mean


def naive(pid, k, s, pos, L, N, nh, gaps, arcs):
    """定めの字のままの遅い数え（照らし用）。"""
    W = 2 * int(np.ceil(N**0.5 - 1e-12))
    A = list(zip(pid.tolist(), k.tolist(), s.tolist()))
    m1, m2, m3_ = 0, [0] * len(gaps), [0] * len(arcs)
    for g in range(nh):
        d = {}
        for q, kk, ss in A:
            if g <= kk <= g + 2:
                d.setdefault(q, ss) if kk != g else d.__setitem__(q, ss)
        m1 = max(m1, len(d))
        x = sorted(float(pos(np.array([v]), np.array([g]))[0]) % L(g) for v in d.values())
        for i, gp in enumerate(gaps):
            n = len(x)
            for st in range(n):
                c, cur = 1, st
                while c < n:
                    nx = (cur + 1) % n
                    if (x[nx] - x[cur]) % L(g) <= gp:
                        c, cur = c + 1, nx
                    else:
                        break
                m2[i] = max(m2[i], c)
    for g in range(nh + 1):
        w = [a for a in A if g <= a[1] < g + W]
        for q, kk, ss in w:
            dd = [(b[2] - ss) % (2 * np.pi) for b in w]
            y = pos(ss + np.array(dd), np.full(len(dd), kk)) - pos(np.array([ss]), np.array([kk]))
            for i, a in enumerate(arcs):
                m3_[i] = max(m3_[i], int((y <= a).sum()))
    return m1, m2, m3_


REC = {24: (40, [0, 3, 20], [40, 42, 49]), 36: (99, [0, 2, 30], [99, 99, 116]), 48: (172, [0, 3, 31], [172, 175, 188]), 60: (270, [0, 2, 17], [270, 271, 280])}
TG = dict(ctr=0.5473 + 0.5119j, R=0.26)


def tools():
    ok = True

    def say(name, good, txt):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}：{txt} → {'合う' if good else '外れ'}", flush=True)

    cv = Curve("tg", **TG)
    psi = lambda z: np.sin(KW * z.real) * np.sin(KW * z.imag)
    z0 = TG["ctr"] + TG["R"] * np.exp(1j * PHI)
    e = max(np.abs(psi(cv.at(t, 0)[0]) - psi(z0)).max() for t in np.linspace(0, T, 11))
    kap = [((np.conj(z[1]) * z[2]).imag / np.abs(z[1])**3) for z in (cv.at(t, 2) for t in np.linspace(0, T, 31))]
    say("R0 界面の道（流れ関数の保存）", e < 1e-13, f"外れ {e:.1e}（窓 h⁴ は N = 768 で {768.0**-4:.1e}）。曲率 {min(k.min() for k in kap):.3f}〜{max(k.max() for k in kap):.3f}、max|V| = {np.abs(cv.V).max():.4f}、全長 {cv.L.min():.4f}〜{cv.L.max():.4f}")
    # R1：(E2) の総数（角だけ、p = 4）が前の記録（685_e2_count.py、枝の履歴 60c976ad）と合う
    for N, (sg, win, bad) in REC.items():
        ev = events(prepare(cv, N), N, (0, 0))
        co = ev["pid"] >= 0
        a = int(ev["fl"][co].sum())
        w = [int((ev["ad"][co] <= c * N**-4.0).sum()) for c in (1, 10, 100)]
        b = [int((ev["fl"][co] | (ev["ad"][co] <= c * N**-4.0)).sum()) for c in (1, 10, 100)]
        say(f"R1 (E2) の総数 N = {N}", (a, w, b) == (sg, win, bad), f"符号 {a}／前 {sg}、窓 {w}／{win}、悪い {b}／{bad}")
    # R2：並進する円。悪い組を、全部の角 × 全部の半歩の閉じた式と 1 つずつ比べ、3 つの量を遅い数えと比べる
    U, ctr, R = 0.31 - 0.17j, 0.5473 + 0.5119j, 0.26
    ct = Curve("trans", ctr=ctr, U=U, R=R)
    tt = np.array([0.02, 0.05, 0.075])
    be = np.angle(U)
    g0 = np.linspace(0.1, 6.0, 9)
    er = 0
    for t in tt:
        al = be + 2 * np.arctan(np.tan(g0 / 2) * np.exp(abs(U) * t / R)) % (2 * np.pi)
        d = (ct.label(al, np.full(9, t)) - (g0 + be) + np.pi) % (2 * np.pi) - np.pi
        er = max(er, np.abs(d).max())
    say("R2a 法線に沿って運ぶ座標（並進する円、閉じた式）", er < 2e-5, f"外れ {er:.1e} rad（弧の一番短い物は N = 768 で {np.log(768)/768/R:.1e} rad）")
    for N, off in ((24, (0, 0)), (36, (0.37, 0.81))):
        ev = events(prepare(ct, N), N, off)
        nh, h = grid(N), 1.0 / N
        tk = np.arange(nh + 1) * T / nh
        want = {}
        for i in range(-2, N + 2):
            for j in range(-2, N + 2):
                d = np.abs((i + off[0]) * h + 1j * (j + off[1]) * h - ctr - U * tk) - R
                sg = d >= 0
                for k in np.flatnonzero((np.abs(d) <= wmax(N)) | np.r_[sg[1:] != sg[:-1], False]):
                    want[((i + 2 * N) * BIG + j + 2 * N, int(k))] = abs(d[k])
        for ax, u, c in ((0, U.real, ctr.real), (1, U.imag, ctr.imag)):
            for up in (0, 1):
                for l in range(-2, N + 2):
                    d = c + (2 * up - 1) * R + u * tk - (l + off[ax]) * h
                    sg = d >= 0
                    for k in np.flatnonzero((np.abs(d) <= wmax(N)) | np.r_[sg[1:] != sg[:-1], False]):
                        want[(-((ax * 2 + up) * BIG * 4 + l + 2 * N) - 1, int(k))] = abs(d[k])
        got = {(int(a), int(b)): c for a, b, c in zip(ev["pid"], ev["k"], ev["ad"])}
        same = got.keys() == want.keys()
        dm = max(abs(got[q] - want[q]) for q in got) if same else float("nan")
        say(f"R2b 並進する円の悪い組 N = {N}", same and dm < 1e-3 * h**4, f"{len(got)} 組／閉じた式 {len(want)} 組、|d| の差の最大 {dm:.1e}（窓 h⁴ = {h**4:.1e}）")
        r = measure(ct, ev, N)
        lg = h * np.log(N)
        for q, (p, c) in enumerate(CONF):
            if c == 10.0:
                continue
            b = ev["fl"] | (ev["ad"] <= c * h**p)
            s = ct.label(ev["ph"][b], ev["k"][b] * T / nh)
            nv = naive(ev["pid"][b], ev["k"][b], s, lambda x, k: ct.arcpos(x, k * T / nh), lambda g: 2 * np.pi * R, N, nh, [4 * x * lg for x in CR], [x * lg for x in CA])
            say(f"R2c 3 つの量 N = {N}、p = {p}、C_w = {c:g}", (r[q]["M1"], r[q]["M2"], r[q]["M3"]) == nv, f"{(r[q]['M1'], r[q]['M2'], r[q]['M3'])}／遅い数え {nv}")
    # R2d：一番細かい格子で、塊の補間の |d| と、その時刻の曲線で直に出した |d| の差（窓の一番狭い物 h⁴ と比べる）
    N = 768
    ev = events(prepare(cv, N), N, (0.21, 0.67))
    b = np.random.default_rng(1).choice(np.flatnonzero(ev["pid"] >= 0), 60, replace=False)
    dm = 0
    for q in b:
        i = ev["pid"][q]
        P = np.array([(i // BIG - 2 * N + 0.21) + 1j * (i % BIG - 2 * N + 0.67)]) / N
        dm = max(dm, abs(abs(foot(cv.at(ev["k"][q] * T / grid(N)), P, ev["ph"][q:q + 1])[1][0]) - ev["ad"][q]))
    say("R2d 補間の距離 N = 768", dm < 0.02 * N**-4.0, f"差の最大 {dm:.1e}（窓 h⁴ = {N**-4.0:.1e}）")
    # R3：止まった円に角が乗る：(E3-3) が外れる（組は 2 つの場所〔角と、そこの接点の線〕× 2K 半歩 = 4K）
    c4 = []
    for N in (96, 192, 384, 768):
        cs = Curve("trans", ctr=0.5 + 0.5j - 0.26, U=0j, R=0.26)
        r = measure(cs, events(prepare(cs, N), N, (0, 0)), N)[0]
        K = int(np.ceil(N**0.5 - 1e-12))
        c4.append((r["M3"][0], 4 * K))
    a = np.polyfit(np.log([96, 192, 384, 768]), np.log([x[0] for x in c4]), 1)[0]
    say("R3 止まった円に角が乗る（外れる例）", all(x == y for x, y in c4) and a > 0.45, f"M3 = {[x[0] for x in c4]}／4K = {[x[1] for x in c4]}、冪 {a:.3f}（線 1/2）")
    # R4：平行に動くまっすぐな線。黄金比の傾き：3 つとも成る。傾き (1, 2)：1 つの段に角が並ぶので (E3-1)(E3-2) は外れ、(E3-3) は成る
    gr = (1 + 5**0.5) / 2
    Ns = (96, 192, 384, 768)
    for name, nv in (("黄金比", (1.0, gr)), ("(1, 2)", (1.0, 2.0))):
        r = [line_measure(line_events(N, nv, 0.7131, 0.6), N, 4.0, 1.0) for N in Ns]
        f = lambda v: float(np.polyfit(np.log(Ns), np.log(np.maximum(v, 1)), 1)[0])
        a1, a2, a3 = f([x[0] for x in r]), f([x[1][0] for x in r]), f([x[2][1] for x in r])
        good = (abs(a1) < 0.1 and max(x[1][0] for x in r) == 1 and a3 < 0.25) if name == "黄金比" else (a1 > 0.9 and a2 > 0.9 and a3 < 0.25)
        say(f"R4 まっすぐな線、傾き {name}", good, f"M1 = {[x[0] for x in r]}（冪 {a1:.2f}）、M2(c = 1/4) = {[x[1][0] for x in r]}（{a2:.2f}）、M3(A = 4) = {[x[2][1] for x in r]}（{a3:.2f}）、3 半歩の平均 {[round(x[3], 2) for x in r]}")
    print("道具の行：" + ("合う" if ok else "外れ"))
    return 0 if ok else 1


def tools2():
    """基の問題の曲線そのもので、3 つの量を、字のままの遅い数えと比べる（値を出した後に足した照らし）。"""
    cv, ok = Curve("tg", **TG), True
    for N, q in ((48, 0), (48, 3), (60, 7)):
        ev = events(prepare(cv, N), N, PROB["tg"][1][q])
        nh, h = grid(N), 1.0 / N
        lg, r = h * np.log(N), measure(cv, ev, N)
        for c in (0, 5):
            p, C = CONF[c]
            b = ev["fl"] | (ev["ad"] <= C * h**p)
            s = cv.label(ev["ph"][b], ev["k"][b] * T / nh)
            nv = naive(ev["pid"][b], ev["k"][b], s, lambda x, k: cv.arcpos(x, k * T / nh), lambda g: float(cv.length(g * T / nh)), N, nh, [4 * x * lg for x in CR], [x * lg for x in CA])
            got = (r[c]["M1"], r[c]["M2"], r[c]["M3"])
            ok &= got == nv
            print(f"R5 基の問題 N = {N}、置き方 {q}、p = {p:g}、C_w = {C:g}：{got}／遅い数え {nv} → {'合う' if got == nv else '外れ'}")
    return 0 if ok else 1


# ---------------------------------------------------------------- 数え
RND = np.random.default_rng(892).random((20, 2)).tolist()
PROB = {
    "tg": (lambda: Curve("tg", **TG), [[0.0, 0.0]] + RND),
    # 粘性の跳びの問題（crest/step/setups/flow.py の A0・A2）：半径 .25 の円が (.8, −.6) で並進。置き方 3 つ（中心 .5 + TH/N ＝格子の原点 −TH/N）＋乱数
    "visc": (lambda: Curve("trans", ctr=0.5 + 0.5j, U=0.8 - 0.6j, R=0.25), [[-0.40, -0.30], [-0.13, -0.71], [-0.77, -0.52]] + RND),
    # 止まった円：基の円のまま、と、中心 .5・半径 .25（格子が 4 の倍数なら角が乗る）
    "still": (lambda: Curve("trans", ctr=TG["ctr"], U=0j, R=0.26), [[0.0, 0.0]] + RND),
    "still0": (lambda: Curve("trans", ctr=0.5 + 0.5j, U=0j, R=0.25), [[0.0, 0.0]]),
    # 表面の波：線形の 1 つの形（cos 2φ）の振れ。運動学だけの模型（厳密解でない）。T の間に 1 周期、振幅 5 %
    "wave": (lambda: Curve("wave", ctr=TG["ctr"], R=0.26, eps=0.05, wT=2 * np.pi), [[0.0, 0.0]] + RND),
}


def run(prob, Ns, path):
    mk, offs = PROB[prob]
    cv = mk()
    rows = []
    for N in Ns:
        t0 = time.time()
        bl = prepare(cv, N)
        for q, off in enumerate(offs):
            rows.append(dict(prob=prob, N=N, place=q, res=measure(cv, events(bl, N, off), N)))
        print(f"{prob} N = {N}：置き方 {len(offs)}、{time.time() - t0:.1f} 秒", flush=True)
        json.dump(rows, open(path, "w"))
    return 0


def read(paths):
    rows = [r for p in paths for r in json.load(open(p))]
    for prob in dict.fromkeys(r["prob"] for r in rows):
        Rw = [r for r in rows if r["prob"] == prob]
        Ns = sorted({r["N"] for r in Rw})
        print(f"\n== {prob}（格子 {Ns}）")
        for q, (p, c) in enumerate(CONF):
            print(f"-- p = {p:g}、C_w = {c:g}")
            get = {"M1": lambda r: r["M1"], "平均(3 半歩)": lambda r: r["mean3"], "角の総数·h²": lambda r: r["corners"], "同じ場所の半歩の最大": lambda r: r["stay"]}
            for i, x in enumerate(CR):
                get[f"M2(c={x:g})"] = lambda r, i=i: r["M2"][i]
            for i, x in enumerate(CA):
                get[f"M3(A={x:g})"] = lambda r, i=i: r["M3"][i]
            for nm, f in get.items():
                v = {N: np.array([f(r["res"][q]) for r in Rw if r["N"] == N], float) * (N**-2.0 if "h²" in nm else 1) for N in Ns}
                mx, md, ce = [v[N].max() for N in Ns], [np.median(v[N]) for N in Ns], [v[N][0] for N in Ns]
                sl = lambda y, k: float(np.polyfit(np.log(Ns[-k:]), np.log(np.maximum(y[-k:], 1e-12)), 1)[0]) if min(y[-k:]) > 0 and len(Ns) >= k else float("nan")
                fm = lambda y: " ".join(f"{a:.3g}" for a in y)
                print(f"   {nm:14s} 最大 {fm(mx)} ｜中央 {fm(md)} ｜番 0 {fm(ce)} ｜冪（上の 4 格子）最大 {sl(mx, 4):+.2f}・中央 {sl(md, 4):+.2f}、（全部）最大 {sl(mx, len(Ns)):+.2f}")
                if nm.startswith("M3"):
                    print(f"      ÷h^(-1/2)：最大 {fm([a * N**-0.5 for a, N in zip(mx, Ns)])}")
            top = [max((r for r in Rw if r["N"] == N), key=lambda r: r["res"][q]["M3"][1])["res"][q] for N in Ns]
            print("      M3(A=4) の最大の所の V・法線の角（90 度の余り）：" + "、".join(f"{t['where3'][1][0]:+.2f}・{t['where3'][1][1]:.0f}°" if t["where3"] else "無し" for t in top))
    return 0


def judge(paths):
    """1 節で固定した線の当てはめ（C_w = 1・10 の 4 組。冪は丸めずに比べる）と、結果の表の行。"""
    rows = [r for p in paths for r in json.load(open(p))]
    for prob in dict.fromkeys(r["prob"] for r in rows):
        Rw = [r for r in rows if r["prob"] == prob]
        Ns = sorted({r["N"] for r in Rw})
        up = Ns[-4:]
        sl = lambda y: float(np.polyfit(np.log(up), np.log(y), 1)[0]) if min(y) > 0 else float("nan")
        get = [("M1", lambda r: r["M1"])] + [(f"M2 c={x:g}", lambda r, i=i: r["M2"][i]) for i, x in enumerate(CR)] + [(f"M3 A={x:g}", lambda r, i=i: r["M3"][i]) for i, x in enumerate(CA)]
        a = {}
        print(f"\n== {prob}（冪は格子 {up}）")
        for nm, f in get:
            for q, (p, c) in enumerate(CONF):
                v = [np.array([f(r["res"][q]) for r in Rw if r["N"] == N]) for N in Ns]
                mx, md = [int(x.max()) for x in v], [float(np.median(x)) for x in v]
                a[nm, q] = sl(mx[-4:]), sl(md[-4:]), mx[-4:]
                print(f"| {nm} | {p:g}・{c:g} | {'・'.join(map(str, mx))} | {'・'.join(f'{x:g}' for x in md)} | {a[nm, q][0]:.3f}／{a[nm, q][1]:.3f} |")
        qs = [q for q, (_, c) in enumerate(CONF) if c < 100]

        def line(nms, good, bad):
            z = [a[n, q] for n in nms for q in qs]
            return "成る向き" if all(good(x) for x in z) else "外れる向き" if any(bad(x) for x in z) else "決められない"

        print("(E3-1)", line(["M1"], lambda x: x[0] <= 0.15, lambda x: min(x[:2]) >= 0.25),
              "／(E3-2)", line(["M2 c=0.25", "M2 c=1"], lambda x: x[0] <= 0.05 and x[2][-1] <= x[2][0], lambda x: min(x[:2]) >= 0.2),
              "／(E3-3)", line(["M3 A=1", "M3 A=4"], lambda x: x[0] <= 0.30, lambda x: min(x[:2]) >= 0.45), end="")
        a1, s = [a["M1", q][0] for q in qs], [max(a["M3 A=1", q][0], a["M3 A=4", q][0]) + 2 * a["M1", q][0] for q in qs]
        g = [x < 0.25 and y < 0.5 for x, y in zip(a1, s)]
        print("／合わせて", "決められない" if np.isnan(s).any() else "成る向き" if all(g) else "外れる向き" if not any(g) else "決められない", f"（α₃ + 2α₁ = {'・'.join(f'{x:.3f}' for x in s)}）")
    return 0


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "--tools":
        sys.exit(tools())
    if a[0] == "--tools2":
        sys.exit(tools2())
    if a[0] == "--run":
        sys.exit(run(a[1], [int(x) for x in a[2].split(",")], a[3]))
    if a[0] == "--judge":
        sys.exit(judge(a[1:]))
    if a[0] == "--read":
        sys.exit(read(a[1:]))
