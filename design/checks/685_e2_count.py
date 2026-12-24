#!/usr/bin/env python3
"""#685（B 8032699170 の D1 の行）：定理 A を照らす走りの設定で、187 の 5.2 節の (E2) の字のとおりの数え。
厳密な界面と格子だけ（流体の計算は無い。走りの値は読まない）。

(E2) の字：d(p,t) ＝格子の角 p から厳密な界面への符号つきの距離、t_k は半歩ごと。
  悪い（角・歩）＝ |d(p,t_k)| ≤ C₀h⁴、または d(p,·) の符号が t_k と t_{k+1} の間で替わる物。
  総数 ≤ C_* h^{−2}。

数える物（角 p、半歩の番号 k の組）：
  窓      |d(p,t_k)| ≤ C₀h⁴
  符号(端) sign d(p,t_k) ≠ sign d(p,t_{k+1})          （前の台本 des532 の数え）
  符号(字) [t_k, t_{k+1}] を nsub に割った点のどこかで符号が替わる（半歩の中の往復も拾う）
  悪い    窓 または 符号(字)（同じ組は 1 度だけ数える）

設定（D1 8019459379、B 8021035526 の 2）：Taylor–Green（ν = 0.01）、円 R = 0.26、中心 (0.5473, 0.5119)、
T = 0.075、τ = 1.8h²、N = 24・36・48・60。角は (i h, j h)。

使い方：--tools（道具の行だけ。先に流す）／引数なし（数え：標本 1024、割り 4）／--fine（標本 2048、割り 8）／--vzero
  流し方：ulimit -v 4000000 を付ける。scipy は使わない（界面の道は自前の RK4）。

道具の行：
  T0  界面の道：流れ関数の保存、刻みを半分にした差、出す時刻の割り方を替えた差
  T1  等速で並進する円：交わりの時刻は 2 次方程式で厳密。窓・符号(端)・符号(字)・悪い、を整数で比べる
  T2  行って戻る円：角 1 つを同じ半歩の中で 2 度越えさせる。(a) 割りの点で拾う (b) 割りの間の往復は「上の限り」が拾う
上の限り：割りの点のどこかで |d| ≤ h⁴ の組も足した数。割りの間の往復は、端で |d| ≤ |d̈|(L/nsub)²/2
  （L = 0.9h²。この流れでは |d̈| ≤ |∂_tu| + 2|u||∇u| ≈ 14 で、割り 4 でも 0.4h⁴ 以下）なので、落とさない。
"""
import sys
import numpy as np

KW = 2 * np.pi
NU = 0.01
CDEC = 2 * NU * KW * KW
Sfun = lambda t: (1 - np.exp(-CDEC * t)) / CDEC
amp = lambda t: np.exp(-CDEC * t)


def tg_path(ctr, R, times, m, ds=1e-4):
    """厳密な界面：dz/dS = u₀(z)、S(t) = (1 − e^{−ct})/c。古典の RK4（刻み ≤ ds）。scipy は使わない。
    道具の行 T0：流れ関数 sin(Kx) sin(Ky) が軌道の上で保たれる事と、刻みを半分にした差。"""
    th = 2 * np.pi * np.arange(m) / m
    z = ctr + R * np.exp(1j * th)

    def f(q):
        return np.sin(KW * q.real) * np.cos(KW * q.imag) - 1j * np.cos(KW * q.real) * np.sin(KW * q.imag)

    Ss = Sfun(np.asarray(times))
    out = [z.copy()]
    for s0, s1 in zip(Ss[:-1], Ss[1:]):
        n = max(1, int(np.ceil((s1 - s0) / ds)))
        dt = (s1 - s0) / n
        for _ in range(n):
            k1 = f(z)
            k2 = f(z + 0.5 * dt * k1)
            k3 = f(z + 0.5 * dt * k2)
            k4 = f(z + dt * k3)
            z = z + dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6
        out.append(z.copy())
    return np.array(out)


def tool_path():
    ctr, R, T = 0.5473 + 0.5119j, 0.26, 0.075
    ts = np.linspace(0, T, 97)
    psi = lambda q: np.sin(KW * q.real) * np.sin(KW * q.imag)
    Za = tg_path(ctr, R, ts, 256)
    Zb = tg_path(ctr, R, ts, 256, ds=5e-5)
    Zc = tg_path(ctr, R, np.linspace(0, T, 7), 256)        # 出す時刻の割り方を替える
    e1 = np.abs(psi(Za) - psi(Za[0])[None]).max()
    e2 = np.abs(Za - Zb).max()
    e3 = np.abs(Za[-1] - Zc[-1]).max()
    good = e1 < 1e-11 and e2 < 1e-11 and e3 < 1e-11
    print(f"T0 界面の道：流れ関数の保存 {e1:.1e}、刻み半分との差 {e2:.1e}、出す時刻の割り方を替えた差 {e3:.1e}"
          f"（窓 h⁴ は N = 60 で {60.0**-4:.1e}） → {'合う' if good else '外れ'}")
    return good


def geo(z):
    m = len(z)
    k = np.fft.fftfreq(m, 1 / m)
    k0 = k.copy()
    k0[m // 2] = 0
    F = np.fft.fft(z)
    d = np.fft.ifft(1j * k0 * F)
    dd = np.fft.ifft(-k**2 * F)
    g = np.abs(d)
    return d, g, (np.conj(d) * dd).imag / g**3


def signed_dist(z, N):
    """界面の近くの角の番号 i と、符号つきの距離（外が正）。最も近い標本の点の接する円で読む。"""
    h = 1.0 / N
    d, gg, kp = geo(z)
    nn = -1j * d / gg
    ij = np.unique((np.floor(z.real * N).astype(int) % N) * N + np.floor(z.imag * N).astype(int) % N)
    b = np.zeros((N, N), bool)
    b.ravel()[ij] = True
    near = b.copy()
    for a in (-1, 0, 1, 2):
        for c in (-1, 0, 1, 2):
            near |= np.roll(np.roll(b, a, 0), c, 1)
    i = np.flatnonzero(near.ravel())
    P = (i // N) * h + 1j * (i % N) * h
    W = P[:, None] - z[None]
    W = (W.real + 0.5) % 1 - 0.5 + 1j * ((W.imag + 0.5) % 1 - 0.5)
    j = np.abs(W).argmin(1)
    w = W[np.arange(len(i)), j]
    al = (w * np.conj(d[j] / gg[j])).real
    be = (w * np.conj(nn[j])).real
    kk = kp[j]
    dist = np.sign(kk) * np.sqrt(al**2 + (be + 1 / kk) ** 2) - 1 / kk
    return i, dist


def count(pathfun, T, N, C0s, m, nsub):
    steps = round(T * N * N / 1.8)
    nh = 2 * steps
    times = np.linspace(0, T, nh * nsub + 1)
    Z = pathfun(times, m)
    h = 1.0 / N
    res = dict(N=N, steps=steps, win=np.zeros(len(C0s), int), bad=np.zeros(len(C0s), int), end=0, lit=0, inner=0,
               stay=np.zeros(len(C0s), int), upper=np.zeros(len(C0s), int), pos=0)
    pos = np.zeros(N * N, bool)          # 割りの点のどこかで |d| ≤ h⁴（割りの間の往復を落とさないための上の限り）
    last = None
    s_start = None
    lit = np.zeros(N * N, bool)
    win = [np.zeros(N * N, bool) for _ in C0s]
    run = [np.zeros(N * N, int) for _ in C0s]
    for it, z in enumerate(Z):
        i, dist = signed_dist(z, N)
        s = np.zeros(N * N, np.int8)
        s[i] = np.sign(dist)
        if last is not None:
            lit |= (s.astype(int) * last) < 0
            pos[i] |= np.abs(dist) <= h**4
        if it % nsub == 0:
            if s_start is not None:          # 半歩 k = it/nsub − 1 を閉じる
                endc = (s.astype(int) * s_start) < 0
                res["end"] += int(endc.sum())
                res["lit"] += int(lit.sum())
                res["inner"] += int((lit & ~endc).sum())
                res["pos"] += int((pos & ~lit).sum())
                for q in range(len(C0s)):
                    res["bad"][q] += int((win[q] | lit).sum())
                    res["upper"][q] += int((win[q] | lit | pos).sum())
            for q, c0 in enumerate(C0s):       # 時刻 t_k の窓
                win[q] = np.zeros(N * N, bool)
                win[q][i] = np.abs(dist) <= c0 * h**4
                res["win"][q] += int(win[q].sum())
                run[q] = np.where(win[q], run[q] + 1, 0)
                res["stay"][q] = max(res["stay"][q], int(run[q].max()))
            if it == len(Z) - 1:               # 終わりの時刻：窓だけ
                for q in range(len(C0s)):
                    res["bad"][q] += int(win[q].sum())
                    res["upper"][q] += int(win[q].sum())
            s_start = s.astype(int)
            lit = np.zeros(N * N, bool)
            pos = np.zeros(N * N, bool)
            pos[i] = np.abs(dist) <= h**4
        last = s.astype(int)
    return res


# ---------------------------------------------------------------- 道具の行
def tool_translating_circle():
    """答えの分かる場：等速で並進する円。交わりの時刻は 2 次方程式で厳密。"""
    ctr, R, T = 0.5473 + 0.5119j, 0.26, 0.075
    U = 0.31 - 0.17j
    ok = True

    def path(times, m):
        th = 2 * np.pi * np.arange(m) / m
        return (ctr + U * times)[:, None] + R * np.exp(1j * th)[None]

    for N, m, nsub in ((24, 512, 4), (36, 1024, 8)):
        C0s = (1, 10, 1000)
        r = count(path, T, N, C0s, m, nsub)
        h = 1.0 / N
        nh = 2 * r["steps"]
        tk = np.linspace(0, T, nh + 1)
        g = np.arange(N) * h
        P = (g[:, None] + 1j * g[None]).ravel()
        e_end = e_lit = 0
        e_win = np.zeros(len(C0s), int)
        e_bad = np.zeros(len(C0s), int)
        for p in P:
            w0 = p - ctr
            w0 = (w0.real + 0.5) % 1 - 0.5 + 1j * ((w0.imag + 0.5) % 1 - 0.5)
            fk = np.abs(w0 - U * tk) - R
            # |w0 − U t|² = R²
            a, b, c = abs(U) ** 2, -2 * (w0 * np.conj(U)).real, abs(w0) ** 2 - R * R
            disc = b * b - 4 * a * c
            roots = [] if disc <= 0 else [(-b - np.sqrt(disc)) / (2 * a), (-b + np.sqrt(disc)) / (2 * a)]
            cnt = np.zeros(nh, int)
            for t0 in roots:
                if 0 < t0 < T:
                    cnt[min(int(np.floor(t0 / T * nh)), nh - 1)] += 1
            litk = cnt > 0
            e_lit += int(litk.sum())
            e_end += int((cnt % 2 == 1).sum())
            for q, c0 in enumerate(C0s):
                wk = np.abs(fk) <= c0 * h**4
                e_win[q] += int(wk.sum())
                e_bad[q] += int((wk[:-1] | litk).sum()) + int(wk[-1])
        good = (r["end"] == e_end and r["lit"] == e_lit and (r["win"] == e_win).all() and (r["bad"] == e_bad).all())
        ok &= good
        print(f"T1 並進する円（N = {N}、標本 {m}、割り {nsub}）：符号(端) {r['end']}／厳密 {e_end}、符号(字) {r['lit']}／{e_lit}、"
              f"窓 {[int(x) for x in r['win']]}／{[int(x) for x in e_win]}、悪い {[int(x) for x in r['bad']]}／{[int(x) for x in e_bad]}（C₀ = {C0s}） → {'合う' if good else '外れ'}")
    return ok


def tool_turning_circle():
    """答えの分かる場 2：行って戻る円 c(t) = c_b + U·(q_max − β(t − t*)²)。折り返しの時刻 t* を半歩の中に置き、
    角 1 つを、折り返しでわずかに（ε_d だけ）越えさせる：その角は、同じ半歩の中で 2 度、符号を替える。
    (a) 越える時刻が t* ± 0.3L（L ＝半歩）：割りの点で拾えるはず（符号(字) = 厳密）。
    (b) t* を割りの点からずらし、t* ± 0.02L：割りの間で往復するので符号(字) は落とし、上の限りが拾うはず。"""
    R, T = 0.26, 0.075
    U = 0.31 - 0.17j
    beta, qmax = 8.0, 0.05
    ok = True
    for N, m, nsub, off, frac, tag in ((36, 1024, 8, 0.5, 0.3, "a"), (36, 1024, 8, 0.5 + 1 / 32, 0.02, "b"),
                                       (48, 1024, 4, 0.5, 0.3, "a"), (48, 1024, 4, 0.5 + 1 / 16, 0.02, "b")):
        h = 1.0 / N
        steps = round(T * N * N / 1.8)
        nh = 2 * steps
        L = T / nh
        k0 = nh // 2
        tstar = (k0 + off) * L
        eps_d = abs(U) * beta * (frac * L) ** 2
        p0 = (N // 2 + 5) * h + 1j * (N // 2 - 3) * h
        cb = p0 - (R - eps_d) * U / abs(U) - U * qmax

        def path(times, mm):
            th = 2 * np.pi * np.arange(mm) / mm
            return (cb + U * (qmax - beta * (times - tstar) ** 2))[:, None] + R * np.exp(1j * th)[None]

        r = count(path, T, N, (1,), m, nsub)
        g = np.arange(N) * h
        P = (g[:, None] + 1j * g[None]).ravel()
        e_end = e_lit = e_inner = 0
        for p in P:
            w0 = p - cb
            w0 = (w0.real + 0.5) % 1 - 0.5 + 1j * ((w0.imag + 0.5) % 1 - 0.5)
            a, bq, c = abs(U) ** 2, -2 * (w0 * np.conj(U)).real, abs(w0) ** 2 - R * R
            disc = bq * bq - 4 * a * c
            if disc <= 0:
                continue
            cnt = np.zeros(nh, int)
            for q0 in ((-bq - np.sqrt(disc)) / (2 * a), (-bq + np.sqrt(disc)) / (2 * a)):
                if q0 < qmax:
                    dt = np.sqrt((qmax - q0) / beta)
                    for t0 in (tstar - dt, tstar + dt):
                        if 0 < t0 < T:
                            cnt[min(int(np.floor(t0 / T * nh)), nh - 1)] += 1
            e_lit += int((cnt > 0).sum())
            e_end += int((cnt % 2 == 1).sum())
            e_inner += int(((cnt > 0) & (cnt % 2 == 0)).sum())
        lit_upper = r["lit"] + r["pos"]
        base = r["end"] == e_end and r["lit"] <= e_lit <= lit_upper and e_inner >= 1
        good = base and (r["lit"] == e_lit if tag == "a" else r["lit"] < e_lit)
        ok &= good
        print(f"T2{tag} 行って戻る円（N = {N}、割り {nsub}）：符号(端) {r['end']}／厳密 {e_end}、符号(字) {r['lit']} ≤ 厳密 {e_lit} ≤ 上の限り {lit_upper}、"
              f"厳密の「半歩の中だけの往復」{e_inner}（数えた {r['inner']}） → {'合う' if good else '外れ'}")
    return ok


def vzero(ctr, R, T, nt=601, m=2048):
    ts = np.linspace(0, T, nt)
    Z = tg_path(ctr, R, ts, m)
    k = np.fft.fftfreq(m, 1 / m)
    k0 = k.copy()
    k0[m // 2] = 0
    out = []
    for t, z in zip(ts, Z):
        d, g, kp = geo(z)
        nn = -1j * d / g
        u = amp(t) * (np.sin(KW * z.real) * np.cos(KW * z.imag) - 1j * np.cos(KW * z.real) * np.sin(KW * z.imag))
        v = (u * np.conj(nn)).real
        vs = np.fft.ifft(1j * k0 * np.fft.fft(v)).real / g
        j = np.flatnonzero(v * np.roll(v, -1) <= 0)
        je = np.flatnonzero(vs * np.roll(vs, -1) <= 0)          # V の極値の点（∂_sV = 0）
        out.append((len(j), np.abs(vs[j]).min(), np.abs(v).max(), np.abs(vs).max(), (np.abs(v) * g).mean() * 2 * np.pi,
                    np.abs(v[je]).min(), len(je)))
    out = np.array(out)
    sweep = np.trapezoid(out[:, 4], ts)
    return ts, out, sweep


def main():
    ctr, R, T = 0.5473 + 0.5119j, 0.26, 0.075
    if "--tools" in sys.argv:
        ok = tool_path() & tool_translating_circle() & tool_turning_circle()
        print(f"道具の行：{'合う' if ok else '外れ'}")
        return 0 if ok else 1
    ts, out, sweep = vzero(ctr, R, T)
    print(f"V の零点（t を 601 点、標本 2048）：数は {int(out[:,0].min())}〜{int(out[:,0].max())}、零点での |∂_sV| の最小 {out[:,1].min():.4f}"
          f"（max|∂_sV| = {out[:,3].max():.4f}、max|V| = {out[:,2].max():.4f}）、V の極値の点（数 {int(out[:,6].min())}〜{int(out[:,6].max())}）での |V| の最小 {out[:,5].min():.4f}、"
          f"掃いた面積 ∫∮|V| = {sweep:.6f}")
    if "--vzero" in sys.argv:
        return 0
    C0s = (1, 10, 100)
    for m, nsub in ((1024, 4), (2048, 8)):
        if ("--fine" in sys.argv) != (m == 2048):
            continue
        for N in (24, 36, 48, 60):
            r = count(lambda tt, mm: tg_path(ctr, R, tt, mm), T, N, C0s, m, nsub)
            h2 = 1.0 / N**2
            print(f"N = {N}（歩 {r['steps']}、標本 {m}、割り {nsub}）：符号(端) {r['end']}、符号(字) {r['lit']}（半歩の中だけの往復 {r['inner']}）、"
                  f"窓 {[int(x) for x in r['win']]}、悪い {[int(x) for x in r['bad']]}（C₀ = {C0s}）、悪い × h² = {[round(float(x) * h2, 5) for x in r['bad']]}、"
                  f"÷ 掃いた面積 = {[float(round(float(x) * h2 / sweep, 3)) for x in r['bad']]}、上の限り（割りの点で |d| ≤ h⁴ も足す）× h² = "
                  f"{[round(float(x) * h2, 5) for x in r['upper']]}、同じ角に続けて居る半歩の最大 {[int(x) for x in r['stay']]}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
