"""V-885-ori：折り返しの数え落とし（負の側の波）に気づく例。
入力：長さ N の周期の線の上の関数 f(s) = sum_k f_k e^{i kap_k s}/sqrt(N)、kap_k = 2 pi k/N、|k| <= K。
作用素：整数の点での標本に幅 g の窓の記号 a(kap) を掛けた物（出力は l2）。
折り返しの式：出力の波 om には kap = om + 2 pi m（m は正負の両方）の入力が全部重なる。
  大きさ^2 = max_om sum_m |a(om + 2 pi m)|^2      （組 1 つが 1 行の行列なので、ちょうど）
K = N/2 の時、kap = +pi と -pi が同じ出力の波へ重なり、1 本ずつの大きさ 1 に対して sqrt(2)。
"""
import numpy as np


def direct(N, K, a):
    k = np.arange(-K, K + 1)
    s = np.arange(N)
    M = np.exp(2j * np.pi * np.outer(s, k) / N) / np.sqrt(N) * a(2 * np.pi * k / N)[None, :]
    return np.linalg.norm(M, 2)


def fold(N, K, a, drop_negative=False):
    best = 0.0
    for o in range(N):                         # 出力の波 om = 2 pi o/N（0 <= om < 2 pi）
        tot = 0.0
        for m in range(-3, 4):
            k = o + m * N
            if abs(k) > K:
                continue
            if drop_negative and k < 0:        # わざと入れた落ち
                continue
            tot += abs(a(np.array([2 * np.pi * k / N]))[0]) ** 2
        best = max(best, tot)
    return np.sqrt(best)


if __name__ == "__main__":
    ok = True
    for name, a in (("a=1", lambda x: np.ones_like(x)),
                    ("a=kap/pi（端で最大・奇）", lambda x: x / np.pi)):
        for N, K in ((16, 8), (16, 7), (24, 14)):
            d, f, g = direct(N, K, a), fold(N, K, a), fold(N, K, a, True)
            good, bad = abs(d - f) < 1e-12, abs(d - g) < 1e-12
            print(f"{name} N={N} K={K}: 直 {d:.6f} 式 {f:.6f} {'合' if good else '外れ'}"
                  f" / 落ちを入れた写し {g:.6f} {'合（折り返し無し）' if bad else '外れ'}")
            ok &= good and (bad == (K < N / 2))
    print("例は落ちに気づいた：", ok)
    # 本体の部品（885_ori_N.py の V と sieve）でも、負の側を落とすと気づくか
    import importlib, os, sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    N = importlib.import_module("885_ori_N"); L = N.L
    ka = (np.arange(N.NK) + .5) * N.DK
    # (a) スプラインの元の点の値：基底から直に組んだ大きさ（位相の最大）と、波の重み V の和
    r, Nc = 2.4, 400
    for der in (1, 0):
        V = N.Vup(der)
        s = np.arange(0, 1, 1 / 16) * r
        x = np.arange(Nc)
        G = np.stack([sum(L.phi(u - m + j * Nc, der) for j in (-1, 0, 1)) for u in s / r for m in [x]])
        gx, gw = np.polynomial.legendre.leggauss(8)
        u = ((np.arange(Nc) + .5)[:, None] + gx / 2).ravel(); w = np.tile(gw / 2, Nc) * r
        B = np.stack([sum(L.phi(u - m + j * Nc, der) for j in (-1, 0, 1)) for m in range(Nc)])
        e, U = np.linalg.eigh((B * w) @ B.T); k = e > 1e-9 * e.max()
        d = ((G @ (U[:, k] / np.sqrt(e[k]))) ** 2).sum(1).max()
        # 端の周波数に集めた写し（点の値の関数に |kap| > 1.2 だけを通す）は使わず、そのままの値で比べる
        full, half = 2 * V.sum() * N.DK / (2 * np.pi), V.sum() * N.DK / (2 * np.pi)
        good = d <= full; bad = d <= half
        print(f"点の値 der={der}: 直 {d:.4f} 上 {full:.4f} {'内' if good else '外れ'} / 負の側を落とした写し {half:.4f} {'内' if bad else '外れ'}")
        ok &= good and not bad
    # (b) 離れた点の標本：g = kap^12（|kap| <= 1.3）。Gram を直に組んだ固有値と sieve
    g = np.where(ka < 1.3, (ka + N.DK / 2) ** 12, 0.0)
    pt = np.array([0, 200.0, 401.0, 610.0])      # 間隔 200 以上（端の項 Var/2 が小さく、積分の半分の落ちが見える）
    kf = (np.arange(13000) + .5) * 1e-4                 # 直の積分は細かく（粗いと離れた点が周期で重なって見える）
    full_k = np.concatenate([-kf[::-1], kf]); gg = full_k ** 12
    Gm = (np.exp(1j * np.subtract.outer(pt, pt)[..., None] * full_k) * gg).sum(2).real * 1e-4 / (2 * np.pi)
    d = np.linalg.eigvalsh(Gm).max(); f = N.sieve(g, 1 / 200); h = f / 2
    print(f"標本：直 {d:.4f} 上 {f:.4f} {'内' if d <= f else '外れ'} / 負の側を落とした写し {h:.4f} {'内' if d <= h else '外れ'}")
    ok &= d <= f and d > h
    print("本体の部品も落ちに気づいた：", bool(ok))
