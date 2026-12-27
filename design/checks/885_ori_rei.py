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
