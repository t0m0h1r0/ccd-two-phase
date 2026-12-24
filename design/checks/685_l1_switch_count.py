"""#685 L1：円が動く時の、セルの「切れている」の切り替わりの総数（幾何だけ）。τ=1.8h²、曲線に大きさ h⁴ の乱れ（歩ごとに乱数の符号つきの半径のずれ）を足す。
数え＝続く時刻の間で状態の違うセルの数の和。予想：総数×h² が有界（L1）。止まった円（中心が格子の頂点・一般の位置）も。"""
import numpy as np
R = 0.25; T = 0.25; rng = np.random.default_rng(0)
def count(N, v, c0, jit):
    h = 1/N; tau = 1.8*h*h; K = int(round(T/tau)); tau = T/K; prev = None; tot = 0
    for k in range(K+1):
        c = np.array(c0)*1.0 + np.array(v)*k*tau; r = R + jit*h**4*rng.uniform(-1, 1)
        lo = np.floor((c - R)/h).astype(int) - 2; m = int(2*R/h) + 5
        i = lo[0] + np.arange(m); j = lo[1] + np.arange(m)
        dx0 = i*h - c[0]; dx1 = dx0 + h; dy0 = j*h - c[1]; dy1 = dy0 + h
        mnx = np.where((dx0 <= 0) & (dx1 >= 0), 0, np.minimum(abs(dx0), abs(dx1))); mxx = np.maximum(abs(dx0), abs(dx1))
        mny = np.where((dy0 <= 0) & (dy1 >= 0), 0, np.minimum(abs(dy0), abs(dy1))); mxy = np.maximum(abs(dy0), abs(dy1))
        cut = (np.hypot(mnx[:, None], mny[None, :]) <= r) & (np.hypot(mxx[:, None], mxy[None, :]) >= r)
        cur = {(i[a], j[b]) for a, b in zip(*np.nonzero(cut))}
        if prev is not None: tot += len(cur ^ prev)
        prev = cur
    return tot, K
for name, v, c in (("並進 (0.3,0.2)・一般の中心", (0.3, 0.2), (0.3131, 0.2717)), ("格子に沿う並進 (0.3,0)・中心が格子の線", (0.3, 0.0), (0.25, 0.25)),
                   ("止まった円・一般の中心", (0, 0), (0.5031, 0.5017)), ("止まった円・中心が格子の頂点", (0, 0), (0.5, 0.5))):
    print(name)
    for N in (16, 32, 64, 128):
        t, K = count(N, v, c, 1.0)
        print("  N=%3d 歩 %5d  切り替わり %6d  ×h² = %.3f" % (N, K, t, t/N**2))
