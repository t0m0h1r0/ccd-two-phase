"""#685：Θ の標本数 M の小さい模型。A の theta.py をそのまま読み込む（R3R_DIR）。
目標＝φ̃ の閉曲線 c。像の曲線 X(θ)＝c(σ(θ))＋a·b(θ)·法線、b＝間隔 2π/K の周期 2 次 B スプライン型（C¹・2 階が節で跳ぶ）を K^{-2} 倍にしない形で高さ 1。
M 点の標本で theta.fit を通し、標本でない点（2^14）を同じ写像で運んで c との法線の隙間 g の L² を測る。予想：g≈(1−I_M)f、M≫K で M^{-5/2}。"""
import os, sys, numpy as np
sys.path.insert(0, os.environ["R3R_DIR"])
import theta
from curve import evalz
Nc = 16; R = 0.25; c = R*np.exp(2j*np.pi*np.arange(Nc)/Nc)
def spline_b(th, K, ph=0.37):
    u = (th*K/(2*np.pi) + ph) % K; i = np.floor(u).astype(int); s = u - i
    d = np.random.default_rng(1).standard_normal(K); d -= d.mean()           # 2 次 B スプラインの係数
    B = (0.5*(1-s)**2, 0.5 + s - s*s, 0.5*s*s)
    return d[(i-1) % K]*B[0] + d[i % K]*B[1] + d[(i+1) % K]*B[2]
def X(th, a, K, smooth=False):
    s = th*Nc/(2*np.pi); z = evalz(c, s); zp = evalz(c, s, 1); n = -1j*zp/np.abs(zp)
    b = np.cos(3*th) if smooth else spline_b(th, K)
    return z + a*b*n
def gap(P):
    sg = np.arange(0, Nc, 1/256); zc = evalz(c, sg); t = sg[np.concatenate([np.abs(P[a:a+2000, None] - zc[None, :]).argmin(1) for a in range(0, len(P), 2000)])]
    for _ in range(12):
        d = evalz(c, t) - P; p = evalz(c, t, 1); pp = evalz(c, t, 2); t = t - np.clip((np.conj(d)*p).real/(np.abs(p)**2 + (np.conj(d)*pp).real), -.05, .05)
    p = evalz(c, t, 1); return ((np.conj(-1j*p/np.abs(p)))*(P - evalz(c, t))).real
def run(M, K, a, smooth=False):
    th = np.arange(M)*2*np.pi/M; dense = (np.arange(2**14) + 0.31)*2*np.pi/2**14
    (Q,), rec = theta.fit(X(th, a, K, smooth), c, 0.08, [X(dense, a, K, smooth)], nmax=1)
    g = gap(Q); g0 = gap(X(dense, a, K, smooth))
    return float(np.sqrt(np.mean(g**2))), float(np.sqrt(np.mean(g0**2))), rec
a = 1e-5
print("道具の行（滑らかな f＝a cos3θ、既知：M=64 で g は丸めと a² の大きさ） M=64: g=%.1e（a²=%.0e）" % (run(64, 1, a, True)[0], a*a))
for K in (31, 62):
    print("K=%d（折れ %d 個） ‖f‖=%.2e" % (K, K, run(128, K, a)[1]))
    prev = None
    for M in (16, 32, 64, 128, 256, 512, 1024, 2048):
        g, g0, rec = run(M, K, a)
        print("  M=%5d  g/‖f‖=%.3e  傾き %s  標本の上の残り %.1e" % (M, g/g0, "%.2f" % np.log2(prev/g) if prev else "-", rec[-1])); prev = g
# 2M との比べが上界にならない例：f=a sin(Mθ/2·2) は M 点でも 2M 点でも 0
M = 64; th = np.arange(2*M)*np.pi/M
print("sin(Mθ) の 2M=128 点の値の最大 %.1e（f の最大 1）" % np.abs(np.sin(M*th)).max())
