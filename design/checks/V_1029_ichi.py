"""V-1029 段 B：替わりの歩の残り r^前 に位置の成分が在る時の、書き手の命題 2 の (5)-(7) の照らし（2 変数の抽象の模型。CREST ではない）。
状態 (g, y)。g < 0 が表 -、g >= 0 が表 +。F_- = (1, 0)、F_+ = (1, k)、Pi は恒等、kappa = (0, k)。始めが - で段が + の歩にだけ、残り r = (rc, ry) が足される。
終わりの表が - に戻った歩は、次の歩も「始めが -」になる。相手は極限の流れ。使い方：V_1029_ichi.py"""
import numpy as np
K = 1.0; T1 = 1.0; END = 1.5
def run(frac, k, rc, ry):
    tau = T1/(k + frac); g, y, t = -T1, 0.0, 0.0; worst = 0.0; kicks = 0; first = None
    while t + tau <= END + 1e-12:
        plus = g + tau/2 >= 0; kick = plus and g < -1e-12
        g, y = g + tau*(1 + (rc if kick else 0)), y + tau*((K if plus else 0) + (ry if kick else 0)); t += tau; kicks += kick
        e = np.array([g - (t - T1), y - K*max(t - T1, 0)])/tau; worst = max(worst, float(np.abs(e).max()))
        if kick and first is None: first = (e.copy(), "+" if g >= 0 else "-")
    return dict(first=first, last=e, worst=worst, kicks=kicks)
for rc, ry in ((0, 0), (0, -.125), (0, -.25), (.4, .3), (-.3, .3), (-.8, -.125), (-.9, 0), (-2., 0)):
    for f in (.125, .25):
        for k in (100, 1000):
            o = run(f, k, rc, ry); p = np.array([rc, f*K + ry]); print(f"rc={rc:5} ry={ry:6} theta={f:5} k={k:5} 替わる歩の外れ/tau={np.round(o['first'][0], 4)} 終わりの表={o['first'][1]} (5) の式={p} 残りが足された歩={o['kicks']} 終わりの外れ/tau={np.round(o['last'], 4)} 最大/tau={o['worst']:.4g}")
