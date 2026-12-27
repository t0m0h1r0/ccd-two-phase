"""885_kaku の共通の部品（V-885-kaku）。長さの単位は h。
phi ＝ 1 次元の基底 φ̃（節点の値・1 階・2 階から作る区分 5 次。190 の 2 節）、ph ＝ その Fourier 変換。
hukumu(…) ＝「出力の波 1 つに、入ってくる入力の波を全部集める」時の、入力の波の番号の一覧（正負とも）。
"""
import numpy as np
PI = np.pi
V = [8/15, 2/9, 1/90, 0.0]
D1 = [0.0, -2/5, -1/20, 0.0]
D2 = [-9/10, 4/15, 11/60, 0.0]


def _coef():
    """区間 [k, k+1]（k = 0, 1, 2）の 5 次式の係数（左の端から）。"""
    out = []
    for k in range(3):
        a0, a1, a2 = V[k], D1[k], D2[k]/2
        m = np.array([[1, 1, 1], [3, 4, 5], [6, 12, 20]], float)
        rhs = [V[k+1]-a0-a1-a2, D1[k+1]-a1-2*a2, D2[k+1]-2*a2]
        out.append([a0, a1, a2, *np.linalg.solve(m, rhs)])
    return np.array(out)


C = _coef()


def phi(x, d=0):
    """φ̃ の d 階（d = 0, 1）。"""
    x = np.asarray(x, float)
    ax = np.abs(x)
    k = np.minimum(ax.astype(int), 2)
    t = ax-k
    c = C[k]
    if d == 0:
        y = c[..., 5]
        for q in (4, 3, 2, 1, 0):
            y = y*t+c[..., q]
    else:
        y = 5*c[..., 5]
        for q in (4, 3, 2, 1):
            y = y*t+q*c[..., q]
        y = y*np.sign(x)
    return np.where(ax < 3, y, 0.0)


def ph(x):
    """φ̂(x) = sinc(x/2)^6 (1 − x²/60)。"""
    x = np.asarray(x, float)
    return np.sinc(x/(2*PI))**6*(1-x*x/60)


def hukumu(J, kata=False):
    """入力の番号 j。kata = True は『負の側の数え忘れ』を入れた写し（例だけが使う）。"""
    return np.arange(0, J+1) if kata else np.arange(-J, J+1)
