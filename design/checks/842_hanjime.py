"""842_hanjime.md の照らし。1 コア・数秒。
part1: 力の項の下からの限りの定数 min s1^2/(g s2)（一様な節点・まっすぐな線）。
使い方: python 842_hanjime.py part1
"""
import sys
import numpy as np


def phihat(w):
    """φ̃ のフーリエ変換 S^6 (w^-6 - w^-4/60)、S = 2 sin(w/2)。w=0 で 1。"""
    w = np.asarray(w, float)
    out = np.ones_like(w)
    nz = np.abs(w) > 1e-3
    S = 2 * np.sin(w[nz] / 2)
    out[nz] = S**6 * (w[nz] ** -6 - w[nz] ** -4 / 60)
    return out


def symbols(om, K=400):
    k = np.arange(-K, K + 1)
    W = om[:, None] + 2 * np.pi * k[None, :]
    F = phihat(W) ** 2
    return F.sum(1), (W**2 * F).sum(1), (W**4 * F).sum(1)


def part1():
    # 道具の行：節点の値 8/15, 2/9, 1/90 を逆変換で出す
    w = np.linspace(-400, 400, 800001)
    f = phihat(w)
    for x, ref in ((0, 8 / 15), (1, 2 / 9), (2, 1 / 90), (3, 0.0)):
        v = np.trapezoid(f * np.cos(w * x), w) / (2 * np.pi)
        print(f"phi({x}) = {v:.6f}  ref {ref:.6f}")
    om = np.linspace(1e-2, np.pi, 4000)
    g, s1, s2 = symbols(om)
    r = s1**2 / (g * s2)
    print("min g =", g.min(), " min s1^2/(g s2) =", r.min(), "at omega/pi =", om[r.argmin()] / np.pi)


if __name__ == "__main__":
    globals()[sys.argv[1]]()
