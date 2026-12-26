"""道具の行用：TABLE_KINK.md の問題の厳密解（t = 0）を、表の字から自分で書いた物（走りの台本の kink.py は使っていない）。
V_α(r) = r·g_α(r)（時刻 0、A = 1）。g_L = ω + β_L(r² − R²)、g_H = (ω + β_H(r² − R²))·χ(r)、χ = 1 − S((r − R₂)/(r₁ − R₂))、S は両端で 6 階までの微分が 0 の 13 次の段。
速度 u = −g·(y − c_y) + U_x、v = g·(x − c_x) + U_y。勾配は g と g'/r から。"""
import numpy as np
from numpy.polynomial import Polynomial as Po

R, R2, R1, W, UV = .26, .32, .45, 4., np.array([.6, .8]); X0 = np.array([.5473, .5119]); MU_H, MU_L = .01, 1e-4
_d = Po([0, 1]) ** 6 * Po([1, -1]) ** 6; _S = _d.integ(); _n = _S(1.); _S, _S1 = _S / _n, _d / _n
bL = W / R ** 2; bH = bL * MU_L / MU_H


def rel(x, y): return tuple((np.asarray(v, float) - X0[i] + .5) % 1. - .5 for i, v in enumerate((x, y)))


def g(ph, r):
    """g と g'/r（r は半径）。"""
    r = np.asarray(r, float)
    if ph == "L": return W + bL * (r ** 2 - R ** 2), np.full_like(r, 2 * bL)
    q = W + bH * (r ** 2 - R ** 2); q1 = 2 * bH; L = R1 - R2; s = np.clip((r - R2) / L, 0, 1); c, c1 = 1 - _S(s), -_S1(s) / L
    return q * c, q1 * c + q * c1 / np.maximum(r, 1e-12)


def vel(ph, x, y):
    a, b = rel(x, y); q, _ = g(ph, np.hypot(a, b)); return -q * b + UV[0], q * a + UV[1]


def uref(x, y):
    a, b = rel(x, y); i = a * a + b * b <= R * R; l, h = vel("L", x, y), vel("H", x, y); return np.where(i, l[0], h[0]), np.where(i, l[1], h[1])


def grad(ph, x, y):
    """u_x, u_y, v_x, v_y（時刻 0）。"""
    a, b = rel(x, y); q, p = g(ph, np.hypot(a, b)); return -p * a * b, -(q + p * b * b), (q + p * a * a), p * a * b
