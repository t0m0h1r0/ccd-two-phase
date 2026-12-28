"""V-1034s の小さい模型（CREST ではない）。1034 版 3（0f79e8ba）の差分の確かめ。
(1) (A4') の残り zeta が位置の成分を持つと、定理 1' が成るか。
    c' = y = 1、y' = 0、面 g = c = 0、Pi = 恒等（kappa = 0）、D = 0。(A2)(A3) はそのまま成る。
    歩は (A4') の字のまま：面の手前 d = -c_n が (0, tau/2) なら c + tau + tau*zf、[tau/2, tau) なら c + tau + tau*zr。
    定理 1' の答は E/tau = zf（前半）か zr（後半）。
(2) 4 節の例：a=(1,0)、b=(1,1)、U は一様。kappa = 0 で <j,(j.grad)v> != 0 か。U が一様でない時の <(y.grad)y, U> も見る。"""
import numpy as np


def run(theta, tau, zf, zr, after=5):
    """面に着く時刻が (m + theta) tau。最後の E/tau と、残りが足された回数を返す。"""
    m = 10
    c0 = -(m + theta) * tau
    c, hits = c0, 0
    n_end = m + after
    for _ in range(n_end):
        d = -c
        if 0 < d < tau / 2:
            c, hits = c + tau + tau * zf, hits + 1
        elif tau / 2 <= d < tau:
            c, hits = c + tau + tau * zr, hits + 1
        else:
            c = c + tau
    return round(float((c - (c0 + n_end * tau)) / tau), 6), hits


print("(1) zeta の位置の成分")
for zf, zr in ((-0.8, 0.0), (-0.3, 0.0), (0.0, -0.8), (0.0, 0.0)):
    for theta in (0.05, 0.3, 0.45, 0.7, 0.95):
        want = zf if theta < 0.5 else zr
        got, hits = run(theta, 1e-3, zf, zr)
        print(f"zf={zf} zr={zr} theta={theta}: E/tau={got} 定理1'={want} 足した回数={hits}")

N = 32
x = 2 * np.pi * np.arange(N) / N
X, Y = np.meshgrid(x, x, indexing="ij")
ik = 1j * np.fft.fftfreq(N, 1 / N)


def grad(f):
    h = np.fft.fft2(f)
    return np.real(np.fft.ifft2(ik[:, None] * h)), np.real(np.fft.ifft2(ik[None, :] * h))


def adv(u, v):
    out = []
    for comp in v:
        fx, fy = grad(comp)
        out.append(u[0] * fx + u[1] * fy)
    return np.array(out)


def ip(u, v):
    return float(np.mean(u[0] * v[0] + u[1] * v[1]))


def stream(psi):
    px, py = grad(psi)
    return np.array([py, -px])


va, vb, v = stream(np.cos(X)), stream(np.cos(X + Y)), stream(np.cos(2 * X + Y))
print("(2) 4 節の例")
for name, U in (("U 一様", np.array([0.7 * np.ones_like(X), 0.4 * np.ones_like(X)])),
                ("U 一様でない", stream(np.cos(Y) + np.cos(2 * X + 2 * Y)))):
    y = U + va + vb
    j = -(va + vb)
    n = adv(y, y)
    print(name, dict(n_y=round(ip(n, y), 12), n_U=round(ip(n, U), 12), j_v=round(ip(j, v), 12),
                     jU=round(ip(j, U), 12), UU_v=round(ip(adv(U, U), v), 12),
                     UU_U=round(ip(adv(U, U), U), 12), jjv=round(ip(j, adv(j, v)), 12)))
