# V-1035 段 B：書き手の 2.2 節・4 節の表の数を別の作りで出し直し、2 回目の替わりのずれ・τQ・内積の案を見る。
# 書き手の台本は使わない（読んだ後）。小さい模型だけ。CREST の計算ではない。
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
import resource
resource.setrlimit(resource.RLIMIT_AS, (1 << 30, 1 << 30))
from itertools import product
from math import comb
import numpy as np

print("== 1. 2.2 節の q の範囲（細かい q の格子で直に当てる。根の式は使わない）")
Q = np.concatenate([np.linspace(1e-6, 1, 200001), np.linspace(1, 60, 590001)[1:], np.geomspace(60, 1e6, 2000)[1:]])


def ranges(ok):
    e = np.flatnonzero(np.diff(np.concatenate([[0], ok.astype(int), [0]])))
    return " ".join(f"({Q[a]:.4g},{Q[b-1]:.4g})" for a, b in zip(e[::2], e[1::2])) or "-"


for n in range(8):
    b = [(n >> (3 - i)) & 1 for i in range(4)]
    s = [b[i + 1] - b[i] for i in range(3)]
    for c in (1, 0, -1):
        # G=(1,0), Q=q(c, sqrt(1-c^2)) と置いて 2 次元のベクトルで長さを測る
        d = [np.hypot(s[k] + Q * c / 2 ** k, Q * np.sqrt(1 - c * c) / 2 ** k) / 2 ** k for k in range(3)]
        with np.errstate(divide="ignore", invalid="ignore"):
            r1, r2 = d[0] / d[1], d[1] / d[2]
        lo, hi = np.minimum(r1, r2), np.maximum(r1, r2)
        print("".join(map(str, b)), f"cos={c:2d} 3.3以上 {ranges(lo >= 3.3)} | 2.83以上 {ranges(lo >= 2.83)} | 2.83以下 {ranges(hi <= 2.83)}"
              f" | 1.25〜1.75次 {ranges((lo >= 2**1.25) & (hi <= 2**1.75))}")

print("== 2. 4 節の散り：直交は 8 つの桁の型の多項分布を厳密に足す（J=1,3,10）、同じ向きと J=60 は乱数（種 7、40 万組）")
S = [tuple(b[i + 1] - b[i] for i in range(3)) for b in product((0, 1), repeat=4)]


def word(d0, d1, d2):
    with np.errstate(divide="ignore", invalid="ignore"):
        r1 = np.where(d1 > 0, d0 / d1, np.where(d0 > 0, np.inf, 4.0))
        r2 = np.where(d2 > 0, d1 / d2, np.where(d1 > 0, np.inf, 4.0))
    return (r1 >= 3.3) & (r2 >= 3.3), (r1 <= 2.83) & (r2 <= 2.83), r1


for J in (1, 3, 10):
    for kind in ("直交", "同じ向き"):
        pmf = {(0, 0, 0): 1.0}
        for _ in range(J):
            new = {}
            for st, p in pmf.items():
                for x in S:
                    y = tuple(a + (v * v if kind == "直交" else v) for a, v in zip(st, x))
                    new[y] = new.get(y, 0) + p / 16
            pmf = new
        st = np.array(list(pmf), float)
        p = np.array(list(pmf.values()))
        L = (np.sqrt(st) if kind == "直交" else np.abs(st)) / 2.0 ** np.arange(3)
        ok, ng, r1 = word(*L.T)
        o = np.argsort(r1, kind="stable")
        cp = np.cumsum(p[o])
        qs = [r1[o][np.searchsorted(cp, x)] for x in (.1, .5, .9)]
        print(f"J={J} {kind}: 合う {p[ok].sum():.4f} 合わない {p[ng].sum():.4f} 読めない {1-p[ok].sum()-p[ng].sum():.4f}"
              f" r1 の 10・50・90% " + " ".join(f"{x:.2f}" for x in qs) + f" 3 つとも 0 {pmf[(0,0,0)]:.5f}")
rng = np.random.default_rng(7)
N = 400000
acc = {"直交": np.zeros((N, 3)), "同じ向き": np.zeros((N, 3))}
for _ in range(60):
    b = rng.integers(0, 2, size=(N, 4))
    g = b[:, 1:] - b[:, :-1]
    acc["直交"] += g * g
    acc["同じ向き"] += g
for kind, a in acc.items():
    L = (np.sqrt(a) if kind == "直交" else np.abs(a)) / 2.0 ** np.arange(3)
    ok, ng, r1 = word(*L.T)
    print(f"J=60 {kind}: 合う {ok.mean():.4f} 合わない {ng.mean():.4f} r1 " + " ".join(f"{x:.2f}" for x in np.quantile(r1, [.1, .5, .9], method="nearest"))
          + f" 3 つとも 0 {(a == 0).all(1).mean():.5f}")

print("== 3. 2 回目の替わり（書き手の 5.2 節の例に、2 回目の後で動く y3 を足す。c が 0.6 を越える時に 2 回目）")
al, be, v, y1, cs, T = 1.3, 0.9, 1.0, -1.0, 0.6, 1.0
t1 = 0.2371
# 厳密：y2 = -al*y1*(t-t1)、c = v t - al*y1*(t-t1)^2/2 = cs
A, B, C0 = -al * y1 / 2, v, v * t1 - cs
u = (-B + np.sqrt(B * B - 4 * A * C0)) / (2 * A)
t2 = t1 + u
cp = v - al * y1 * u
ex = np.array([-al * y1 * (T - t1), -be * y1 * (T - t2)])
k2 = -al * y1
sig = lambda x: (x % 1) if (x % 1) < .5 else (x % 1) - 1
print(f"t1={t1} t2={t2:.6f} c'(t2)={cp:.4f} a=kappa2*(t2-t1)/c'={k2*u/cp:.4f}")
for M in (50, 100, 200, 400, 800, 1600, 3200):
    tau = T / M
    y2 = y3 = c = 0.0
    R1 = R2 = tt = None
    for n in range(M):
        t = n * tau
        on1 = t + tau / 2 > t1
        on2 = c + tau / 2 * (v + y2) > cs  # 始めの速度で半歩進めた予測で決める
        if on1 and R1 is None:
            R1 = t
        if on2 and R2 is None:
            R2 = t
        y2n = y2 - tau * al * y1 * on1
        cn = c + tau * (v + (y2 + y2n) / 2)
        if tt is None and cn > cs:
            tt = t + tau * (cs - c) / (cn - c)
        y3 -= tau * be * y1 * on2
        y2, c = y2n, cn
    e3 = (y3 - ex[1]) / tau
    k3 = -be * y1
    s1 = sig(t1 / tau)
    print(f"M={M}: sigma1={s1:+.4f} 2 回目のずれ/tau 測 {(tt-t2)/tau:+.4f} 式 {-s1*k2*u/cp:+.4f} | theta2={t2/tau%1:.4f} ずれた theta2={tt/tau%1:.4f}"
          f" | e_y3/tau 測 {e3:+.4f}  書き手の見込みの形 {sig(tt/tau)*k3:+.4f}  直した形 {(sig(tt/tau)+s1*k2*u/cp)*k3:+.4f}")

print("== 4. tauQ：点と空間が解の速度で動く模型（P_±(s) は 3 次元の中の 1・2 次元、s' = l.y、加速度 0）")


def P(s, new):
    a = np.array([np.cos(0.7 * s), np.sin(0.7 * s), 0.3 + 0.2 * s])
    if not new:
        B_ = a[:, None]
    else:
        B_ = np.stack([np.array([0.2, np.cos(s), np.sin(s)]), np.array([1.0, 0.4 * s, 0.1])], 1)
    q = np.linalg.qr(B_)[0]
    return q @ q.T


def dP(s, new, h=1e-6):
    return (P(s + h, new) - P(s - h, new)) / (2 * h)


for move in (1.0, 0.0):
    l = move * np.array([0.8, -0.5, 0.6])
    y0 = P(0, False) @ np.array([1.0, 0.7, 0.5])
    u_ = P(0, True) @ y0
    j = u_ - y0
    Dp, Dm = dP(0, True), dP(0, False)
    kd = -((l @ y0) * (Dp @ y0 + P(0, True) @ Dm @ y0) - (l @ u_) * (Dp @ u_))
    Qj = (l @ j) * (Dp @ j)
    for th in (.1, .3, .49, .51, .7, .9):
        out = []
        for tau in (1e-3, 5e-4):
            yy, s = y0.copy(), 0.0
            for (dt, new) in ((th * tau, False), ((1 - th) * tau, True)):
                yy = P(s, new) @ yy
                n = 4
                for _ in range(n):  # 正しい流れ：y' = s'P'y、4 次の Runge-Kutta
                    f = lambda s, y: (l @ y, (l @ y) * (dP(s, new) @ y))
                    h = dt / n
                    a1 = f(s, yy); a2 = f(s + h/2*a1[0], yy + h/2*a1[1]); a3 = f(s + h/2*a2[0], yy + h/2*a2[1]); a4 = f(s + h*a3[0], yy + h*a3[1])
                    s, yy = s + h/6*(a1[0]+2*a2[0]+2*a3[0]+a4[0]), yy + h/6*(a1[1]+2*a2[1]+2*a3[1]+a4[1])
            Vm = P(tau / 2 * (l @ y0), th < .5) @ y0
            yn = P(tau * (l @ Vm), True) @ (2 * Vm - y0)
            out.append((yn - yy) / tau)
        e = 2 * out[1] - out[0]
        w = (th * kd + Qj) if th < .5 else (th - 1) * kd
        print(f"動き {move:.0f} th={th}: |e/tau| {np.linalg.norm(e):.5f}  sigma*kappa だけとの外れ {np.linalg.norm(e-(th if th<.5 else th-1)*kd):.5f}"
              f"  前半に Q を足した式との外れ {np.linalg.norm(e-w):.5f}  |Q|={np.linalg.norm(Qj):.5f}")

print("== 5. 内積の案：真が 2 次（t* でだけ kappa=0）でも、隣の差の向きが逆になる例")
A2 = np.array([[1.0, 1.0], [1.0, 1.2]])
w_, V_ = np.linalg.eigh(A2)
T = 0.06
for th in (0.158, 0.20):
    for M0 in (48, 192):
        ts = (2 * M0 // 3 + th) * T / M0
        yst = (V_ * np.exp(w_ * ts)) @ V_.T @ np.array([1.0, 0.0])
        ys = []
        for k in range(4):
            M = M0 * 2 ** k
            tau = T / M
            n = int(np.floor(ts / tau + .5))
            CN = np.linalg.solve(np.eye(2) + tau / 2 * A2, np.eye(2) - tau / 2 * A2)
            ys.append((np.linalg.matrix_power(CN, n) @ yst)[0] * ((1 - tau / 2) / (1 + tau / 2)) ** (M - n))
        d = -np.diff(ys)
        er = np.array(ys) - np.exp(-(T - ts))
        print(f"th={th} M0={M0}: 差×M^2 " + " ".join(f"{x*(M0*2**k)**2:+.3e}" for k, x in enumerate(d)) + "  誤差×M^2 " + " ".join(f"{x*(M0*2**k)**2:+.3e}" for k, x in enumerate(er)))

print("== 6. 2.3 節の (c)：G = tau_k G'、C = 0 の比")
f = lambda t: t if t < .5 else t - 1
for th in (.03, .06, .07, .1, .12):
    t = [th * 2 ** k % 1 for k in range(4)]
    d = [abs(f(t[k]) - f(t[k + 1]) / 4) / 4 ** k for k in range(3)]
    print(f"th={th}: 比 {d[0]/d[1]:.3f} {d[1]/d[2]:.3f}")
print("終わり")
