"""#1035 版 2 の差分の確かめ。
(1) 固定した 2 節と固定の台本が替わっていないか（git の中身を照らす）。
(2) 点が解の速度で動く小さい模型で、替わりの歩 1 つの誤差と、予測の点との差を照らす。
CREST は使わない。"""
import hashlib, subprocess, pathlib
import numpy as np

ROOT = str(pathlib.Path(__file__).resolve().parents[2])
FIX, OLD, NEW = "ca52cc16dbc18ba3c8de6f8efd777c3093029ccd", "107dd4e08d440cf08d61bd2950b4666e8a67349c", "14d3bb693e003ea294b4501a97af2f411586ae02"


def show(rev, path):
    return subprocess.run(["git", "-C", ROOT, "show", f"{rev}:{path}"], check=True, capture_output=True).stdout


def section(rev, path, head):
    out, on = [], False
    for ln in show(rev, path).split(b"\n"):
        if ln.startswith(b"## "):
            on = ln.startswith(("## " + head).encode())
        if on:
            out.append(ln)
    assert out
    return b"\n".join(out).rstrip(b"\n")


print("(1) 2 節と固定の台本の sha256（先頭 16 字）")
for name, path, head, revs in [("kotae 2 節", "design/checks/1035_kotae.md", "2.", (FIX, OLD, NEW)),
                               ("hiki 2 節", "design/checks/1035_hiki.md", "2.", ("36aa2fbd7208484a0e328c18bc9fde16ad27b935", OLD, NEW))]:
    b = [section(r, path, head) for r in revs]
    print(name, [r[:8] for r in revs], [hashlib.sha256(x).hexdigest()[:16] for x in b], "bytes", [len(x) for x in b], "一致" if len(set(b)) == 1 else "不一致")
for path, rev in [("design/checks/1035_hyou.py", FIX), ("design/checks/1035_mokei.py", "31ee7986193b2aa4135a38a3c79bf3c6c0e5b98b")]:
    b = [show(rev, path), show(OLD, path), show(NEW, path)]
    print(path, "固定・版1・版2", "一致" if len(set(b)) == 1 else ("版1と版2は一致" if b[1] == b[2] else "版1と版2が不一致"))

rng = np.random.default_rng(1035)
n = 4
M = {s: (rng.normal(size=(n, k)), 0.6 * rng.normal(size=(n, n, k))) for s, k in (("+", 3), ("-", 2))}
A = rng.normal(size=(n, n))
A = A @ A.T / n + 0.5 * np.eye(n)


def P(s, X):
    B0, B1 = M[s]
    q = np.linalg.qr(B0 + np.tensordot(X, B1, 1))[0]
    return q @ q.T


def DP(s, X, v, h=1e-5):
    return (P(s, X + h * v) - P(s, X - h * v)) / (2 * h)


def flow(s, X, y, T, m=200):
    def f(z):
        x, v = z[:n], z[n:]
        return np.concatenate([v, -P(s, x) @ A @ v + DP(s, x, v) @ v])
    z, h = np.concatenate([X, y]), T / m
    for _ in range(m):
        k1 = f(z); k2 = f(z + h / 2 * k1); k3 = f(z + h / 2 * k2); k4 = f(z + h * k3)
        z = z + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return z[:n], z[n:]


def step(X, y, tau, sm, s1):
    Pm = P(sm, X + tau / 2 * y)
    V = np.linalg.solve(np.eye(n) + tau / 2 * Pm @ A, Pm @ y)
    return P(s1, X + tau * V) @ (2 * V - y)


X0 = 0.2 * rng.normal(size=n)
y0 = P("-", X0) @ rng.normal(size=n)
Pp = P("+", X0)
w = Pp @ y0
j = w - y0
dPy, dMy, dPj = DP("+", X0, y0), DP("-", X0, y0), DP("+", X0, j)
kap = -Pp @ A @ w + Pp @ P("-", X0) @ A @ y0
kold = -Pp @ (dPy + dMy) @ y0
extra = dPj @ w
Q = dPj @ j
nm = np.linalg.norm
print("(2) 大きさ |j| |kappa| |kappa_動(7節の形)| |DP[j]y| |DP[j]j| |Q|", ["%.3f" % nm(v) for v in (j, kap, kold, dPj @ y0, dPj @ j, Q)])
print("恒等式 P_+ DP_+[y]y + DP_+[y]j =", "%.1e" % nm(Pp @ dPy @ y0 + dPy @ j))

print("theta（t* の空間） tau : |誤差/tau − 予測A| |誤差/tau − 予測B| |誤差/tau| : 予測の点の外れ/tau を (1/2−θ)j, j/2 と比べた残り")
for th, sm, label in [(0.0, "+", "0（前と数える）"), (0.2, "+", "0.2"), (0.4, "+", "0.4"), (0.7, "-", "0.7"), (0.9, "-", "0.9"), (1.0, "-", "1（後と数える）")]:
    for tau in (2e-3, 1e-3, 5e-4):
        Xs, ys = (X0, y0) if th == 0 else flow("-", X0, y0, th * tau)
        yp = P("+", Xs) @ ys
        Xe, ye = (Xs, yp) if th == 1 else flow("+", Xs, yp, (1 - th) * tau)
        e = (step(X0, y0, tau, sm, "+") - ye) / tau
        first = sm == "+"
        sig = th if first else th - 1
        a = sig * (kap + kold + extra) + (Q if first else 0)
        b = sig * (kap + kold) + (Q if first else 0)
        line = "%s %.0e : %.2e %.2e %.4f" % (label, tau, nm(e - a), nm(e - b), nm(e))
        if first:
            d = (flow("-", X0, y0, th * tau)[0] if th > 0 else X0)
            d = flow("+", d, P("+", d) @ (ys if th > 0 else y0), (0.5 - th) * tau)[0] - (X0 + tau / 2 * y0)
            line += " : %.2e %.2e" % (nm(d / tau - (0.5 - th) * j), nm(d / tau - j / 2))
        print(line)
