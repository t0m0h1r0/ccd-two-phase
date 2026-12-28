# V-1035 段 A：替わり 1 回の小さい線形の模型と、固定の線（3.3・2.83、差 3 つ・比 2 つ）の読み。
# 書き手の紙を見る前に書いた。CREST の計算ではない。入力なし。
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
import resource
resource.setrlimit(resource.RLIMIT_AS, (1 << 30, 1 << 30))
from collections import Counter
from fractions import Fraction as F
import numpy as np


def sig(t):
    return t if t < F(1, 2) else t - 1


def frac(t):
    return t - (t.numerator // t.denominator)


print("== 1. 係数 g = sigma(th) - sigma(frac 2th)/2 と、2 進の桁（厳密な有理数）")
for j in range(16):
    th = F(2 * j + 1, 32)
    g = []
    t = th
    for _ in range(3):
        g.append(sig(t) - sig(frac(2 * t)) / 2)
        t = frac(2 * t)
    b = format(j, "04b")
    want = [F(int(b[i + 1]) - int(b[i]), 2) for i in range(3)]
    assert g == want
    print(f"({j}/16,{j+1}/16) 桁 {b} g = " + " ".join(f"{str(x):>4}" for x in g))


def flow(A, t):
    w, V = np.linalg.eigh(A)
    return (V * np.exp(-w * t)) @ V.T


def cn(A, tau):
    I = np.eye(len(A))
    return np.linalg.solve(I + tau / 2 * A, I - tau / 2 * A)


def run(Am, P, Ap, y0, ts, T, M, off=0.0):
    """歩の端は off*tau ずらす（off>0 なら始めと終わりに短い歩）。真ん中が ts より後なら新しい空間で 1 歩。"""
    tau = T / M
    e = [0.0] + [(k + off) * tau for k in range(M + (off == 0.0))]
    e = [x for i, x in enumerate(e) if i == 0 or x > 1e-13]
    if off > 0:
        e.append(T)
    y = np.array(y0, float)
    new = False
    cache = {}
    for a, b in zip(e[:-1], e[1:]):
        h = b - a
        if not new and (a + b) / 2 > ts:
            y = P @ y
            new = True
        key = (new, round(h, 14))
        if key not in cache:
            cache[key] = cn(Ap if new else Am, h)
        y = cache[key] @ y
    if not new:
        y = P @ y
    return y


def exact(Am, P, Ap, y0, ts, T):
    return flow(Ap, T - ts) @ (P @ (flow(Am, ts) @ np.array(y0, float)))


def read(d):
    r1, r2 = d[0] / d[1], d[1] / d[2]
    if r1 >= 3.3 and r2 >= 3.3:
        return "合う", r1, r2
    if r1 <= 2.83 and r2 <= 2.83:
        return "合わない", r1, r2
    return "読めない", r1, r2


T = 1.0
a, b, al = 1.0, 3.0, 1.5
A2 = np.array([[a, al], [al, b]])
A1 = np.array([[a]])
E = np.array([[1.0], [0.0]])  # 埋め込み（細かくなる替わり）
R = np.array([[1.0, 0.0]])  # 射影（粗くなる替わり）


def scan(name, make, M0s, n=1600):
    print(f"== {name}")
    for M0 in M0s:
        cnt = Counter()
        cell = [Counter() for _ in range(16)]
        eo = []
        for i in range(n):
            th = (i + 0.5) / n
            ts = (np.floor(0.4 * M0) + th) * T / M0
            Am, P, Ap, y0 = make(ts)
            ys = [run(Am, P, Ap, y0, ts, T, M0 * 2 ** k) for k in range(4)]
            d = [np.linalg.norm(ys[k] - ys[k + 1]) for k in range(3)]
            w, r1, r2 = read(d)
            cnt[w] += 1
            cell[int(16 * th)][w] += 1
            ex = exact(Am, P, Ap, y0, ts, T)
            eo.append(max(np.linalg.norm(y - ex) * M0 * 2 ** k for k, y in enumerate(ys)))
        print(f"M0={M0}: 合う {cnt['合う']/n:.3f} 合わない {cnt['合わない']/n:.3f} 読めない {cnt['読めない']/n:.3f}"
              f"  真の誤差×歩の数の最大（位置と 4 本で） {max(eo):.3e}")
        print("   マスごと（合う/合わない/読めない）: " + " ".join(
            f"{j}:{c['合う']}/{c['合わない']}/{c['読めない']}" for j, c in enumerate(cell)))


scan("2. 細かくなる替わり（kappa=(0,-al*y1) が 0 でない。真は 1 次）",
     lambda ts: (A1, E, A2, [1.0]), [12, 48, 192])


def zero_kappa(ts):
    ys = np.array([1.0, 0.0])  # 替わる時に y2=0 → kappa=al*y2=0、2 次の係数 al^2*y1 は残る
    return A2, R, A1, flow(A2, -ts) @ ys


scan("3. 粗くなる替わりで、替わる時に kappa=0（真は 2 次）", zero_kappa, [12, 48, 192])

print("== 4. 端が替わらない時は、替わりの誤差が全部の冪で消える（差は (3/4)C tau^2 だけ）")
for th in (0.05, 0.10, 0.20, 0.30, 0.45, 0.55, 0.95):
    M0 = 192
    ts = (np.floor(0.4 * M0) + th) * T / M0
    ys = [run(A1, E, A2, [1.0], ts, T, M0 * 2 ** k) for k in range(4)]
    ex = exact(A1, E, A2, [1.0], ts, T)
    d = [np.linalg.norm(ys[k] - ys[k + 1]) for k in range(3)]
    w, r1, r2 = read(d)
    er = [np.linalg.norm(y - ex) for y in ys]
    print(f"th={th:.2f} 比 {r1:.3f} {r2:.3f} {w}  真の誤差×M: " + " ".join(f"{e*M0*2**k:.4f}" for k, e in enumerate(er)))

print("== 5. 半歩ずらした 2 本の差（同じ tau）：位置に依らず tau/2*|w|、kappa=0 なら速く減る")
for nm, mk in (("真は 1 次", lambda ts: (A1, E, A2, [1.0])), ("真は 2 次", zero_kappa)):
    for M0 in (12, 48, 192):
        v = []
        rr = []
        for i in range(160):
            th = (i + 0.5) / 160
            ts = (np.floor(0.4 * M0) + th) * T / M0
            Am, P, Ap, y0 = mk(ts)
            s = [np.linalg.norm(run(Am, P, Ap, y0, ts, T, M) - run(Am, P, Ap, y0, ts, T, M, 0.5)) for M in (M0, 2 * M0)]
            v.append(s[0] * M0)
            rr.append(s[0] / s[1])
        print(f"{nm} M0={M0}: 差×M の最小 {min(v):.4e} 最大 {max(v):.4e}  tau と tau/2 の差の比の最小 {min(rr):.3f} 最大 {max(rr):.3f}")

print("== 6. 替わりが n 回（先頭の項だけ。位置は独立・一様、2 進の桁で数える）")
rng = np.random.default_rng(1035)
N = 200000
for n in (1, 2, 3, 5, 20):
    bits = rng.integers(0, 2, size=(N, n, 4))
    g = (bits[:, :, 1:] - bits[:, :, :-1]) / 2
    for nm in ("向きが同じ（スカラー、重み 1）", "向きが直交（重み 1）"):
        G = np.abs(g.sum(1)) if nm[2] == "が" and "同じ" in nm else np.sqrt((g ** 2).sum(1))
        z = G < 1e-12
        # 先頭が 0 の差は tau^2 の項（比 4 とおく）だけが残る、とした極限の読み
        eps = 1e-6
        dd = np.where(z, eps * np.array([1.0, 0.5, 0.25]), G) * np.array([1.0, 0.5, 0.25])
        r1, r2 = dd[:, 0] / dd[:, 1], dd[:, 1] / dd[:, 2]
        ok = ((r1 >= 3.3) & (r2 >= 3.3)).mean()
        ng = ((r1 <= 2.83) & (r2 <= 2.83)).mean()
        print(f"n={n} {nm}: 合う {ok:.4f} 合わない {ng:.4f} 読めない {1-ok-ng:.4f}")
print("終わり")
