# V-1035 段 A の足し：(1) 真が 2 次なのに「合わない」と読まれる例、(2) 真が 1 次なのに 1.5 次に見える例。
# V_1035_a.py と同じ模型（書き手の紙を見る前）。CREST の計算ではない。
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
import resource
resource.setrlimit(resource.RLIMIT_AS, (1 << 30, 1 << 30))
import numpy as np


def flow(A, t):
    w, V = np.linalg.eigh(A)
    return (V * np.exp(-w * t)) @ V.T


def cn(A, tau):
    I = np.eye(len(A))
    return np.linalg.solve(I + tau / 2 * A, I - tau / 2 * A)


def run(Am, P, Ap, y0, ts, T, M):
    tau = T / M
    r = ts / tau
    n = int(np.floor(r))
    n += (r - n) >= 0.5  # 近い方の端で替える（1023 の紙の 5 節の読み）
    y = np.linalg.matrix_power(cn(Am, tau), n) @ np.array(y0, float)
    return np.linalg.matrix_power(cn(Ap, tau), M - n) @ (P @ y)


def word(r1, r2):
    return "合う" if min(r1, r2) >= 3.3 else "合わない" if max(r1, r2) <= 2.83 else "読めない"


print("== 1. 真は 2 次（kappa=0）で「合わない」。a=1, b=1.2, al=1、粗くなる替わり、替わる時 y=(1,0)")
A2 = np.array([[1.0, 1.0], [1.0, 1.2]])
A1 = np.array([[1.0]])
R = np.array([[1.0, 0.0]])
print("A2 の固有値", np.linalg.eigvalsh(A2))
for T, M0 in [(t, m) for t in (0.15, 0.06) for m in (12, 48, 192)]:
    hit = []
    n = 1600
    for i in range(n):
        th = (i + 0.5) / n
        ts = (np.floor(2 * M0 / 3) + th) * T / M0
        y0 = flow(A2, -ts) @ np.array([1.0, 0.0])
        ys = [run(A2, R, A1, y0, ts, T, M0 * 2 ** k) for k in range(5)]
        ex = flow(A1, T - ts) @ (R @ (flow(A2, ts) @ y0))
        d = [np.linalg.norm(ys[k] - ys[k + 1]) for k in range(3)]
        r1, r2 = d[0] / d[1], d[1] / d[2]
        if word(r1, r2) == "合わない":
            er = [np.linalg.norm(y - ex) * (M0 * 2 ** k) ** 2 for k, y in enumerate(ys[:4])]
            hit.append((th, r1, r2, er))
    print(f"T={T} M0={M0}: 「合わない」 {len(hit)}/{n}")
    if hit:
        h = hit[len(hit) // 4]
        print(f"   位置の幅 {hit[0][0]:.4f}〜{hit[-1][0]:.4f}。例 th={h[0]:.4f} 比 {h[1]:.3f} {h[2]:.3f} 真の誤差×M^2 " + " ".join(f"{x:.3e}" for x in h[3]))

print("== 2. 真は 1 次で、比が 2 つとも 2.83 の近く（独立な替わり 4 つ。桁 0101・0100・0111・0111 の真ん中）")
Am, E, Ap = np.array([[1.0]]), np.array([[1.0], [0.0]]), np.array([[1.0, 1.5], [1.5, 3.0]])
T = 1.0
for M0 in (12, 48, 192, 768):
    ths = [5.5 / 16, 4.5 / 16, 7.4 / 16, 7.6 / 16]
    ys, exs = [], []
    for k in range(6):
        v = []
        for th in ths:
            ts = (np.floor(0.4 * M0) + th) * T / M0
            v.append(run(Am, E, Ap, [1.0], ts, T, M0 * 2 ** k))
        ys.append(np.concatenate(v))
    ex = np.concatenate([flow(Ap, T - (np.floor(0.4 * M0) + th) / M0) @ (E @ (flow(Am, (np.floor(0.4 * M0) + th) / M0) @ [1.0])) for th in ths])
    d = [np.linalg.norm(ys[k] - ys[k + 1]) for k in range(3)]
    r1, r2 = d[0] / d[1], d[1] / d[2]
    print(f"M0={M0}: 比 {r1:.3f} {r2:.3f}（傾き {np.log2(r1):.3f} {np.log2(r2):.3f}）{word(r1, r2)}  真の誤差×M "
          + " ".join(f"{np.linalg.norm(y-ex)*M0*2**k:.4f}" for k, y in enumerate(ys)))

print("== 3. 替わり 1 回、1 次と 2 次の項が直交する時の比（差の式だけ。z=(9/4)C^2 tau_2^2/|w|^2、桁 0101）")
for z in (8, 4, 2, 1, 0.5, 0.25, 0.1):
    f = lambda z: np.sqrt(4 * (1 + 4 * z) / (1 + z))
    print(f"z={z}: 比 {f(z):.3f} {f(z/4):.3f} {word(f(z), f(z/4))}")
print("終わり")
