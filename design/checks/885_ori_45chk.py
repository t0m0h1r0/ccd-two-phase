"""V-885-ori ② の照らし：周期の線（長さ sqrt2 M = r Nc）で、行列を直に組んで特異値を見る（波の式を使わない）。"""
import importlib, os, sys
import numpy as np
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
L = importlib.import_module("885_ori_lib"); phi = L.phi
S2 = np.sqrt(2)


def build(M, Nc, half):
    LL = S2 * M; r = LL / Nc
    kn = np.unique(np.round(np.concatenate([np.arange(0, 2 * M + 1) / S2, (np.arange(0, 2 * Nc + 1)) * r / 2]), 12))
    kn = kn[np.concatenate([[True], np.diff(kn) > 1e-9])]
    gx, gw = np.polynomial.legendre.leggauss(12)
    a, b = kn[:-1], kn[1:]
    s = ((a + b)[:, None] / 2 + (b - a)[:, None] / 2 * gx).ravel(); w = ((b - a)[:, None] / 2 * gw).ravel()
    x, y = s / S2, -s / S2
    # 節点 (p,q)：周期 (M,-M)。D = p+q、p mod M
    idx = {}
    for D in range(-3, 6):
        for p in range(M):
            idx[(p, D)] = len(idx)
    def add(col, c, p, q, tgt):            # 節点 (p,q) の値 = c * …：全部 D >= -3 の自由な節点へ落とす
        D = p + q
        if D >= -3:
            if D <= 5:
                tgt[idx[(p % M, D)]] += c * col
            return
        if D == -4:
            for k in range(1, 7): add(col, c * L.E1[k - 1], p, q + k, tgt)
        if D == -5:
            for k in range(2, 8): add(col, c * L.E2[k - 2], p, q + k, tgt)
    n = len(idx)
    val = np.zeros((n, len(s))); der = np.zeros((n, len(s)))
    for D in range(-5, 6):
        for p in range(M):
            q = D - p
            v = np.zeros_like(s); d = np.zeros_like(s)
            for sh in (-1, 0, 1):
                X, Y = x - p - sh * M, y - q + sh * M
                v += phi(X) * phi(Y); d += (phi(X, 1) * phi(Y) + phi(X) * phi(Y, 1)) / S2
            add(v, 1.0, p, q, val); add(d, 1.0, p, q, der)
    # データの空間（正規直交）
    def sp(d, sh):
        B = np.stack([sum(phi(s / r - m - sh + j * Nc, d) for j in (-1, 0, 1)) for m in range(Nc)])
        G = (B * w) @ B.T; e, U = np.linalg.eigh(G)
        k = e > 1e-9 * e.max()
        return (U[:, k] / np.sqrt(e[k])).T @ B
    Ba, Bb = sp(1, half), sp(0, 0.0)
    As = np.hstack([(val * w) @ Ba.T, (der * w) @ Bb.T])
    # 余分な式：角 m（D = -5）の行の延ばし（隣りは列の延ばし）、D = -4 の 列 − 行
    T = []
    for p in range(M):
        t = np.zeros((n, 1)); one = np.ones(1)
        q = -5 - p
        for k in range(7): add(one, float((-1) ** k * comb(6, k)), p + k, q, t)
        T.append(t[:, 0])
        t = np.zeros((n, 1)); q = -4 - p
        for k in range(7): add(one, float((-1) ** k * comb(6, k)), p + k, q, t)
        T.append(t[:, 0])
    T = np.array(T).T
    U, e, _ = np.linalg.svd(T, full_matrices=False); Q = U[:, e > 1e-8 * e[0]]
    s0 = np.linalg.svd(As, compute_uv=False)
    p = As - Q @ (Q.T @ As)
    q2, _ = np.linalg.qr(As)
    return r, s0[-1], np.linalg.svd(p, compute_uv=False)[-1], np.linalg.svd(Q.T @ q2, compute_uv=False)[0], Q.shape[1]


for M, Nc in ((20, 12), (40, 24), (53, 31), (41, 20), (48, 23)):
    for half in (0.0, 0.5):
        print("M=%d Nc=%d ずらし %.1f: r=%.4f s0=%.4f 角度つき=%.4f rho1=%.4f 余分な式の階数 %d" % ((M, Nc, half) + build(M, Nc, half)))
