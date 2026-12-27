"""892_e3_v.md の 4 節の照らし（1 コア・1 分以内）。
1. ならし T_U の H^{1/2} の作用素のノルム（定数を除く）：弧の数 M と幅 w を替えて、頭打ちか。
2. 節の質量行列の逆の裾（1 次の基底）：有限の台か、指数か。写しの 1 回の届く長さが有限かを見る一番簡単な例。
"""
import numpy as np


def tu(n, M, w):
    """周期 [0,1) の n 点。M 本の弧（長さ 2w、中心は等間隔 1/M）。T f = f - sum om_i (f - c_i)。"""
    x = np.arange(n) / n
    T = np.eye(n)
    for i in range(M):
        d = np.abs((x - (i + .5) / M + .5) % 1 - .5) - w
        o = np.clip(1 - d / w, 0, 1)
        o = o * o * (3 - 2 * o)
        T -= np.diag(o) - np.outer(o, o) / o.sum()
    return T


def half_norm(T):
    """seminorm |f|_{1/2}^2 = sum |k| |f_k|^2 の上の作用素のノルム（平均 0 の上。定数は T が写すので像の平均は落ちる）。"""
    n = len(T)
    k = np.abs(np.fft.fftfreq(n, 1 / n))
    F = np.fft.fft(np.eye(n), norm="ortho")
    A = F @ T @ F.conj().T
    s = np.sqrt(k[1:])
    return np.linalg.norm(s[:, None] * A[1:, 1:] / s[None, :], 2)


if __name__ == "__main__":
    print("1. T_U の H^{1/2} のノルム（n = 768）")
    for M in (1, 2, 4, 8, 16):
        print("  M = %2d" % M, " ".join("w=1/%d: %.3f" % (q, half_norm(tu(768, M, 1 / q))) for q in (64, 96, 128)))
    m = 60
    G = np.diag(np.full(m, 2 / 3)) + np.diag(np.full(m - 1, 1 / 6), 1) + np.diag(np.full(m - 1, 1 / 6), -1)
    r = np.abs(np.linalg.inv(G)[m // 2, m // 2:m // 2 + 12])
    print("2. 逆の隣どうしの比", np.round(r[1:] / r[:-1], 4), " 2 - sqrt 3 = %.4f" % (2 - 3 ** .5))
