"""V-885-ori ① の照らし：法線が (P, Q)/sqrt(P^2+Q^2) の周期の線で、結び・補間の写しを行列で直に組み、特異値を見る（波の式も V も使わない）。"""
import importlib, os, sys
from math import comb
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
L = importlib.import_module("885_ori_lib"); phi = L.phi
Q7 = np.zeros(7)
_y = {0: [1.0]}
base = np.array([-1.0, 2.0, -1.0]); pw = np.array([1.0])
for j, q in enumerate((1.0, 4 / 15, 3 / 50, 19727 / 1512000)):
    o = 3 - (len(pw) - 1) // 2
    Q7[o:o + len(pw)] += q * pw
    pw = np.convolve(pw, base)


def norms(P, Q, M, Nc, off, half=0.0, row=None):
    n0 = np.hypot(P, Q); c, s = P / n0, Q / n0
    LL = n0 * M; r = LL / Nc                       # 並進 M(-Q, P) で s が n0 M 増える
    B = np.arange(-1, 2)

    def bas(S, d, sh):
        return np.stack([sum(phi(S / r - m - sh + j * Nc, d) for j in (-2, -1, 0, 1, 2)) for m in range(Nc)])
    gx, gw = np.polynomial.legendre.leggauss(6)
    ne = int(np.ceil(LL * 5)); ed = np.linspace(0, LL, ne + 1)
    S = ((ed[:-1] + ed[1:])[:, None] / 2 + np.diff(ed)[:, None] / 2 * gx).ravel(); w = (np.diff(ed)[:, None] / 2 * gw).ravel()
    def ortho(d, sh):
        b = bas(S, d, sh); G = (b * w) @ b.T; e, U = np.linalg.eigh(G); k = e > 1e-9 * e.max()
        return (U[:, k] / np.sqrt(e[k])).T
    Ua, Ub = ortho(1, half), ortho(0, 0.0)
    def F0(p, q):                                   # 節点の値の行（a のデータ, b のデータ）
        d = c * p + s * q - off; ss = np.mod(-s * p + c * q, LL)
        return np.vstack([Ua @ bas(ss, 1, half), (Ub @ bas(ss, 0, 0.0)) * d]).T
    R = int(np.ceil(LL)) + 8
    H = R + 12
    gp, gq = np.meshgrid(np.arange(-H, H + 1), np.arange(-H, H + 1), indexing="ij"); gp, gq = gp.ravel(), gq.ravel()
    dd = c * gp + s * gq - off; st = -s * gp + c * gq
    k = (abs(dd) < 3 * (c + s) + 10 * (c + s) + .1) & (st > -14 * (c + s)) & (st < LL + 14 * (c + s))
    ix = np.full(((2 * H + 1), (2 * H + 1)), -1); ix[gp[k] + H, gq[k] + H] = np.arange(k.sum())
    tab = F0(gp[k], gq[k])

    def F(p, q):
        i = ix[p + H, q + H]; assert i.min() >= 0
        return tab[i]
    pp, qq = np.meshgrid(np.arange(-R, R + 1), np.arange(-R, R + 1), indexing="ij"); pp, qq = pp.ravel(), qq.ravel()
    d = c * pp + s * qq - off; ss = -s * pp + c * qq
    k = (abs(d) < 3 * (c + s) - 1e-9) & (ss >= -1e-9) & (ss < LL - 1e-9)
    pp, qq, d = pp[k], qq[k], d[k]
    def C(p, q):                                    # 準補間の係数 q*F
        return sum(Q7[i] * Q7[j] * F(p + i - 3, q + j - 3) for i in range(7) for j in range(7))
    C0 = C(pp, qq)
    e = -2 * (c + s) - d
    T = np.zeros_like(C0)
    for lab in ("x1", "y1", "x2", "y2"):            # x を先に選ぶ
        a = np.array([("x1" if v <= c + 1e-12 else "y1" if v <= s + 1e-12 else "x2" if v <= 2 * c + 1e-12 else "y2") for v in e])
        k = (e > 1e-9) & (a == lab)
        if not k.any():
            continue
        dist = int(lab[1]); co = L.E1 if dist == 1 else L.E2
        X, Y = (1, 0) if lab[0] == "x" else (0, 1)
        T[k] = -C0[k] + sum(co[i] * C(pp[k] + X * (dist + i), qq[k] + Y * (dist + i)) for i in range(6))
    if row is not None:                             # 格子に平行（法線 (0,1)、線の上の行 q = -2）：節点ごとに延ばしの向き（+1・-1）を与える
        T[:] = 0
        for i0, sg in row:
            i = np.where((pp == i0) & (qq == -2))[0]; assert len(i) == 1
            T[i] = -C0[i] + sum(L.E1[j - 1] * C(pp[i] + sg * j, qq[i]) for j in range(1, 7))
    x, y = off * c - s * S, off * s + c * S
    V = np.zeros((len(pp), len(S))); D = np.zeros_like(V)
    for j in (-1, 0, 1):
        A, Bb = x[None] - pp[:, None] + j * M * Q, y[None] - qq[:, None] - j * M * P
        V += phi(A) * phi(Bb); D += c * phi(A, 1) * phi(Bb) + s * phi(A) * phi(Bb, 1)
    sw = np.sqrt(w)
    a0, b0 = Ua @ bas(S, 1, half), Ub @ bas(S, 0, 0.0)
    val0 = np.vstack([a0, 0 * b0]); der0 = np.vstack([0 * a0, b0])
    I = np.hstack([(V.T @ C0 - val0.T).T * sw, (D.T @ C0 - der0.T).T * sw])
    K = np.hstack([(V.T @ T).T * sw, (D.T @ T).T * sw])
    n = lambda A: np.linalg.norm(A @ A.T, 2) ** .5
    return r, n(I), n(K), n(I + K)


if __name__ == "__main__":
    N = importlib.import_module("885_ori_N")
    Va, Vb = N.Vup(1), N.Vup(0); HP = N.high_part(); sVa, sVb = np.sqrt(Va), np.sqrt(Vb)
    rng = np.random.default_rng(5)
    for P, Q, M, Nc in ((1, 1, 16, 9), (1, 2, 11, 10), (2, 1, 11, 10), (1, 3, 8, 10), (2, 3, 7, 10), (1, 6, 4, 10), (6, 1, 4, 10), (1, 12, 3, 15), (12, 1, 3, 15), (1, 25, 2, 21)):
        al = np.arctan2(Q, P); A = np.pi / 2 - al if al < np.pi / 4 else al
        ds = 1 / np.hypot(P, Q)
        res = [norms(P, Q, M, Nc, o, h) for o, h in ((1e-6, 0), (ds * .999999, .5), (ds * rng.random(), .5), (ds * rng.random(), 0))]
        r = res[0][0]; m = np.max(np.array(res)[:, 1:], 0)
        c, s = max(np.cos(A), 0), np.sin(A)
        I, rest, _ = N.interp(c, c, s, s, sVa, sVb)
        t = sum(v[0] for v in N.tie_x(A, A, Va, Vb, HP) + N.tie_x(np.pi / 2 - A, np.pi / 2 - A, Va, Vb, HP))
        ok = m[0] <= I + rest + .015 and m[1] <= t and m[2] <= I + rest + .015 + t
        print("法線 (%d,%d) r=%.3f：直 補間 %.4f 結び %.4f 和の作用素 %.4f ／ 上 補間 %.4f 結び %.4f  %s" % (P, Q, r, *m, I + rest + .015, t, "内" if ok else "外れ"), flush=True)
    I, rest, _ = N.interp(0., 0., 1., 1., sVa, sVb); ax = N.axis(Va, Vb, HP)[0]
    for row in ([(-10, -1)], [(-10, -1), (-9, 1)], [(-14, -1), (-13, 1), (-6, -1)], [(-14, -1), (-12, 1), (-5, -1)]):
        m = np.max([norms(0, 1, 24, 10, 0.0, h, row)[1:] for h in (0, .5, .25)], 0)
        print("平行 r=2.4 %s：直 補間 %.4f 結び %.4f ／ 上 補間 %.4f 結び %.4f %s" % (row, m[0], m[1], I + rest + .015, ax, "内" if m[0] <= I + rest + .015 and m[1] <= ax else "外れ"))
