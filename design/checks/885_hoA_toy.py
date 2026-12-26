"""周期の箱 [0,1]^2・円の界面 1 つの小さい模型（方式ではない）。
Z' = {全体の定数の場 e_x, e_y} + {1 価の周期の流れ関数（Q1）の回転}。相は升目ごと。M_T・結び・K* は無い。
見る物：(1) 運動量 0 の Z' の元の流量 (2) 流量の厳密な式 c = A^{-1}<rho g, h> (3) 流量の分の重みつきの積
"""
import numpy as np

GP = np.array([0.5 - 0.5 / 3**0.5, 0.5 + 0.5 / 3**0.5])
a_frac = 0.2
R0 = (a_frac / np.pi)**0.5


def build(N, rin, rout):
    h = 1.0 / N
    I, J = np.meshgrid(np.arange(N), np.arange(N), indexing="ij")
    I, J = I.ravel(), J.ravel()
    nid = lambda i, j: (i % N) * N + (j % N)
    rows, cols, vx, vy, X, Y, rho = [], [], [], [], [], [], []
    r = 0
    xc, yc = (I + 0.5) * h - 0.5, (J + 0.5) * h - 0.5
    inside = xc**2 + yc**2 < R0**2
    for s in GP:
        for t in GP:
            q = r + np.arange(N * N)
            for di, dj, dx, dy in ((0, 0, -(1 - t), -(1 - s)), (1, 0, 1 - t, -s), (0, 1, -t, 1 - s), (1, 1, t, s)):
                rows.append(q); cols.append(nid(I + di, J + dj))
                vx.append(np.full(N * N, dy / h)); vy.append(np.full(N * N, -dx / h))
            X.append((I + s) * h - 0.5); Y.append((J + t) * h - 0.5)
            rho.append(np.where(inside, rin, rout)); r += N * N
    rows, cols = np.concatenate(rows), np.concatenate(cols)
    # 行ごとに 4 本の基底：col[行, 4]、値 [2 成分の行, 4]
    o = np.argsort(rows, kind="stable")
    col = cols[o].reshape(r, 4)
    col = np.r_[col, col]
    val = np.r_[np.concatenate(vx)[o].reshape(r, 4), np.concatenate(vy)[o].reshape(r, 4)]
    return (col, val), np.concatenate(X), np.concatenate(Y), np.concatenate(rho), h * h / 4


def run(N, rin, rout, alpha=0.75, K1=4):
    C, X, Y, rho, w = build(N, rin, rout)
    n = X.size
    W = np.concatenate([rho, rho]) * w
    col, val = C
    nn = N * N
    A = np.zeros((nn, nn))
    for i in range(4):
        for j in range(4):
            A += np.bincount(col[:, i] * nn + col[:, j], W * val[:, i] * val[:, j], nn * nn).reshape(nn, nn)
    Ai = np.linalg.inv(A[1:, 1:])
    del A

    def Ct(f):  # 回転の転置（節点 0 を止める）
        return np.bincount(col.ravel(), (val * f[:, None]).ravel(), nn)[1:]

    def Cu(q):
        return (val * np.r_[0.0, q][col]).sum(1)

    def solve(b):
        return Ai.dot(b)

    def Pc(g):
        return Cu(solve(Ct(W * g)))
    e = [np.r_[np.ones(n), np.zeros(n)], np.r_[np.zeros(n), np.ones(n)]]
    H = [ei - Pc(ei) for ei in e]
    Am = np.array([[np.sum(W * hi * hj) for hj in H] for hi in H])
    M = np.sum(rho) * w
    # 荷重 g：界面の外側・内側の帯（幅 2h）の接線の滑り 1、下半分だけ
    rr = np.hypot(X, Y)
    out = []
    for side in (+1, -1):
        d = side * (rr - R0)
        b = ((d > 0) & (d < 2.0 / N) & (Y < 0)).astype(float)
        g = np.r_[-Y / rr * b, X / rr * b]
        rhs = np.array([np.sum(W * g * hi) for hi in H])
        c = np.linalg.solve(Am, rhs)
        # 別の道：Z' の全体への射影を、定数を足した連立で直に解く
        B = np.stack([Ct(W * ei) for ei in e], 1)
        S = np.array([[np.sum(W * ei * ej) for ej in e] for ei in e]) - B.T @ np.stack([solve(B[:, k]) for k in (0, 1)], 1)
        f = Ct(W * g)
        c2 = np.linalg.solve(S, np.array([np.sum(W * g * ei) for ei in e]) - B.T @ solve(f))
        Pg = c2[0] * e[0] + c2[1] * e[1] + Pc(g - c2[0] * e[0] - c2[1] * e[1])
        flux = np.array([Pg[:n].sum(), Pg[n:].sum()]) * w
        mom = np.array([np.sum(W * g * ei) for ei in e]) / M
        nm = lambda v, p: np.sqrt(np.sum(W * v * v * np.r_[sig, sig]**(2 * p)))
        st = []
        for x0 in ((0.0, -R0), (R0, 0.0), (0.5, 0.5)):
            dx = (X - x0[0] + 0.5) % 1 - 0.5; dy = (Y - x0[1] + 0.5) % 1 - 0.5
            sig = np.sqrt(dx**2 + dy**2 + (K1 / N)**2)
            st.append((nm(Pg, alpha) / nm(g, alpha), nm(Pg, -alpha) / nm(g, -alpha)))
        out.append((side, c[0], c2[0], flux[0], mom[0], np.max(st)))
    lead = []
    for x0 in ((0.0, -R0), (R0, 0.0), (0.0, 0.0), (0.5, 0.5)):
        dx = (X - x0[0] + 0.5) % 1 - 0.5; dy = (Y - x0[1] + 0.5) % 1 - 0.5
        sig = np.sqrt(dx**2 + dy**2 + (K1 / N)**2); s2 = np.r_[sig, sig]
        p = np.sqrt(np.sum(W * H[0]**2 * s2**(2 * alpha)) * np.sum(W * H[0]**2 * s2**(-2 * alpha))) / Am[0, 0]
        lead.append(p)
    # 運動量 0 の Z' の元：h から運動量の分を引いた物の流量
    mh = np.sum(W * H[0] * e[0]) / M
    print(f"N={N:3d} rho_in/out={rin:g}/{rout:g}  A/rho_out={Am[0, 0] / rout:.4f}  "
          f"max |s^a h||s^-a h|/A={max(lead):.3f}  flux(h - mom)={1 - mh:.4f}")
    for o in out:
        print("   side %+d: c(式)=%.6e c(直)=%.6e 流量=%.6e  運動量/M=%.6e  最大の比(+-a)=%.3f" % o)


if __name__ == "__main__":
    for N in (16, 32, 48):
        for rin, rout in ((1, 1), (1, .01), (1, .001), (.01, 1), (.001, 1)):
            run(N, rin, rout)
