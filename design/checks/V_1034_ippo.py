"""V-1034 段 A の小さい模型（CREST ではない）：1 歩に表が 1 回替わる歩の O(tau) の項。
状態 (q, V)：q ＝配置（曲線と点をまとめた 3 成分）、V in Z(q) ⊂ R^6。Z_±(q) = 列空間(Z0_± + sum q_i Z_i±)。
極限の流れ：dq/dt = K V + H V（H ＝ Θ の動かす分。段の予測には無い）、V' = f_±(V) + (1-P)Z'alpha。s(q) = g.(q - q*) = 0 で V <- P_+ V（重みは旧い W_-）。
歩：段の配置 q0 + tau/2 K V0（H を入れない）、終わり q0 + tau (K+H) Vm、段の表は段の配置で、終わりの表は終わりの配置で決める。重み W は歩の始めの表の物を歩の終わりまで使う。
出す物：1 歩の誤差 / tau と、式（下の form）の差。tau を半分にして差が半分になれば、式が O(tau) の全部。"""
import json, numpy as np
rng = np.random.default_rng(1034)
n, m, k = 6, 3, 3
def make(sd, wjump=0.3, theta=0.4, act=1.0):
    r = np.random.default_rng(sd); o = {}
    o["Z0"] = {-1: r.normal(size=(n, k)), 1: None}; o["Z0"][1] = o["Z0"][-1] + .5*r.normal(size=(n, k))
    o["Zi"] = {s: act*.4*r.normal(size=(m, n, k)) for s in (-1, 1)}
    a = r.normal(size=(n, n)); o["A"] = a @ a.T/n; o["F"] = r.normal(size=n)
    o["W"] = {-1: np.ones(n), 1: 1 + wjump*r.uniform(-1, 1, n)}
    o["K"] = r.normal(size=(m, n))*.5; o["H"] = theta*r.normal(size=(m, n))*.5; o["g"] = r.normal(size=m); return o
def Z(o, s, q): return o["Z0"][s] + np.tensordot(q, o["Zi"][s], 1)
def P(o, s, q, w): z = Z(o, s, q); return z @ np.linalg.solve(z.T @ (w[:, None]*z), z.T*w)
def acc(o, s, q, w, V): z = Z(o, s, q); return z @ np.linalg.solve(z.T @ (w[:, None]*z), z.T @ (o["F"] - o["A"] @ V))
def rhs(o, s, w, q, V):
    z = Z(o, s, q); al = np.linalg.lstsq(z, V, rcond=None)[0]; qd = (o["K"] + o["H"]) @ V; zd = np.tensordot(qd, o["Zi"][s], 1) @ al
    return qd, acc(o, s, q, w, V) + zd - P(o, s, q, w) @ zd
def flow(o, s, w, q, V, T, N=40):
    h = T/N
    for _ in range(N):
        a = rhs(o, s, w, q, V); b = rhs(o, s, w, q + h/2*a[0], V + h/2*a[1]); c = rhs(o, s, w, q + h/2*b[0], V + h/2*b[1]); d = rhs(o, s, w, q + h*c[0], V + h*c[1])
        q, V = q + h/6*(a[0] + 2*b[0] + 2*c[0] + d[0]), V + h/6*(a[1] + 2*b[1] + 2*c[1] + d[1])
    return q, V
def step(o, tab, q0, V0, tau, s0):
    w = o["W"][s0]; qm = q0 + tau/2*(o["K"] @ V0); sm = tab(qm); z = Z(o, sm, qm)
    Vm = z @ np.linalg.solve(z.T @ (w[:, None]*z) + tau/2*z.T @ o["A"] @ z, z.T @ (w*V0 + tau/2*o["F"]))
    q1 = q0 + tau*((o["K"] + o["H"]) @ Vm); s1 = tab(q1); return q1, P(o, s1, q1, w) @ (2*Vm - V0), sm, s1
def DP(o, s, q, w, dq): e = 1e-5; return (P(o, s, q + e*dq, w) - P(o, s, q - e*dq, w))/(2*e)
def form(o, q, v, th):
    """O(tau) の係数の式。sigma*B + b_front / b_rear + (1-th)*q_W。項ごとに返す。"""
    w, w2 = o["W"][-1], o["W"][1]; Pp = P(o, 1, q, w); u = Pp @ v; d = v - u; wm, wp = (o["K"] + o["H"]) @ v, (o["K"] + o["H"]) @ u
    kap = acc(o, 1, q, w, u) - Pp @ acc(o, -1, q, w, v); D = lambda s, dq: DP(o, s, q, w, dq)
    move = D(1, wp) @ u - D(1, wm) @ v - Pp @ (D(-1, wm) @ v); sg = th if th < .5 else th - 1
    b = D(1, o["K"] @ v - wp) @ d if th < .5 else -Pp @ (D(-1, o["H"] @ v) @ v)
    qW = (1 - th)*(rhs(o, 1, w, q, u)[1] - rhs(o, 1, w2, q, u)[1]); return dict(kappa=sg*kap, move=sg*move, const=b, W=qW), sg*(wp - wm)
if __name__ == "__main__":
    for sd in (1, 2, 3):
        o = make(sd); q = np.zeros(m); r = np.random.default_rng(sd + 50); v = Z(o, -1, q) @ r.normal(size=k); v /= np.linalg.norm(v)
        sm = o["g"] @ (o["K"] + o["H"]) @ v; o["g"] *= np.sign(sm); u = P(o, 1, q, o["W"][-1]) @ v
        rate = [float(o["g"] @ o["K"] @ v), float(o["g"] @ (o["K"] + o["H"]) @ v), float(o["g"] @ (o["K"] + o["H"]) @ u)]
        # 横切りの速さを、替わりの前後と予測で同じ 1 にそろえる（この模型では g を選び直す）
        M3 = np.stack([o["K"] @ v, (o["K"] + o["H"]) @ v, (o["K"] + o["H"]) @ u]); o["g"] = np.linalg.solve(M3, np.ones(3))
        tab = lambda x: 1 if o["g"] @ x > 0 else -1
        for th in (.02, .2, .45, .55, .8, .98):
            row = []
            for tau in (1e-2, 5e-3, 2.5e-3):
                q0, V0 = flow(o, -1, o["W"][-1], q, v, -th*tau); qe, Ve = flow(o, 1, o["W"][1], q, P(o, 1, q, o["W"][-1]) @ v, (1 - th)*tau)
                q1, V1, sm_, s1 = step(o, tab, q0, V0, tau, -1); assert s1 == 1 and sm_ == (1 if th < .5 else -1), (sm_, s1, th)
                f, fq = form(o, q, v, th); tot = sum(f.values()); eV = (V1 - Ve)/tau; row.append((np.linalg.norm(eV), np.linalg.norm(eV - tot), np.linalg.norm((q1 - qe)/tau - fq), np.linalg.norm(eV - tot + f["const"])))
            print(json.dumps(dict(seed=sd, th=th, size={a: round(float(np.linalg.norm(b)), 4) for a, b in f.items()}, e_over_tau=[round(float(x[0]), 5) for x in row], rest=[f"{x[1]:.2e}" for x in row], rest_q=[f"{x[2]:.2e}" for x in row], rest_without_const=[round(float(x[3]), 4) for x in row])))
