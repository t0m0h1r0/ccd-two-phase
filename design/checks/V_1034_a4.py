"""V-1034 段 B の小さい模型（CREST ではない）：紙 1034 の (A4') の Q・B の式のほかに落ちた O(tau) が在るか。
V_1034_ippo.py の模型に、配置で替わる重み W_s(q)（歩ごとに作り直す点の組）を足す。1 歩の間は、始めの配置・始めの表の重み W_-(q0) を使う（r3r_d.py 33 行）。
x = (q*, v)、v in Z_-(q*) から、段・終わりの表を (+,+)（前半）か (-,+)（後半）に決めて 1 歩し、
  前半：(Phi - Pi x)/tau - F_+(Pi x)、後半：(Phi - Pi x)/tau - DPi F_-(x) を、紙の Q・B と、落ちた分 Q_M・B_l の式と比べる。
終わりに、替わりの無い歩で、Theta 無し（H = 0）でも、重みが配置で替われば 1 歩の外れ / tau^2 が 0 に寄らない事を見る。"""
import json, os, numpy as np
exec(compile(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "V_1034_ippo.py"), encoding="utf-8").read().split("\nif __name__")[0], "V_1034_ippo.py", "exec"))
def W(o, s, q): return o["W"][s] + np.tensordot(q, o["Wq"][s], 1)
def F(o, s, q, V): qd, vd = rhs(o, s, W(o, s, q), q, V); return qd, vd
def one(o, sm, s1, s0, q0, V0, tau):
    w = W(o, s0, q0); qm = q0 + tau/2*(o["K"] @ V0); z = Z(o, sm, qm)
    Vm = z @ np.linalg.solve(z.T @ (w[:, None]*z) + tau/2*z.T @ o["A"] @ z, z.T @ (w*V0 + tau/2*o["F"]))
    q1 = q0 + tau*((o["K"] + o["H"]) @ Vm); return q1, P(o, s1, q1, w) @ (2*Vm - V0)
def rk(o, s, q, V, T, N=40):
    h = T/N
    for _ in range(N):
        a = F(o, s, q, V); b = F(o, s, q + h/2*a[0], V + h/2*a[1]); c = F(o, s, q + h/2*b[0], V + h/2*b[1]); d = F(o, s, q + h*c[0], V + h*c[1])
        q, V = q + h/6*(a[0] + 2*b[0] + 2*c[0] + d[0]), V + h/6*(a[1] + 2*b[1] + 2*c[1] + d[1])
    return q, V
nm = lambda a: float(np.linalg.norm(a))
for sd, theta in ((1, .4), (2, .4), (3, .4), (1, 0.)):
    o = make(sd, theta=theta); r = np.random.default_rng(sd + 90); o["Wq"] = {s: .3*r.uniform(-1, 1, (m, n)) for s in (-1, 1)}
    q = np.zeros(m); v = Z(o, -1, q) @ r.normal(size=k); v /= nm(v); w = W(o, -1, q); Pp = P(o, 1, q, w); u = Pp @ v; d = v - u; wm, wp = (o["K"] + o["H"]) @ v, (o["K"] + o["H"]) @ u
    Q = DP(o, 1, q, w, o["K"] @ v - wp) @ d; B = -Pp @ (DP(o, -1, q, w, o["H"] @ v) @ v)
    QM = rhs(o, 1, w, q, u)[1] - F(o, 1, q, u)[1]; ell = np.tensordot(wm, o["Wq"][-1], 1); z = Z(o, 1, q); BL = z @ np.linalg.solve(z.T @ (w[:, None]*z), z.T @ (ell*(u - v)))
    Pi = lambda qq, V: P(o, 1, qq, W(o, -1, qq)) @ V; fq, fv = F(o, -1, q, v); e = 1e-5; DPF = (Pi(q + e*fq, v + e*fv) - Pi(q - e*fq, v - e*fv))/(2*e)
    fr, re = [], []
    for tau in (1e-3, 5e-4, 2.5e-4):
        a = (one(o, 1, 1, -1, q, v, tau)[1] - u)/tau - F(o, 1, q, u)[1]; b = (one(o, -1, 1, -1, q, v, tau)[1] - u)/tau - DPF
        fr.append((nm(a - Q), nm(a - Q - QM))); re.append((nm(b - B), nm(b - B - BL)))
    no = []
    for wq in (1., 0.):
        o2 = dict(o); o2["Wq"] = {s: wq*o["Wq"][s] for s in o["Wq"]}
        no.append([round(nm(one(o2, -1, -1, -1, q, v, t)[1] - rk(o2, -1, q, v, t)[1])/t**2, 5) for t in (2e-2, 1e-2, 5e-3)])
    f = lambda x: [f"{y:.2e}" for y in x]
    print(json.dumps(dict(seed=sd, theta=theta, size=dict(Q=nm(Q), Q_M=nm(QM), B=nm(B), B_l=nm(BL)), front_paper=f([x[0] for x in fr]), front_with_QM=f([x[1] for x in fr]), rear_paper=f([x[0] for x in re]), rear_with_Bl=f([x[1] for x in re]), noswitch_over_tau2_W_moves=no[0], noswitch_W_still=no[1])))
