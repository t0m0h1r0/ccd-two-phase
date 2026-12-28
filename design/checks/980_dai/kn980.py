"""#980：毎歩の K_n に要る素の和を、1 歩の中で書き出す足し。crest/step は書き換えない。
stop.py が作った 1 歩の字（stop.src）の、戻りの行だけに 1 欄 kn=... を足して読み直す（stop.py の rep と同じ型）。足しは y1・c1 が決まった後に読むだけで、状態に書かない。
手の式（u' = u - U。U = 0 なら u' = u。内積は古い点 q の和、記号は r3r_d.py の step）：
  r_s = lin(ym) - (tau/2) sg Km^T qf(c1)（終わりの曲線の力）、 r_e = load(B1, tg - B1 y1)
  d_n = E_after - E_before + sg dL - P + Phi = -2 ym.r_s - y1.r_e - |tg - B1 y1|^2/2 + sg mu dA
  線 12（力が 0 の時だけ）：同じ式で ym.r_s -> ym.r_s - U.(r_s の点の和)、 y1.r_e -> y1.r_e - U.(r_e の点の和)
床 F 用（980_tashikame.md 12.3 節）：dual_s・dual_e = r_s・r_e の、拘束の空間の、密度の重みの質量の双対ノルム。
どの丸めの式・どの E_n^+ にするかは決めない。素の和を両方書く（組み立ては kumu980.py）。"""
import time, resource, numpy as np, stop
from curve import area_quad
T, T3, D, RM, G = stop.T, stop.T3, stop.D, stop.RM, stop.G
A = "return P1, y1, dict(**so,"; B = "return P1, y1, dict(kn=KN.grab(tau, q, Bm, B1, t0, tg, ym, y1, lin, qf, Km, dm, F, c0, c1, Sm, S1, Pm, P1), **so,"
U = np.zeros(2)
def absquad(M, y, b=256):
    """|y|^T |M| |y|, a few rows at a time (no second matrix in memory)"""
    a = np.abs(y); return float(sum(a[i:i + b] @ (np.abs(M[i:i + b]) @ a) for i in range(0, len(a), b)))
def dual(P, r):
    """残り r の双対ノルム sqrt(r^T Z (Z^T M_rho Z)^-1 Z^T r)。質量の分解は stop.solve がその空間に置いた物（読むだけ）"""
    z = P["Z"].T @ r; return float(np.sqrt(max(z @ T.sl.cho_solve(P["Mr"], z), 0.)))
def grab(tau, q, Bm, B1, t0, tg, ym, y1, lin, qf, Km, dm, F, c0, c1, Sm, S1, Pm, P1):
    w0, p0, m0 = time.perf_counter(), time.process_time(), resource.getrusage(resource.RUSAGE_SELF).ru_maxrss; sg, rho = T3.SG, T3.rho
    rs = lin(ym) - tau/2*sg*(Km.T @ qf(T3.cvec(c1))); V0, Vm, V1 = t0, {p: Bm[p] @ ym for p in Bm}, {p: B1[p] @ y1 for p in B1}; rv = {p: tg[p] - V1[p] for p in B1}; re = q.load(B1, rv); half = lambda V: sum(rho[p]*float(q.w[p] @ V[p]**2) for p in V)/2
    o0, o1 = RM.Op(c0), RM.Op(c1); den = o0.sp + o1.sp; g = np.zeros(2*len(c0))
    for d in (0, 1): g[d::2] = (o0.W*(o0.Xp[:, d] + o1.Xp[:, d])/den) @ o0.dP
    nm = RM.gradA((c0 + c1)/2); mu = float(dm @ g/(nm @ dm)); dA = area_quad(c1) - area_quad(c0)
    o = dict(work_s=float(ym @ rs), work_e=float(y1 @ re), dual_s=dual(Pm, rs), dual_e=dual(P1, re), abs_work_s=float(np.abs(ym*rs).sum()), abs_work_e=float(np.abs(y1*re).sum()), drop=half(rv), dA=float(dA), mu=mu, L0=float(o0.W @ o0.sp), L1=float(o1.W @ o1.sp), sg=sg, before=half(V0), after=half(V1), abs_visc=tau*absquad(Sm.A, ym), abs_force=float(2*np.abs(F*ym).sum()), n_pts=int(sum(len(x) for x in q.w.values())), n_curve=len(o0.W), ndof=[Sm.ndof, S1.ndof])
    if U.any() and not F.any():
        uv = {p: np.repeat(U, len(q.w[p])//2) for p in q.w}; dot = lambda V: sum(rho[p]*float((q.w[p]*uv[p]) @ V[p]) for p in V); ms, me = dot({p: V0[p] - Vm[p] for p in Vm}), dot(rv)
        o.update(U=U.tolist(), work_s_U=o["work_s"] - ms, work_e_U=o["work_e"] - me, sum_s_U=ms, sum_e_U=me, before_U=half({p: V0[p] - uv[p] for p in V0}), after_U=half({p: V1[p] - uv[p] for p in V1}))
    o.update(secs=time.perf_counter() - w0, cpu=time.process_time() - p0, rss_up_GB=(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss - m0)/2**20); return o
def energy(P, y):
    """E_before（と u' の分）の、次の歩が使う点での値：最後の歩の E^+ を古い点の求積で読むため"""
    q = G.Pts.__new__(G.Pts); q.p = G.points(P["c"], [(0, 0)], T3.NGQ); o = [0., 0.]
    for p, (x, z, w) in q.p.items(): v = G.bmat(P["S"], p, x, z)[0] @ y; uv = np.repeat(U, len(w)); ww = np.tile(w, 2); o[0] += T3.rho[p]*float(ww @ v**2)/2; o[1] += T3.rho[p]*float(ww @ (v - uv)**2)/2
    return o
def install(u=(0., 0.), extra=()):
    """extra：試しだけが使う、ほかの差し替え（前, 後）の組"""
    global U; U = np.array(u, float); import sys; src = stop.src
    for a, b in [(A, B), *extra]: assert src.count(a) == 1, (a, src.count(a)); src = src.replace(a, b)
    T3.KN = sys.modules[__name__]; exec(compile(src, "step_with_kn", "exec"), T3.__dict__); T._step = T3.step; T3.step = T.step
