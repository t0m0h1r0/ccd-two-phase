# C: second reading of S (momentum defect of point rebuilding), density from RHO.  Does not use G's script.
# S(t_k) = |sum_{n<k} sum_a rho_a (sum_moved w u_{n+1} - sum_new w u_{n+1})| / total mass, exact summation (math.fsum)
import math, os, numpy as np
import box_k as B
D, G, T3, RM, theta = B.D, B.G, B.T3, B.RM, B.theta
N, NC, TAU, RUN, PH, rho = B.N, B.NC, B.TAU, B.RUN, B.PH, B.rho
U = np.array([.6, .4])
def step(n):
    a, st, b = np.load(f"{RUN}/s_{n:03d}.npz"), np.load(f"{RUN}/st_{n+1:03d}.npz"), np.load(f"{RUN}/s_{n+1:03d}.npz")
    cp, cm, ym, c1, y1 = a["c1"], st["cm"], st["ym"], b["c1"], b["y1"].copy()
    Pm, P1 = RM.space(cm), RM.space(c1); Sm, S = Pm["S"], P1["S"]; q = B.pts(cp); qn = B.pts(c1)
    D.ZEX.update(z=D.trace(B.z0, 0., n*TAU), t=n*TAU)
    gs = B.evalz(cp, np.arange(T3.NTH)*NC/T3.NTH)
    terms = [[], []]; uni = [[], []]; mass = 0.; top = 0.
    for p in PH:
        gx, gz = T3.flow(Sm, p, ym, gs.real, gs.imag, TAU)[:2]
        x, z, w = q[p]; xx = T3.flow(Sm, p, ym, x, z, TAU)
        (PX,), rec = theta.fit(gx + 1j*gz, c1, T3.THETA, [xx[0] + 1j*xx[1]])
        X = x + (PX.real - x + .5) % 1 - .5; Z = z + (PX.imag - z + .5) % 1 - .5
        xn, zn, wn = qn[p]
        for sign, xs, zs, ws in ((1., X, Z, w), (-1., xn, zn, wn)):
            u, v, bad = T3.vel(S, p, y1, xs % 1, zs % 1); assert float(ws[bad].sum()) == 0.
            for d, f in enumerate((u, v)): terms[d].append(sign*rho[p]*ws*f)
            top = max(top, float(np.hypot(u, v).max()))
        mass += rho[p]*math.fsum(w)
        # uniform motion: old points moved by tau*U against the points of the curve moved by tau*U (exact value 0)
        cs = cp.copy(); shift = TAU*(U[0] + 1j*U[1])
        cs = cs + shift if np.iscomplexobj(cs) else cs + np.array([shift.real, shift.imag])
        qs = B.pts(cs) if p == PH[0] else qs
        for d in (0, 1): uni[d] += [rho[p]*w*U[d], -rho[p]*qs[p][2]*U[d]]
    ex = [math.fsum(np.concatenate(t)) for t in terms]
    naive = [float(np.concatenate(t)[::-1].sum()) for t in terms]
    un = [math.fsum(np.concatenate(t)) for t in uni]
    return ex, naive, un, mass, top
M = D.M; tot = np.zeros(2); nv = np.zeros(2); un = np.zeros(2); speed = 0.
for n in range(M):
    ex, naive, u_, mass, top = step(n); tot += ex; nv += naive; un += u_; speed = max(speed, top)
    if (n + 1) % (M//3) == 0:
        S = np.hypot(*tot)/mass; f1 = np.hypot(*(nv - tot))/mass; f2 = np.hypot(*un)/mass*speed/np.hypot(*U)
        print('N', N, 't=%d/3' % ((n+1)//(M//3)), 'S %.4e' % S, 'x %.3e y %.3e' % tuple(tot/mass), 'f_order %.2e f_uniform %.2e' % (f1, f2), 'S/f %.1f' % (S/max(f1, f2, 1e-300)), flush=True)
import resource; print('peak_GB %.2f' % (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20))
