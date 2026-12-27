"""計器の部品の試し（答えの分かる小さい入力。1 歩は流さない）。成る例と外れる例の組で、線は値の前にここに書く。  tameshi_bubun.py 名"""
import os, sys, json, resource; resource.setrlimit(resource.RLIMIT_AS, (4*2**30,)*2); sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import hitotsu; hitotsu.fix(); import tameshi_kankyo as K; os.environ.update(K.ENV); [os.environ.pop(k, None) for k in K.CLEAN]
import run_keiki, inspect, numpy as np, fastA, r3t as T, theta, stop, keiki, utsushi, hat as H, terashi
from curve import evalz, area_quad
D, T3, RM, G = T.D, T.T3, T.RM, T.G; D.setup(); O = {}; BAD = []; rng = np.random.default_rng(943)
def say(name, ok, **v): O[name] = dict(ok=bool(ok), **v); ok or BAD.append(name)
same = lambda a, b: a.tobytes() == b.tobytes(); rel = lambda a, b: abs(a/b - 1)
c = np.asarray(RM.make_c(D.NC, (.31, .17), D.N)); ctr = (.5 + .31/D.N) + 1j*(.5 + .17/D.N); th = 2*np.pi*np.arange(256)/256; A0 = area_quad(c); R = np.sqrt(A0/np.pi); W = .08
wave = lambda eps: ctr + R/np.sqrt(1 + eps**2/2)*(1 + eps*np.cos(3*th))*np.exp(1j*th); z = wave(.004); P = ctr + (R + .12*(rng.random(400) - .5))*np.exp(2j*np.pi*rng.random(400)); fit = lambda: theta.fit(z, c, W, [P])
# 1. 円 1 つの Θ：計器の有無で、返る点と記録がビットで同じ
(a,), ra = fit(); org = {n: f for n, f in (("one", theta.one), ("offset", T._offset), ("near", theta.Curve.near))}; keiki.install("unused"); (b,), rb = fit(); F = keiki.CAP["fit"][-1]; rounds = len(ra) - 1
say("theta_same_bits", same(a, b) and ra == rb and rounds >= 2 and not same(a, P), rounds=rounds, e_n=ra)
q = F["pts"] + F["curve"]; say("reached_marks", all(i[0] for _, i in q) and all(v[3][0] for v in F["off"]) and len(F["off"]) == rounds + 1 and len(F["pts"]) == len(F["curve"]) == rounds and len(F["near"]) > 0, one=[i for _, i in q], offset=[v[3] for v in F["off"]], near_calls=len(F["near"]), near_it_max=max(i for _, i, _ in F["near"]), near_missed=sum(not k for k, _, _ in F["near"]), near_last_max=max(v for _, _, v in F["near"]), residual_max=max(float(np.abs(r).max()) for r, _ in q))
# 2. 反復の上限を下げると「届かない」の印が立ち、読みは次の 1 回の変化と一致する
G0 = theta.Curve(z); e0 = org["offset"](G0, c)
def low(src, frm, to, ns): s = src.replace(frm, to); assert src.count(frm) == 1; d = dict(ns); exec(compile(s, "low", "exec"), d); return d
L1 = lambda f, n, k: low(inspect.getsource(f), f"range({n})", f"range({k})", f.__globals__)
for k in (1, 2):
    keiki.CAP["fit"] = [dict(pts=[], curve=[], off=[], near=[])]; X = L1(utsushi.one, 40, k)["one"](G0, e0, W, P); r, (ok, it, ch) = keiki.CAP["fit"][-1]["pts"][0]; X0, X1 = (L1(org["one"], 40, j)["one"](G0, e0, W, P) for j in (k, k + 1))
    say(f"one_limit_{k}", same(X, X0) and not ok and it == k and same(r, X1 - X0) and np.abs(r).max() > 1e-12, mark=[ok, it, ch], residual_max=float(np.abs(r).max()), next_change=float(np.abs(X1 - X0).max()))
keiki.CAP["fit"] = [dict(pts=[], curve=[], off=[], near=[])]; f = L1(utsushi.offset, 20, 1)["offset"](G0, c); _, _, de, (ok, it, ch) = keiki.CAP["fit"][-1]["off"][0]; e1, e2 = (L1(org["offset"], 20, j)["offset"](G0, c) for j in (1, 2))
say("offset_limit_1", same(f, e1) and not ok and it == 1 and np.abs(de - (e2 - e1)).max() <= 4e-16 and np.abs(de).max() > 1e-12, mark=[ok, it, ch], reading=float(np.abs(de).max()), next_change=float(np.abs(e2 - e1).max()))
keiki.CAP["fit"] = [dict(pts=[], curve=[], off=[], near=[])]; f = L1(utsushi.near, 8, 1)["near"](G0, P); g = L1(org["near"], 8, 1)["near"](G0, P); m = keiki.CAP["fit"][-1]["near"]; say("near_limit_1", all(same(u, v) for u, v in zip(f, g)) and len(m) == 1 and not m[0][0] and m[0][1] == 1, mark=m[0])
hold = utsushi.offset; utsushi.offset = L1(hold, 20, 1)["offset"]
try: fit(); say("offset_copy_differs_stops", False)
except RuntimeError as x: say("offset_copy_differs_stops", "copy of offset" in str(x))
utsushi.offset = hold
# 3. ε：測りの値に決まったずれ δ を入れると読みは −δ、入れなければ丸め
dl = 1e-7*np.cos(5*th); mark = "    r_k = evalz(c, t)"; D_ = low(inspect.getsource(utsushi.offset), mark, "    e = e + DL\n" + mark, {**utsushi.offset.__globals__, "DL": dl}); n_ = lambda v: keiki.nm(v, 2*np.pi*R/256); v = []
for fn in (utsushi.offset, D_["offset"]): keiki.CAP["fit"] = [dict(pts=[], curve=[], off=[], near=[])]; fn(G0, c); v.append(keiki.CAP["fit"][-1]["off"][0][2])
say("eps_injected", np.abs(v[1] + dl).max() <= 1e-14 and rel(n_(v[1])[0], n_(dl)[0]) < 1e-6 and np.abs(v[0]).max() <= 1e-14, put=n_(dl), read=n_(v[1]), read_without=n_(v[0]))
# 4. j_stop：半径だけが違う円（重ね直し 0 回）で、読み = |δR|·√(2πR)
dR = 1e-4; keiki.CAP["fit"] = [dict(pts=[], curve=[], off=[], near=[])]; stop._f(ctr + (R - dR)*np.exp(1j*th), c, W, [P], tol=0., nmax=0); o = keiki.CAP["fit"][-1]["off"]; ln = float(np.abs(o[-1][0].d1).mean()*2*np.pi); j = keiki.nm(o[-1][1], ln/256); sp = float(np.abs(np.abs(evalz(c, np.arange(0, D.NC, 1/64)) - ctr) - R).max()); say("j_stop_circle", len(o) == 1 and abs(j[0]/np.sqrt(ln) - dR) <= 2*sp + 1e-14 and sp < .1*dR and abs(ln - 2*np.pi*(R - dR)) < 1e-13, put=dR, read=j[0]/np.sqrt(ln), circle_error_of_the_spline=sp)
# 5. z と、試しの側の 2 つ
Pc = RM.space(c); S, Z = Pc["S"], Pc["Z"]; y = Z @ rng.standard_normal(Z.shape[1]); y /= np.abs(y).max(); out = np.ones(S.ndof, bool); out[H.kept(S)] = False; d = np.where(out, rng.standard_normal(S.ndof), 0.); d *= 1e-6/np.linalg.norm(d); z0, z1 = H.z(S, y), H.z(S, y + d)
say("z_injected", 0 < out.sum() < S.ndof and z0[0] <= 1e-12*z0[1] and rel(z1[0], 1e-6) < 1e-6 and same(H.hat(S, y), H.hat(S, y + d)), outer=int(out.sum()), ndof=S.ndof, put=1e-6, read=z1[0], read_without=z0)
Q = np.where(out[:, None], rng.standard_normal(Z.shape), 0.); Q *= 1e-7*np.linalg.norm(Z)/np.linalg.norm(Q); C = T3.R.rows_for_kernel(S.C, D.NC); t0, t1 = H.trial(S, Z), H.trial(S, Z + Q); cq = np.linalg.norm(C @ Q)/np.linalg.norm(C)/np.linalg.norm(Z); say("trial_injected", rel(t1["E"][0], 1e-7) < 1e-5 and rel(t1["C"][0], cq) < 1e-5 and max(*t0["E"], *t0["C"]) < 1e-12, put=[1e-7, float(cq)], read=t1, read_without=t0)
k1 = 5; Vr = Z[H.kept(S)]; i1 = int(np.argmax(np.where(out, np.abs(C).max(0), 0.))); dE = (np.abs(S.E) @ np.abs(Vr))[i1, k1]; V1 = Z.copy(); V1[i1, k1] += 1e-3*dE; b = C[:, i1]*1e-3*dE; ec = float((np.abs(b)/(np.abs(C) @ np.abs(V1[:, k1]))).max()); t1 = H.trial(S, V1); say("trial_one_entry", rel(t1["E"][1], 1e-3) < 1e-9 and rel(t1["C"][1], ec) < 1e-5 and ec > 1e-8, put=[1e-3, ec], read=t1)
# 6. 点の残差：一様な場で、X に決まった外れ d を足す／外の節点の 1 つに入れた係数の分が、走りの場と ŷ の差に出る（別の式：密な基底 evalv）
x, yy, w = S.pts["H"]; nH = S.off["H"] + len(S.nodes["H"]); u = np.zeros(S.ndof); u[nH:] = [.3, -.2]; tau = T3.TAU; X, Zz = T3.flow(S, "H", u, x, yy, tau)[:2]; k0 = len(keiki.CAP["flow"]); d2 = 1e-6*(np.cos(7*x) + 1j*np.sin(5*yy)); r0 = keiki.residual(S, "H", u, x, yy, tau, X, Zz); r1 = keiki.residual(S, "H", u, x, yy, tau, X + d2.real, Zz + d2.imag); say("point_residual_injected", np.abs(r1 - d2).max() <= 1e-15 and np.abs(r0).max() <= 1e-15 and len(keiki.CAP["flow"]) == k0, put=keiki.nm(d2, w), read=keiki.nm(r1, w), read_without=keiki.nm(r0, w))
mid = (x + X)/2, (yy + Zz)/2; uu, vv, cols = S.evalv("H", *mid); sup = np.array([out[q] and np.abs(np.where(cols == q, uu, 0.)).max() > 1e-3 for q in range(S.ndof)]); q = int(np.nonzero(sup)[0][0]); y2 = u.copy(); y2[q] += 1e-3; add = -tau*((uu*y2[cols]).sum(1) - (uu*u[cols]).sum(1) + 1j*((vv*y2[cols]).sum(1) - (vv*u[cols]).sum(1))); pad = S._pad; rr, rh = keiki.residual(S, "H", y2, x, yy, tau, X, Zz), keiki.residual(S, "H", H.hat(S, y2), x, yy, tau, X, Zz)
say("point_residual_two_fields", np.abs(rr - r0 - add).max() <= 1e-15 and np.abs(rh).max() <= 1e-15 and np.abs(add).max() > 1e-9 and S._pad is pad, expected=keiki.nm(add, w), run=keiki.nm(rr, w), hat=keiki.nm(rh, w), pad_kept=S._pad is pad)
# 7. ϖ：曲線の式に決まった平行移動 s0 を入れる。円の上の 2 つのノルムは手で出る（円からの外れの分だけ緩い線）
s0 = 1e-7*(.6 + .8j); mv = tau/2*(Pc["Kst"] @ y); m = keiki.varpi(dict(c=c, Kst=Pc["Kst"]), y, T3.cfrom(T3.cvec(c) + mv), tau); m1 = keiki.varpi(dict(c=T3.cfrom(T3.cvec(c) - mv) - s0, Kst=Pc["Kst"]), y, c, tau); n0 = 1e-7*np.sqrt(np.pi*R); ex = [np.sqrt(D.SGM)*n0/R + n0, n0*np.sqrt(1 + 1/R**2)]
say("varpi_injected", all(rel(p, v_) < .02 for p, v_ in zip(m1, ex)) and max(m) < 1e-13, put=ex, read=m1, read_without=m)
# 9. near の集計：0 件は null、NaN は NaN のまま
n0, n1, n2 = keiki.near_sum([]), keiki.near_sum([(True, 5, 1e-16), (False, 8, float("nan")), (True, 3, 2e-16)]), keiki.near_sum([(True, 5, 1e-16), (False, 8, 3e-15)]); say("near_sum", n0 == dict(calls=0, it_max=None, missed=None, last_max=None) and np.isnan(n1["last_max"]) and n1["missed"] == 1 and n2 == dict(calls=2, it_max=8, missed=1, last_max=3e-15), none=n0, good=n2)
# 8. 計器を 2 度載せない／別の版に載せない
try: keiki.install("unused"); say("second_install_refused", False)
except RuntimeError: say("second_install_refused", True)
O["failed"] = BAD; O["peak_GB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20; print(json.dumps(O, indent=1, default=float)); sys.exit(int(bool(BAD)))
