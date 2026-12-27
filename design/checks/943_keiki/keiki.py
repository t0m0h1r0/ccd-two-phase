"""#943 の計器：走り（ts.py＋fastA＋stop.py）に重ねて、残差の項を 1 歩ごとに keiki.jsonl へ書く。方式の台本は替えない。
作り：走りが呼ぶ関数を「そのまま 1 度通す」包みで、引数と返り値を控える（T3.flow・G.points・theta.fit・theta.offset・T3.step）。残差の読みは 1 歩が返った後に、包まれていない評価（T3.vel・evalz）だけでする。
走りの道に入る写しは theta.one と Curve.near（utsushi.py）。install の時に、使っている関数の字と写しの字を照らし、足した行のほかに差が在れば流さない。
場：run＝走りの係数 y0・ym・y1、hat＝作り直した係数 ŷ = E y_r。Θ の中の量（theta_pts・theta_curve・eps・j_stop）は場に依らない。
欄（組 [n, m] は、n＝ノルム、m＝最大の絶対値）：
  half full gamma    {run|hat: {L|H: [n, m]}}  返した点の残差 X − x − τ u((x+X)/2)（half は τ/2）。点は Σ w|r|²、標本は |Γ|/M Σ|r|²
  theta_pts          {相: [[n, m], ...]}  重ね直しの回ごと。歩の点の、返した点でもう 1 度評価した残差
  theta_curve        同じ物を像の曲線の標本で（ω′）
  eps, eps_last      隙間の測りの、抜けた値での Newton 1 回分 de（k = 0…K−1 と、最後の k = K）
  j_stop             最後に測った隙間 e の [2 乗平均の形のノルム, 最大]
  it                 反復の [届いたか, 回数, 最後の変化]：one_pts・one_curve・offset は回ごと。near は {calls, it_max, missed, last_max}（読みのための呼び出しは数えない。0 件なら null）
  trial              {mid|end: {E: ‖Z−E Z_r‖ の, C: ‖C Z‖ の [ノルムの相対値, 成分ごとの相対値の最大]}}（hat.trial）
  z_mid z_end (z_0)  [外の節点の (Σ|z|²)^{1/2}, ŷ の同じノルム]
  varpi              {run|hat: [s のノルム, σ·t のノルム]}  σ = c̃ − c₀ − (τ/2)K*₀y₀。右辺は long double（K*₀ 自体の丸めは入らない）
  ndof (ndof_0)      [中の空間, 終わりの空間] の自由度の数（ym・y1 の長さ。mon.py が状態のファイルと合わせる）。ndof_0 は歩 1 だけ、始めの空間
  len                {相: |Γ|}（Θ の後の像の曲線の長さ。標本のノルムの全部に使った）
値の合否は、ここでは決めない。"""
import hashlib, inspect, json, os, sys, time, numpy as np
import terashi, utsushi, hat as H, theta, r3t as T
from curve import evalz
T3, RM, G, D = T.T3, T.RM, T.G, T.D; CAP = dict(flow=[], pts=None, fit=[], off=False); IN = {}; OUT = dict(dir=None, f=None, k=0)
class Yomi:
    """写しの中の読みの受け口。quiet の間（読みのための速度の評価）の near は数えない"""
    quiet = False
    def one(s, G_, x, X, r, it, ch, ok): CAP["fit"][-1]["curve" if x is G_.z else "pts"].append((r, (ok, it, ch)))
    def offset(s, G_, e, de, it, ch, ok): CAP["fit"][-1]["off"].append((G_, e, de, (ok, it, ch)))
    def near(s, it, ch, ok):
        if not s.quiet: CAP["fit"][-1]["near"].append((ok, it, ch))
def flow(*a, **k): o = IN["flow"](*a, **k); CAP["flow"].append((a, o)); return o
def points(*a, **k): o = IN["points"](*a, **k); CAP["pts"] = o; return o
def fit(*a, **k): CAP["fit"].append(dict(pts=[], curve=[], off=[], near=[])); return IN["fit"](*a, **k)
def offset(G_, c):
    e = IN["offset"](G_, c)
    if not np.array_equal(e, utsushi.offset(G_, c)): raise RuntimeError("keiki: the copy of offset does not repeat the value of the run")
    return e
def step(P0, y0, A0, tn):
    CAP.update(flow=[], pts=None, fit=[]); o = IN["step"](P0, y0, A0, tn); t = time.time(); r = read(P0, y0, o[0], o[1], tn); OUT["k"] += 1; r = dict(k=OUT["k"], **r, secs=time.time() - t)
    if OUT["f"] is None: OUT["f"] = open(os.path.join(OUT["dir"], "keiki.jsonl"), "x"); print(json.dumps(dict(head=head())), file=OUT["f"], flush=True)
    print(json.dumps(r), file=OUT["f"], flush=True); CAP.update(flow=[], pts=None, fit=[]); return o
def near_sum(q):
    """near の集計。0 件は None（「抜け 0」と読めない）。最後の変化の NaN は NaN のまま残る（np.max）"""
    return dict(calls=len(q), it_max=max(i for _, i, _ in q), missed=sum(not k for k, _, _ in q), last_max=float(np.max([c for _, _, c in q]))) if q else dict(calls=0, it_max=None, missed=None, last_max=None)
nm = lambda r, w: [float(np.sqrt(np.sum(w*np.abs(r)**2))), float(np.abs(r).max())]
def residual(S, ph, y, x, z, tau, X, Z):
    pad = S.__dict__.get("_pad"); u, v, _ = T3.vel(S, ph, y, (x + X)/2, (z + Z)/2)
    if pad is not None: S._pad = pad      # 速度の控えを、読む前の物に戻す
    return (X - x - tau*u) + 1j*(Z - z - tau*v)
def curve_norms(d, c):
    """曲線の差 d（係数）の、曲線 c の上の 2 つのノルム。式は ts_gate.py の s・st と同じ"""
    s = np.arange(0, len(c), 1/16); sg, dg, zp, zpp = evalz(d, s), evalz(d, s, 1), evalz(c, s, 1), evalz(c, s, 2); L = np.abs(zp); t = zp/L; n = -1j*t; w = L/16; tp = zpp/L - zp*(np.conj(zp)*zpp).real/L**3; f = lambda q: float(np.sqrt(w @ q**2))
    dn = (np.conj(n)*dg + np.conj(-1j*tp)*sg).real/L; dt = (np.conj(t)*dg + np.conj(tp)*sg).real/L; return [float(np.sqrt(D.SGM)*f(dn) + f((np.conj(n)*sg).real)), float(np.hypot(f(dt), f((np.conj(t)*sg).real)))]
def varpi(P0, y, cm, tau):
    ld = np.longdouble; q = T3.cvec(cm).astype(ld) - T3.cvec(P0["c"]).astype(ld) - ld(tau)/2*(P0["Kst"].astype(ld) @ y.astype(ld)); return curve_norms(T3.cfrom(q.astype(float)), np.asarray(cm))
def read(P0, y0, P1, y1, tn):
    tau, fl, pts, ph = T3.TAU, CAP["flow"], CAP["pts"], list(CAP["pts"]); S0 = P0["S"]; need = lambda ok, what: None if ok else (_ for _ in ()).throw(RuntimeError("keiki: the calls of the step are not in the expected order: " + what))
    need(len(ph) == 2 and len(fl) >= 8 and len(CAP["fit"]) == 2, "numbers"); Sm, ym = fl[2][0][0], fl[2][0][2]; o = dict(t=tn + tau); hf, fu, ga = {}, {}, {}
    for j, p in enumerate(ph):
        hf[p], fu[p], ga[p] = fl[j], fl[2 + 3*j], fl[3 + 3*j]; a, b, c = hf[p][0], fu[p][0], ga[p][0]; need(a[0] is S0 and a[1] == p and a[2] is y0 and a[3] is pts[p][0] and a[5] == tau/2, "half"); need(b[0] is Sm and b[1] == p and b[2] is ym and b[3] is pts[p][0] and b[5] == tau, "full"); need(c[0] is Sm and c[1] == p and c[2] is ym and len(c[3]) == T3.NTH and c[5] == tau, "samples")
        F = CAP["fit"][j]; need(len(F["off"]) == len(F["pts"]) + 1 == len(F["curve"]) + 1, "Theta")
    Pm = next(P for P in T.SP.values() if P["S"] is Sm); need(P1["S"] is not Sm, "spaces"); h0, hm = H.hat(S0, y0), H.hat(Sm, ym); M = T3.NTH; ln = {p: float(np.abs(CAP["fit"][j]["off"][-1][0].d1).mean()*2*np.pi) for j, p in enumerate(ph)}
    def res(c, w, h): (S, p, y, x, z, t), (X, Z) = c[0], c[1][:2]; return {"run": nm(residual(S, p, y, x, z, t, X, Z), w), "hat": nm(residual(S, p, h, x, z, t, X, Z), w)}
    two = lambda C, w, h: (lambda q: {f: {p: q[p][f] for p in ph} for f in ("run", "hat")})({p: res(C[p], w[p], h) for p in ph}); W, V = {p: pts[p][2] for p in ph}, {p: ln[p]/M for p in ph}
    o.update(half=two(hf, W, h0), full=two(fu, W, hm), gamma=two(ga, V, hm)); fits = dict(zip(ph, CAP["fit"]))
    o.update(theta_pts={p: [nm(r, W[p]) for r, _ in f["pts"]] for p, f in fits.items()}, theta_curve={p: [nm(r, V[p]) for r, _ in f["curve"]] for p, f in fits.items()}, eps={p: [nm(q[2], V[p]) for q in f["off"][:-1]] for p, f in fits.items()}, eps_last={p: nm(f["off"][-1][2], V[p]) for p, f in fits.items()}, j_stop={p: nm(f["off"][-1][1], V[p]) for p, f in fits.items()})
    o["it"] = {p: dict(one_pts=[i for _, i in f["pts"]], one_curve=[i for _, i in f["curve"]], offset=[q[3] for q in f["off"]], near=near_sum(f["near"])) for p, f in fits.items()}
    o["trial"] = dict(mid=H.trial(Sm, Pm["Z"]), end=H.trial(P1["S"], P1["Z"])); o.update(z_mid=H.z(Sm, ym), z_end=H.z(P1["S"], y1), varpi=dict(run=varpi(P0, y0, Pm["c"], tau), hat=varpi(P0, h0, Pm["c"], tau)), len=ln, ndof=[int(Sm.ndof), int(P1["S"].ndof)])
    if OUT["k"] == 0: o.update(z_0=H.z(S0, y0), ndof_0=int(S0.ndof))
    return o
def head():
    import fastA, stop, fastpy; m = [sys.modules[__name__], utsushi, H, terashi, theta, fastA, fastpy, T3, D, T, T3.R, RM, G, stop]; s = {os.path.basename(q.__file__): terashi.sha(q.__file__) for q in m}
    return dict(N=D.N, Nc=D.NC, NTH=T3.NTH, tau=T3.TAU, THETA=T3.THETA, CQ=stop.CQ, DEEP=stop.DEEP, limits=dict(one=[40, 1e-15], offset=[20, 1e-13], near=[8, 1e-15]), sha256=s)
def install(out):
    """out：走りの出力の場所（走りの台本が作る）。fastA → r3t → stop の後、走りの台本の前に 1 度"""
    import stop
    if IN: raise RuntimeError("keiki: installed already")
    if not (T3.step is T.step and T3.flow is stop.flow and theta.fit is T.fit and theta.offset is T.offset and T._fit is stop.fit and RM.space is T.space): raise RuntimeError("keiki: laid over another build than ts.py + fastA + stop.py")
    for n, f in (("one", theta.one), ("offset", T._offset), ("near", theta.Curve.near)):
        _, bad = terashi.check(inspect.getsource(f), inspect.getsource(getattr(utsushi, n)))
        if bad: raise RuntimeError(f"keiki: the copy of {n} differs from the function in use: {bad}")
    IN.update(flow=T3.flow, points=G.points, fit=theta.fit, offset=theta.offset, step=T3.step); utsushi.KI = Yomi(); OUT["dir"] = out
    theta.one, theta.Curve.near, theta.offset, theta.fit, T3.flow, G.points, T3.step = utsushi.one, utsushi.near, offset, fit, flow, points, step
