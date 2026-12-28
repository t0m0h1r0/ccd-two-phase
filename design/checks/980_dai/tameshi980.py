"""小さい試し（格子 16 以下。答えの分かる例と、外れる例）。go980.sh OUT/名 tameshi [--shiki|--zurashi] --kazu FILE：台本の 1 歩を使う。python tameshi980.py --te：手の数だけ、--nami：直した波の答えの分かる例（どちらも 1 歩を流さない）。
出すのは ok/BAD と、丸めの大きさの差だけ。"""
import sys, os, json, math, shutil, numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); N_, BAD = [0], []; KAZU = HERE + "/tameshi_kazu.json"
def row(what, ok, show=""): N_[0] += 1; ok = bool(ok); BAD.append(what) if not ok else None; print(f"{'ok ' if ok else 'BAD'} {N_[0]:2d} {what}  {show}", flush=True)
def shiki():
    """d_n の手の式。解いた後の ym・y1 を、拘束の中でわざとずらす：残りの仕事が丸めよりずっと大きくなり、両辺が合う事が試しになる"""
    import run980 as Q, kn980 as KN, kumu980 as KU, stop; Q.KAZU = KAZU; Q.prepare(os.path.basename(sys.argv[1])); D, T3, G = Q.D, Q.T3, Q.G; np.seterr(divide="ignore", invalid="ignore"); size = [0., 0.]; rng = np.random.default_rng(5)
    def nudge(i, Z, y):      # y そのものに沿う分と、でたらめな分を、質量のノルムで同じ大きさに（でたらめな分だけだと、y との内積がほとんど消える）
        S = Q.T.SP[id(Z)]["S"]; h = np.where(np.arange(S.ndof) >= S.off["H"], T3.rho["H"], T3.rho["L"]); n = lambda v: math.sqrt(v @ (h*(S.M @ v))); v = Z @ rng.standard_normal(Z.shape[1]); return size[i]*(y + n(y)/n(v)*v)
    KN.nudge = nudge; stop.note = lambda k, v, ok=True: stop.LOG.setdefault(k, []).append(float(v))      # ずらすと停止の線に届かないので、試しの中だけ止めない
    KN.install(Q.U, extra=[(", 3); lam, c1 = RM.area_newton(", ", 3); ym = ym + KN.nudge(0, Zm, ym); lam, c1 = RM.area_newton("), ("np.zeros(S1.ndof), 5)\n    h0 =", "np.zeros(S1.ndof), 5); y1 = y1 + KN.nudge(1, Z1, y1)\n    h0 =")]); P, y = Q.first()
    e0 = Q.KN.energy(P, y)
    for s0, s1 in ((0., 0.), (1e-3, 0.), (0., 1e-3), (1e-3, 1e-3)):
        size[:] = s0, s1; stop.LOG.clear(); D.RESID.clear(); D.ZEX.update(z=Q.z0, t=0.); D.STAGE.update(t=Q.TAU/2, z=Q.z0, save=""); P1, y1, a = T3.step(P, y, Q.A0, 0.); k = a["kn"]; r = [dict(E=0., kin_U=0.), dict(a, E=0., kin_U=0.)]
        for U in (False, True) if Q.U.any() else (False,):
            q = KU.narabi(r, {}, U)[0]; d, rhs = q["d"]["furui"], q["shiki"]; w = max(2*abs(k["work_s"]), abs(k["work_e"])); tol = 40*2.**-53*(k["before_U"] + k["after_U"] + .1*k["L0"] + sum(abs(k[q]) for q in ("work_s", "work_e", "sum_s_U", "sum_e_U")) if U else max(a["E_step"]["before"], a["E_step"]["after"], .1*k["L0"])); nm = f"ずらし {s0:g}・{s1:g}{' U を引いた形' if U else ''}"; row(nm + "：d_n = -2 ym.r_s - y1.r_e - ...", abs(d - rhs) <= tol, f"差 {abs(d - rhs):.1e}（許し {tol:.1e}）")
            if a["work"]: row("  外れる例：力の仕事 P を落とすと合わない", abs(d + a["work"] - rhs) > 10*tol, f"{abs(a['work']):.1e}")
            if s0 or s1:
                row("  残りの仕事が許しの 100 倍より大きい（試しになっている）", w > 100*tol, f"{w:.1e}"); x = rhs + (k["work_s_U"] if U else k["work_s"]) if s0 else rhs + (k["work_e_U"] if U else k["work_e"])
                row("  外れる例：係数の 2 を落とす、または終わりの分を落とすと合わない", abs(d - x) > 10*tol, f"{abs(d - x):.1e}")
        row("  記録の E_before・E_after と同じ", abs(k["before"] - a["E_step"]["before"]) <= 1e-15*k["before"] + 1e-300 and abs(k["after"] - a["E_step"]["after"]) <= 1e-15*k["after"]); row("  sg(L1 - L0) が dsurf と同じ", abs(k["sg"]*(k["L1"] - k["L0"]) - a["dsurf"]) < 1e-16); s0 == s1 == 0 and row("  終わりの欄の作り（energy）が、次の歩の E_before と同じ", abs(e0[0] - k["before"]) <= 1e-14*max(k["before"], 1e-300) and (not Q.U.any() or abs(e0[1] - k["before_U"]) <= 1e-14*k["before"]))
def zurashi():
    """セルのちょうどの整数だけずらした状態の 1 歩が同じ事。箱の端をまたぐと、そのままでは流せない事"""
    import run980 as Q, stop; Q.KAZU = KAZU; Q.prepare(os.path.basename(sys.argv[1])); D, T3 = Q.D, Q.T3; np.seterr(divide="ignore", invalid="ignore"); P, y = Q.first()
    def go(P, y, k): stop.LOG.clear(); D.RESID.clear(); z = Q.z0 - complex(*k)/Q.N; D.ZEX.update(z=z, t=0.); D.STAGE.update(t=Q.TAU/2, z=z, save=""); return T3.step(P, y, Q.A0, 0.)
    P1, y1, a = go(P, y, (0, 0)); k = (-2, 1); q = Q.shift(P, y, k); row("ずらした先の節点の組が同じ", q is not None); P2, y2, b = go(*q, k); row("(-2, 1) セルずらした 1 歩：曲線が同じ", np.abs(P2["c"] + complex(*k)/Q.N - P1["c"]).max() < 1e-13, f"{np.abs(P2['c'] + complex(*k)/Q.N - P1['c']).max():.1e}"); back = Q.shift(P2, y2, (2, -1))
    S = P1["S"]; v = lambda P, y: np.concatenate(T3.vel(P["S"], "H", y, *S.pts["H"][:2])[:2] + T3.vel(P["S"], "L", y, *S.pts["L"][:2])[:2]); d = np.abs(v(P1, y1) - v(*back)).max(); row("  速さが同じ", d < 1e-11, f"{d:.1e}"); row("  E が同じ", abs(a["E_step"]["after"]/b["E_step"]["after"] - 1) < 1e-12)
    try: P3, y3, c = go(*Q.shift(P, y, (-Q.N//4 - 1, 0)), (-Q.N//4 - 1, 0)); bad = not abs(P3["S"].pts["L"][2].sum()/Q.A0 - 1) < 1e-9 or not np.abs(P3["c"] - (Q.N//4 + 1)/Q.N - P1["c"]).max() < 1e-13; how = "1 歩が違う"
    except Exception as e: bad, how = True, type(e).__name__
    row("外れる例：箱の端をまたぐ形は、そのままでは同じにならない（home が要る訳）", bad, how); c1, y9, cells = Q.home(*Q.shift(P, y, (-3, 0)), np.zeros(2, int)); row("home が真ん中へ戻す", tuple(cells) == (3, 0) and np.abs(c1["c"] - P["c"]).max() < 1e-15)
def te():
    import kumu980 as KU, mondai980 as MO, kotei980 as KO, start145 as ST; kz = KO.Kazu(KAZU); PL = kz["P.PL"]; R = kz["P.R"]
    kn = lambda b, a: dict(before=b, after=a, L0=2., L1=1.5, sg=.1, mu=3., dA=.01, drop=.002, work_s=.03, work_e=-.004, abs_work_s=.05, abs_work_e=.006, abs_visc=.7, abs_force=.2, n_pts=10, n_curve=5, ndof=[7, 8])
    r = [dict(k=0, E=1.01), dict(k=1, E=.93, E_step=dict(before=1., after=.9, visc=.05), dsurf=-.05, work=.02, kn=kn(1., .9)), dict(k=2, E=.88, E_step=dict(before=.92, after=.85, visc=.04), dsurf=-.01, work=0., kn=kn(.92, .85))]; o = KU.narabi(r, dict(E_next=[.87, 0.])); f = lambda a, b: abs(a - b) < 1e-15
    row("手の数：古い点の d・s・r", f(o[0]["d"]["furui"], .9 - 1. - .05 - .02 + .05) and f(o[0]["s"]["furui"], .02) and f(o[0]["r"]["furui"], -.12 + .02) and f(o[1]["s"]["furui"], .02)); row("手の数：自分の点の d・s・r", f(o[0]["d"]["jibun"], -.13) and f(o[0]["s"]["jibun"], .03) and f(o[1]["d"]["jibun"], -.05) and f(o[0]["sa"], -.01)); row("手の数：手の式の右辺", f(o[0]["shiki"], -.06 + .004 - .002 + .003))
    K = KU.K(r[1], .1); row("手の数：K_n の候補", len(K) == 3*4*2*2*2 and f(K["kou", "kou", "u", "wa", "nashi"], .064 + 2.32*6*2.**-53) and f(K["kou", "kou", "u", "wa", "tasu"] - K["kou", "kou", "u", "wa", "nashi"], .003) and f(K["gyouretsu", "ten", "eps", "youso", "nashi"], .106 + (1.9 + .35 + .9)*10*2.**-52)); row("外れる例：r = d + s を片方ずつ混ぜると合わない", not f(o[0]["d"]["furui"] + o[0]["s"]["jibun"], o[0]["r"]["furui"]))
    g = (np.arange(400) + .5)/400 - .5; X, Y = np.meshgrid(g, g, indexing="ij"); h = 1e-5
    for nm, F in (("PS", lambda x, y: MO.ps(x, y, **kz["P.PS"])), ("PL 軽い滴", lambda x, y: MO.pl(x, y, -1, R, **PL)), ("PL 重い滴", lambda x, y: MO.pl(x, y, 1, R, **PL))): u, v = F(X, Y); dv = (F(X + h, Y)[0] - F(X - h, Y)[0] + F(X, Y + h)[1] - F(X, Y - h)[1])/(2*h); row(f"擾乱 {nm}：発散 0、最大の速さが約 1", np.abs(dv).max() < 1e-4 and .9 < np.hypot(u, v).max() < 1.6, f"{np.abs(dv).max():.0e} {np.hypot(u, v).max():.3f}")
    t = np.linspace(0, 6.28, 50); row("擾乱 PL：界面で 0", max(np.abs(MO.pl(R*np.cos(t), R*np.sin(t), s, R, **PL)).max() for s in (-1, 1)) == 0)
    e = lambda t: .3*np.cos(t) + .2j*np.sin(t); z = MO.koutouka(e, 24); f = lambda n: np.abs(np.diff(np.r_[e(np.linspace(0, 2*np.pi, n + 1))])).sum(); q = np.unwrap(np.angle(z.real/.3 + 1j*z.imag/.2)); q = np.r_[q, q[0] + 2*np.pi]; a = np.array([np.abs(np.diff(e(np.linspace(q[i], q[i + 1], 20001)))).sum() for i in range(24)]); row("弧長で等間隔の点（楕円）", np.abs(a/a.mean() - 1).max() < 1e-8 and abs(z[0] - .3) < 1e-13, f"{np.abs(a/a.mean() - 1).max():.0e}")
    from curve import area_quad; o = {k: MO.make(k, kz, __import__("r3g")) for k in ("MA_l_16_2", "MA_h_16_1")}; row("ゆがめた滴の面積が pi R^2（曲線の誤差まで）", all(abs(area_quad(v.c)/np.pi/v.R**2 - 1) < 1e-3 for v in o.values()), " ".join(f"{area_quad(v.c)/np.pi/v.R**2 - 1:.0e}" for v in o.values()))
    B = kz.bussei("MC_h_16_1"); row("中が重い滴・粘性比 100 の物性の向き", abs(B["rL"]/B["rH"]/1000 - 1) < 1e-12 and abs(B["muL"]/B["muH"]/100 - 1) < 1e-12 and B["ten"] == 256); row("段の本数：18・29、名は重ならない", (len(set(KO.DAN[1])), len(set(KO.DAN[2]))) == (18, 29) == (len(KO.DAN[1]), len(KO.DAN[2]))); h = {n: Q["M"] for n in ("MA_l_24_1", "MA_l_36_1", "W_l_24_1", "W_l_36_1", "W_l_48_1", "W_l_48_1_60") for Q in [kz.bussei(n)]}; row("歩の数", list(h.values()) == [320, 720, 120, 270, 480, 60], str(list(h.values())))
    def no(k, n):
        try: k.ready(n); return False
        except SystemExit as e: return str(e)
    k0 = KO.Kazu(); row("外れる例：空の数が在る組は止まる", "空" in str(no(k0, "MA_l_16_1"))); row("外れる例：試しの数は格子 24 で使えない", "16 以下" in str(no(kz, "S0_l_24_1"))); row("外れる例：固定の表が無い間は、数がそろっていても格子 24 は止まる", "hyou" in str(no(k0, "S0_l_24_1")) and not k0.karappo("S0_l_24_1")); k0.d["hyou", ] = "x"; row("  表が入れば通る", no(k0, "S0_l_24_1") is False)
def nami():
    """直した波の、答えの分かる例"""
    import nami980 as NA, kotei980 as KO, start145 as ST; from curve import area_quad; kz = KO.Kazu(KAZU); mk = lambda e: NA.Nami(16, kz["W.R"], e, 1e-3, 1., .01, .1, kz["W.chi_nai"], kz["W.chi_soto"], kz["W.chi_kai"], (.5, .5)); w = mk(.02); r = np.random.default_rng(2); t = .11; X = lambda f: float(np.abs(np.asarray(f)).max())
    p = 2*np.pi*r.random(300); z = (w.R + w.band*(1.9*r.random(300) - .95))*np.exp(1j*p); row("帯の速い表が、元の式と同じ", max(X(w.fast(q, z) - w.direct(q, z))/X(w.direct(q, z)) for q in "LH") < 1e-11, " ".join(f"{X(w.fast(q, z) - w.direct(q, z))/X(w.direct(q, z)):.0e}" for q in "LH")); q1 = w.mode("H", np.r_[z, .5 + .3j, .4j]); row("  覚えた点を 2 度目に引いても同じ", (q1 == w.mode("H", np.r_[z, .5 + .3j, .4j])).all() and X(q1[:, -2:] - w.direct("H", np.array([.5 + .3j, .4j]))) == 0)
    P = {"L": (.02 + .24*r.random(400))*np.exp(1j*p[0]*np.arange(400)), "H": (.262 + .22*r.random(400))*np.exp(1j*p[1]*np.arange(400))}
    for q, z in P.items():
        x, y = .5 + z.real, .5 + z.imag; F, f = w.full(q, x, y, t); e = []; row(f"相 {q}：発散 0", X(F[3] + F[6])/X(F[3:]) < 1e-11, f"{X(F[3] + F[6])/X(F[3:]):.0e}")
        for h in (2e-3, 1e-3):
            g = lambda a, b, c=0.: w.full(q, x + a*h, y + b*h, t + c)[0][:3]; d = lambda u: (8*(u(1) - u(-1)) - (u(2) - u(-2)))/(12*h); gx, gy = d(lambda s: g(s, 0)), d(lambda s: g(0, s)); lap = sum(16*(g(a, b) + g(-a, -b)) - (g(2*a, 2*b) + g(-2*a, -2*b)) - 30*F[:3] for a, b in ((1, 0), (0, 1)))/(12*h*h); k = 1e-3; ut = (8*(g(0, 0, k) - g(0, 0, -k)) - (g(0, 0, 2*k) - g(0, 0, -2*k)))/(12*k); b = [w.rho[q]*(ut[i] + F[1]*gx[i] + F[2]*gy[i]) + (gx[0], gy[0])[i - 1] - w.mu*lap[i] for i in (1, 2)]; e.append((max(X(gx[1] - F[3]), X(gy[1] - F[4]), X(gx[2] - F[5]), X(gy[2] - F[6]))/X(F[3:]), X(np.array(b) - f)/X(f)))
        row(f"相 {q}：速度の勾配と、運動の式の残りが体積力（差分は 4 次で落ちる）", e[1][0] < 1e-4 and e[1][1] < 1e-2 and all(a/b > 8 for a, b in zip(*e)), " ".join(f"{a:.1e}" for v in e for a in v))
    s = 2*np.pi*(np.arange(500) + .3)/500; c = w.rho_(s, t); h = 1e-4; dr = (w.rho_(s + h, t) - w.rho_(s - h, t))/(2*h); rt = (w.rho_(s, t + h) - w.rho_(s, t - h))/(2*h); x, y = .5 + c*np.cos(s), .5 + c*np.sin(s); uL, uH = (w.velocity(q, x, y, t) for q in "LH"); un = (uL[0]*np.cos(s) + uL[1]*np.sin(s))*c - (uL[1]*np.cos(s) - uL[0]*np.sin(s))*dr; row("界面：速度が両相で同じ", X(uL - uH)/X(uL) < 1e-10, f"{X(uL - uH)/X(uL):.0e}"); row("界面：流れに乗って動く", X(un - c*rt)/X(un) < 1e-6, f"{X(un - c*rt)/X(un):.0e}"); a, b = ((w.a(t)*w.fast(q, x - .5 + 1j*(y - .5)))[1:3].real for q in "LH"); row("  外れる例：直しの分を入れないと、速度がそろわない", X(a - b)/X(a) > 1e-4, f"{X(a - b)/X(a):.0e}"); z = w.curve(t); row("面積が pi R^2", abs(.5*np.mean((np.conj(z - .5 - .5j)*np.fft.ifft(1j*np.fft.fftfreq(1024, 1/1024)*np.fft.fft(z))).imag)*2*np.pi/np.pi/w.R**2 - 1) < 1e-13)
    os.environ.setdefault("CASE", "tgs"); import r3o2 as D; o = []; ff = []
    for v in (w, mk(.01)): x, y, nx, ny, kp = D.exact_quad(v.curve(t)); j = v.jump(x, y, nx, ny, kp, t); ds = np.hypot(nx, ny); o.append((X((j[0]*nx + j[1]*ny)/ds**2), X((j[1]*nx - j[0]*ny)/ds**2))); ff.append([X(v.full(q, .5 + z.real, .5 + z.imag, t)[1]) for q, z in P.items()])
    row("界面の荷重：接線の分 0、法線の分は振幅の 2 乗", o[0][1]/o[0][0] < 1e-8 and 3.6 < o[0][0]/o[1][0] < 4.4, f"接線/法線 {o[0][1]/o[0][0]:.0e} 比 {o[0][0]/o[1][0]:.2f}"); row("体積力は振幅の 2 乗", all(3.5 < a/b < 4.5 for a, b in zip(*ff)), " ".join(f"{a/b:.2f}" for a, b in zip(*ff)))
    T = np.arange(1, 16)/40; d = X([w.answer(q) - ST.amp(q) for q in T]); row("a_答 と線形の a(t) の差は 0 でなく、eps^2 の桁", 1e-6 < d < 5e-4, f"{d:.1e}"); z = NA.Step9(9); x = np.linspace(.05, .95, 50); h = 1e-4; row("つなぎの関数の微分", all(X((z(x + h)[i] - z(x - h)[i])/(2*h) - z(x)[i + 1])/X(z(x)[i + 1]) < 1e-5 for i in range(3)) and z(np.array([0., 1.]))[0].tolist() == [0., 1.])
def hazure(a, b):
    """足しの有り・無しの組（流した物）で：同じ、1 ビット替えると外れ、記録を替えると外れ、足しの有り同士は外れ"""
    import dougu980 as DG, glob; row("足しの有りと無しで、状態と記録がビットで同じ", not DG.hazure(a, b), "・".join(DG.hazure(a, b)[:5])); t = a + "_hazure"; shutil.rmtree(t, ignore_errors=True); shutil.copytree(a, t); f = sorted(glob.glob(t + "/s_*.npz"))[-1]; q = dict(np.load(f)); j = int(np.abs(q["y1"]).argmax()); q["y1"][j] = np.nextafter(q["y1"][j], 9); np.savez(f, **q); o = DG.hazure(t, b); row("外れる例：状態の 1 つを 1 ビット替えると外れ", o == [os.path.basename(f)], str(o)); shutil.rmtree(t); shutil.copytree(a, t)
    L = open(t + "/log").read().splitlines(); i = max(j for j, l in enumerate(L) if '"rec"' in l); q = json.loads(L[i]); q["rec"]["q_mid"] = float(np.nextafter(q["rec"]["q_mid"], 9)); L[i] = json.dumps(q); open(t + "/log", "w").write("\n".join(L) + "\n"); o = DG.hazure(t, b); row("外れる例：記録の 1 つを替えると外れ", len(o) == 1 and "q_mid" in o[0], str(o)); shutil.rmtree(t); row("外れる例：足しの有り同士は、照らしと認めない", len(DG.hazure(a, a)) >= 2); import kumu980 as KU; h, r, e = KU.load(a); o = KU.narabi(r, e)
    import io, contextlib; f = io.StringIO()
    with contextlib.redirect_stdout(f): DG.main(a, b, True, {False: None, True: None})
    f1 = [io.StringIO(), io.StringIO()];
    for g, sh in zip(f1, ({False: ["hiki", "kou", "u", "wa", "tasu"], True: ["kou", "kou", "u", "wa", "tasu"]}, {False: ["hiki", "kou", "u", "wa", "tasu"], True: ["gyouretsu", "ten", "eps", "wa", "nashi"]})):
        with contextlib.redirect_stdout(g): DG.main(a, b, True, sh)
    row("固定の表の式を 1 つ入れると 1 行だけを出し、流れの在る組だけ内か外を書く", all(len([l for l in g.getvalue().splitlines() if l.startswith("  ")]) == 1 + any(h["U"]) and ("内" in g.getvalue() or "外（" in g.getvalue()) == any(h["U"]) for g in f1))
    n = [l for l in f.getvalue().splitlines() if l.startswith("  ")]; row("--kn が候補の全部を出す（値はここに出さない）", len(n) == 96 + (32 if any(h["U"]) else 0), f"{len(n)} 行"); row("流れに乗った滴を、途中で箱の真ん中へ戻した歩が在る", not any(h["U"]) or (r[1]["cells"] == [0, 0] and r[-1]["cells"] != [0, 0]), str(r[-1]["cells"]))
    row("log から組み立てた d_n が、手の式の右辺と丸めで合う", all(abs(x["d"]["furui"] - x["shiki"]) < 40*2.**-53*max(z["E"] for z in r + [dict(E=.2)]) for x in o), " ".join(f"{abs(x['d']['furui'] - x['shiki']):.0e}" for x in o))
    if any(h["U"]): o = KU.narabi(r, e, True); row("  U を引いた形でも合う", all(abs(x["d"]["furui"] - x["shiki"]) < 40*2.**-53*max(z["E"] for z in r) for x in o), " ".join(f"{abs(x['d']['furui'] - x['shiki']):.0e}" for x in o))
def saikai(a, b):
    """途中で止めて続けた走り（a）の状態が、続けて流した物（b）の同じ歩とビットで同じ"""
    import glob; f = sorted(os.path.basename(p) for p in glob.glob(a + "/s*_*.npz")); row("途中から続けても、状態はビットで同じ", len(f) == 7 and all(np.load(f"{a}/{n}")[k].tobytes() == np.load(f"{b}/{n}")[k].tobytes() for n in f for k in np.load(f"{a}/{n}").files), f"{len(f)} 枚")
if __name__ == "__main__":
    a = sys.argv[1:]; te() if "--te" in a else nami() if "--nami" in a else hazure(*[x for x in a if x != "--hazure"]) if "--hazure" in a else saikai(*[x for x in a if x != "--saikai"]) if "--saikai" in a else zurashi() if "--zurashi" in a else shiki(); print(f"{N_[0]} rows, {len(BAD)} bad" + (": " + "; ".join(BAD) if BAD else "")); sys.exit(bool(BAD))
