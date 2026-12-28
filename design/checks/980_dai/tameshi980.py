"""小さい試し（格子 16 以下。答えの分かる例と、外れる例）。go980.sh OUT/名 tameshi [--shiki|--zurashi]：台本の 1 歩を使う。python tameshi980.py --te：手の数だけ（方式を読まない）。
出すのは ok/BAD と、丸めの大きさの差だけ。"""
import sys, os, json, math, shutil, numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); N_, BAD = [0], []
def row(what, ok, show=""): N_[0] += 1; ok = bool(ok); BAD.append(what) if not ok else None; print(f"{'ok ' if ok else 'BAD'} {N_[0]:2d} {what}  {show}", flush=True)
def shiki():
    """d_n の手の式。解いた後の ym・y1 を、拘束の中でわざとずらす：残りの仕事が丸めよりずっと大きくなり、両辺が合う事が試しになる"""
    import run980 as Q, kn980 as KN, kumu980 as KU, stop; Q.prepare(os.path.basename(sys.argv[1])); D, T3, G = Q.D, Q.T3, Q.G; np.seterr(divide="ignore", invalid="ignore"); size = [0., 0.]; rng = np.random.default_rng(5)
    def nudge(i, Z, y): v = Z @ rng.standard_normal(Z.shape[1]); return size[i]*np.abs(y).max()/np.abs(v).max()*v
    KN.nudge = nudge; stop.note = lambda k, v, ok=True: stop.LOG.setdefault(k, []).append(float(v))      # ずらすと停止の線に届かないので、試しの中だけ止めない
    KN.install(Q.U, extra=[(", 3); lam, c1 = RM.area_newton(", ", 3); ym = ym + KN.nudge(0, Zm, ym); lam, c1 = RM.area_newton("), ("np.zeros(S1.ndof), 5)\n    h0 =", "np.zeros(S1.ndof), 5); y1 = y1 + KN.nudge(1, Z1, y1)\n    h0 =")]); P, y = Q.first()
    if not Q.U.any():      # 流れの無い組：止まっていては仕事が全部 0 なので、作った速さで始める。力が 0 でない時の P_n も試す
        v = P["Z"] @ rng.standard_normal(P["Z"].shape[1]); y = v*(.005/np.abs(v).max())
        T3.FORCE = lambda Pm, t: G.own_load(Pm["S"], lambda ph, x, z: (T3.rho[ph]*np.cos(2*np.pi*z), 0*x))
    e0 = Q.KN.energy(P, y)
    for s0, s1 in ((0., 0.), (1e-3, 0.), (0., 1e-3), (1e-3, 1e-3)):
        size[:] = s0, s1; stop.LOG.clear(); D.RESID.clear(); D.ZEX.update(z=Q.z0, t=0.); D.STAGE.update(t=Q.TAU/2, z=Q.z0, save=""); P1, y1, a = T3.step(P, y, Q.A0, 0.); k = a["kn"]; r = [dict(E=0., kin_U=0.), dict(a, E=0., kin_U=0.)]
        for U in (False, True) if Q.U.any() else (False,):
            q = KU.narabi(r, {}, U)[0]; d, rhs = q["d"]["furui"], q["shiki"]; w = max(2*abs(k["work_s"]), abs(k["work_e"])); tol = 40*2.**-53*(k["before_U"] + k["after_U"] + .1*k["L0"] + sum(abs(k[q]) for q in ("work_s", "work_e", "sum_s_U", "sum_e_U")) if U else max(a["E_step"]["before"], a["E_step"]["after"], .1*k["L0"])); nm = f"ずらし {s0:g}・{s1:g}{' U を引いた形' if U else ''}"; row(nm + "：d_n = -2 ym.r_s - y1.r_e - ...", abs(d - rhs) <= tol, f"差 {abs(d - rhs):.1e}（許し {tol:.1e}）")
            if s0 or s1:
                row("  残りの仕事が許しの 100 倍より大きい（試しになっている）", w > 100*tol, f"{w:.1e}"); x = rhs + (k["work_s_U"] if U else k["work_s"]) if s0 else rhs + (k["work_e_U"] if U else k["work_e"])
                row("  外れる例：係数の 2 を落とす、または終わりの分を落とすと合わない", abs(d - x) > 10*tol, f"{abs(d - x):.1e}")
        row("  記録の E_before・E_after と同じ", abs(k["before"] - a["E_step"]["before"]) <= 1e-15*k["before"] + 1e-300 and abs(k["after"] - a["E_step"]["after"]) <= 1e-15*k["after"]); row("  sg(L1 - L0) が dsurf と同じ", abs(k["sg"]*(k["L1"] - k["L0"]) - a["dsurf"]) < 1e-16); s0 == s1 == 0 and row("  終わりの欄の作り（energy）が、次の歩の E_before と同じ", abs(e0[0] - k["before"]) <= 1e-14*max(k["before"], 1e-300) and (not Q.U.any() or abs(e0[1] - k["before_U"]) <= 1e-14*k["before"]))
def zurashi():
    """セルのちょうどの整数だけずらした状態の 1 歩が同じ事。箱の端をまたぐと、そのままでは流せない事"""
    import run980 as Q, stop; Q.prepare(os.path.basename(sys.argv[1])); D, T3 = Q.D, Q.T3; np.seterr(divide="ignore", invalid="ignore"); P, y = Q.first()
    def go(P, y, k): stop.LOG.clear(); D.RESID.clear(); z = Q.z0 - complex(*k)/Q.N; D.ZEX.update(z=z, t=0.); D.STAGE.update(t=Q.TAU/2, z=z, save=""); return T3.step(P, y, Q.A0, 0.)
    P1, y1, a = go(P, y, (0, 0)); k = (-2, 1); q = Q.shift(P, y, k); row("ずらした先の節点の組が同じ", q is not None); P2, y2, b = go(*q, k); row("(-2, 1) セルずらした 1 歩：曲線が同じ", np.abs(P2["c"] + complex(*k)/Q.N - P1["c"]).max() < 1e-13, f"{np.abs(P2['c'] + complex(*k)/Q.N - P1['c']).max():.1e}"); back = Q.shift(P2, y2, (2, -1))
    S = P1["S"]; v = lambda P, y: np.concatenate(T3.vel(P["S"], "H", y, *S.pts["H"][:2])[:2] + T3.vel(P["S"], "L", y, *S.pts["L"][:2])[:2]); d = np.abs(v(P1, y1) - v(*back)).max(); row("  速さが同じ", d < 1e-11, f"{d:.1e}"); row("  E が同じ", abs(a["E_step"]["after"]/b["E_step"]["after"] - 1) < 1e-12)
    try: P3, y3, c = go(*Q.shift(P, y, (-Q.N//4 - 1, 0)), (-Q.N//4 - 1, 0)); bad = not abs(P3["S"].pts["L"][2].sum()/Q.A0 - 1) < 1e-9 or not np.abs(P3["c"] - (Q.N//4 + 1)/Q.N - P1["c"]).max() < 1e-13; how = "1 歩が違う"
    except Exception as e: bad, how = True, type(e).__name__
    row("外れる例：箱の端をまたぐ形は、そのままでは同じにならない（home が要る訳）", bad, how); c1, y9, cells = Q.home(*Q.shift(P, y, (-3, 0)), np.zeros(2, int)); row("home が真ん中へ戻す", tuple(cells) == (3, 0) and np.abs(c1["c"] - P["c"]).max() < 1e-15)
def te():
    import kumu980 as KU, start980 as ST
    kn = lambda b, a: dict(before=b, after=a, L0=2., L1=1.5, sg=.1, mu=3., dA=.01, drop=.002, work_s=.03, work_e=-.004, abs_work_s=.05, abs_work_e=.006, abs_visc=.7, abs_force=.2, n_pts=10, n_curve=5, ndof=[7, 8])
    r = [dict(k=0, E=1.01), dict(k=1, E=.93, E_step=dict(before=1., after=.9, visc=.05), dsurf=-.05, work=.02, kn=kn(1., .9)), dict(k=2, E=.88, E_step=dict(before=.92, after=.85, visc=.04), dsurf=-.01, work=0., kn=kn(.92, .85))]; o = KU.narabi(r, dict(E_next=[.87, 0.])); f = lambda a, b: abs(a - b) < 1e-15
    row("手の数：古い点の d・s・r", f(o[0]["d"]["furui"], .9 - 1. - .05 - .02 + .05) and f(o[0]["s"]["furui"], .02) and f(o[0]["r"]["furui"], -.12 + .02) and f(o[1]["s"]["furui"], .02)); row("手の数：自分の点の d・s・r", f(o[0]["d"]["jibun"], -.13) and f(o[0]["s"]["jibun"], .03) and f(o[1]["d"]["jibun"], -.05) and f(o[0]["sa"], -.01)); row("手の数：手の式の右辺", f(o[0]["shiki"], -.06 + .004 - .002 + .003))
    K = KU.K(r[1], .1); row("手の数：K_n の候補", len(K) == 3*4*2*2 and f(K["kou", "kou", "u", "wa"], .064 + 2.32*6*2.**-53) and f(K["gyouretsu", "ten", "eps", "youso"], .106 + (1.9 + .35 + .9)*10*2.**-52)); row("外れる例：r = d + s を片方ずつ混ぜると合わない", not f(o[0]["d"]["furui"] + o[0]["s"]["jibun"], o[0]["r"]["furui"]))
    g = (np.arange(400) + .5)/400 - .5; X, Y = np.meshgrid(g, g, indexing="ij"); h = 1e-5
    for nm, F in (("PS", ST.ps), ("PL 軽い滴", lambda x, y: ST.pl(x, y, -1)), ("PL 重い滴", lambda x, y: ST.pl(x, y, 1))): u, v = F(X, Y); dv = (F(X + h, Y)[0] - F(X - h, Y)[0] + F(X, Y + h)[1] - F(X, Y - h)[1])/(2*h); row(f"擾乱（案）{nm}：発散 0、最大の速さが約 1", np.abs(dv).max() < 1e-4 and .9 < np.hypot(u, v).max() < 1.6, f"{np.abs(dv).max():.0e} {np.hypot(u, v).max():.3f}")
    t = np.linspace(0, 6.28, 50); row("擾乱（案）PL：界面で 0", max(np.abs(ST.pl(ST.R*np.cos(t), ST.R*np.sin(t), s)).max() for s in (-1, 1)) == 0)
def hazure(a, b):
    """足しの有り・無しの組（流した物）で：同じ、1 ビット替えると外れ、記録を替えると外れ、足しの有り同士は外れ"""
    import dougu980 as DG, glob; row("足しの有りと無しで、状態と記録がビットで同じ", not DG.hazure(a, b), "・".join(DG.hazure(a, b)[:5])); t = a + "_hazure"; shutil.rmtree(t, ignore_errors=True); shutil.copytree(a, t); f = sorted(glob.glob(t + "/s_*.npz"))[-1]; q = dict(np.load(f)); j = int(np.abs(q["y1"]).argmax()); q["y1"][j] = np.nextafter(q["y1"][j], 9); np.savez(f, **q); o = DG.hazure(t, b); row("外れる例：状態の 1 つを 1 ビット替えると外れ", o == [os.path.basename(f)], str(o)); shutil.rmtree(t); shutil.copytree(a, t)
    L = open(t + "/log").read().splitlines(); i = max(j for j, l in enumerate(L) if '"rec"' in l); q = json.loads(L[i]); q["rec"]["q_mid"] = float(np.nextafter(q["rec"]["q_mid"], 9)); L[i] = json.dumps(q); open(t + "/log", "w").write("\n".join(L) + "\n"); o = DG.hazure(t, b); row("外れる例：記録の 1 つを替えると外れ", len(o) == 1 and "q_mid" in o[0], str(o)); shutil.rmtree(t); row("外れる例：足しの有り同士は、照らしと認めない", len(DG.hazure(a, a)) >= 2); import kumu980 as KU; h, r, e = KU.load(a); o = KU.narabi(r, e)
    import io, contextlib; f = io.StringIO()
    with contextlib.redirect_stdout(f): DG.main(a, b, True)
    n = [l for l in f.getvalue().splitlines() if l.startswith("  ")]; row("--kn が候補の全部を出す（値はここに出さない）", len(n) == 48 + (16 if any(h["U"]) else 0), f"{len(n)} 行"); row("流れに乗った滴を、途中で箱の真ん中へ戻した歩が在る", not any(h["U"]) or (r[1]["cells"] == [0, 0] and r[-1]["cells"] != [0, 0]), str(r[-1]["cells"]))
    row("log から組み立てた d_n が、手の式の右辺と丸めで合う", all(abs(x["d"]["furui"] - x["shiki"]) < 40*2.**-53*max(z["E"] for z in r + [dict(E=.2)]) for x in o), " ".join(f"{abs(x['d']['furui'] - x['shiki']):.0e}" for x in o))
    if any(h["U"]): o = KU.narabi(r, e, True); row("  U を引いた形でも合う", all(abs(x["d"]["furui"] - x["shiki"]) < 40*2.**-53*max(z["E"] for z in r) for x in o), " ".join(f"{abs(x['d']['furui'] - x['shiki']):.0e}" for x in o))
def saikai(a, b):
    """途中で止めて続けた走り（a）の状態が、続けて流した物（b）の同じ歩とビットで同じ"""
    import glob; f = sorted(os.path.basename(p) for p in glob.glob(a + "/s*_*.npz")); row("途中から続けても、状態はビットで同じ", len(f) == 7 and all(np.load(f"{a}/{n}")[k].tobytes() == np.load(f"{b}/{n}")[k].tobytes() for n in f for k in np.load(f"{a}/{n}").files), f"{len(f)} 枚")
if __name__ == "__main__":
    a = sys.argv[1:]; te() if "--te" in a else hazure(*[x for x in a if x != "--hazure"]) if "--hazure" in a else saikai(*[x for x in a if x != "--saikai"]) if "--saikai" in a else zurashi() if "--zurashi" in a else shiki(); print(f"{N_[0]} rows, {len(BAD)} bad" + (": " + "; ".join(BAD) if BAD else "")); sys.exit(bool(BAD))
