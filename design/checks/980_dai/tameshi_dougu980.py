"""w980.py・wb_dan980.py の、道具の走りの判じの試し（固定の表 980_LINES_W_light_256.md・980_LINES_Wh_256.md・980_LINES_B_256.md の 5 節「また止まった時」）：died と、有限でない数を「256 点の道具の走りで止まった」と名指して、その組（B はその滴）を流さない。
python tameshi_dougu980.py 空の置き場 W|Wh|B
台帳も走りも起こさない：台本の「台帳を通す所」（run）を、同じ python の中で、作った記録を書く関数に替える。だから本の名が、どの命令の引数にも出ない（台帳の予約と混ざらない）。欄を作り物で埋めた写しの木で流す（utsusu980）。"""
import sys, os, json, io, math, argparse, contextlib, numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); __import__("utsusu980").nagasu(__file__, sys.argv[1]); T, KUMI = os.path.abspath(sys.argv[1]), sys.argv[2]; BAD, NO = [], [0]; assert os.path.exists(HERE + "/../../../UTSUSHI") and KUMI in ("W", "Wh", "B")
def row(n, ok, more=""): NO[0] += 1; print("ok  " if ok else "BAD ", f"{NO[0]:2d}", n, "" if ok else more, flush=True); ok or BAD.append(n)
import w980 as WL; G, KO = WL.G, WL.KO
if KUMI != "W": import wb_dan980 as S; S.soroeru(KUMI)
C = dict(W=WL.W) if KUMI == "W" else dict(Wh=S.Wh, B=S.B); NAN, INF = math.nan, math.inf; NA = "256 点の道具の走りで止まった（有限でない数）"; ND = "256 点の道具の走りで止まった（died）"; YOBI = []; os.makedirs(T, exist_ok=True); D1 = G.DAN[1]
def kaku(d, name, ari, X):
    """作った記録。X：dict(ran=（欄, 数, 歩）| shinu=（無し・有りのどちらか）| koeru | bit | hi)"""
    os.makedirs(d); K = 7 if X.get("shinu") == ("ari" if ari else "nashi") else G.STEPS; f, v, k0 = X.get("ran", ("", 0., -1)); L = []
    for k in range(K + 1):
        a = dict(k=k, E=.5, kin_U=0., surf_U=0., umax_L=1., umax_H=1., mass_L=.2, mass_H=.8, area=.2124, cells=[int(KUMI == "B" and k > 20), 0], u_rho=1., dG=.123456, dw_L=.234567, dw_H=.345678)
        if k: a.update(work=0., dsurf=-1e-8, q_mid=1e-15, q_end=1e-16, resid=1e-16, stop=dict(theta=1e-12, map=2e-16, solve=2e-11 if X.get("koeru") and k == 9 else 1e-15, curve=1e-16), E_step=dict(before=.5, after=.5, visc=9e-8), step_secs=5.4, step_cpu=5.4, rss_GB=1.)
        if k and ari: a["kn"] = dict(dual_s=1e-15, dual_e=1e-16, work_s=1e-3, work_e=1e-3, L0=1.7, L1=1.7, mu=2., dA=-1e-15, n_pts=79000, n_curve=500, secs=.02, rss_up_GB=0.)
        if X.get("hi"): a.update({q: INF for q in ("e_L", "e_H", "st_L", "st_H", "st11_L", "st11_H", "st_K")})      # 流れ 0 の相の比の欄。毎歩 Infinity が正しい形（#980 の 8173613033）
        if k == k0:
            q = a; *p, z = f.split(".")
            for w in p: q = q.get(w, {})      # 無しの側に kn は無い
            q[z] = v
        L.append(dict(rec=a)); np.savez(f"{d}/s_{k:03d}.npz", y1=np.array([float(k), 1e-3 if X.get("bit") and ari else 0.])); k and np.savez(f"{d}/st_{k:03d}.npz", ym=np.array([float(k)]))
    e = dict(died=K, why="nise") if K == 7 else dict(paused=K, secs=1., cpu=900., peak_GB=1., E_next=[0, 0]) if KUMI != "Wh" else dict(done=True, secs=1., cpu=900., peak_GB=1., E_next=[0, 0]); open(d + "/log", "w").writelines(json.dumps(q) + "\n" for q in [dict(head=dict(name=name, kn=ari, N=24, M=G.STEPS)), dict(lines=dict(curve=2.6e-14, solve=1e-11, theta=3e-11, map=8.9e-16)), *L, e]); return K != 7
def go(out, dan, X):
    """(符号, 出口の記録, 画面, 始めようとした本)"""
    c = C[KUMI]; hon = []
    class N(c):
        def run(s, name, h, cmd, gb=2, na=None):
            na and s.na.hajime(na); YOBI.append(name)
            if cmd[1] != s.dg: hon.append(name); raise RuntimeError("本の走り（作り物なので起こさない）")
            kaku(f"{cmd[3]}/nashi/{name}", name, False, X.get(name, {})) and kaku(f"{cmd[3]}/ari/{name}", name, True, X.get(name, {})); return 0, ""
    k = KO.Kazu().d; z = argparse.Namespace(out=out, ledger="/nonexistent/nise", naru="1", kime="2", dan=dan, j=1, yotei=False, mihari=.2, go=HERE + "/go980.sh", dougu=HERE + "/dougu980.sh", shiken=True, chikiroku=WL.KIROKU, karui=T + "/karui", omoi=T + "/omoi", s0=1e-11); f = io.StringIO()
    with contextlib.redirect_stdout(f): r = N(z).main()
    return r, json.load(open(f"{out}/deguchi_{dan}.json")), f.getvalue(), hon
os.makedirs(T + "/karui"); json.dump(dict(hyou=KO.Kazu().d["hyou", "W"], sumi=["W_l_24_1", "W_l_36_1"], hazure=[], tometa={}), open(T + "/karui/deguchi_1.json", "w"))
for a, d in (("karui", "l"), ("omoi", "h")): os.makedirs(f"{T}/{a}/hon/W_{d}_48_1"); open(f"{T}/{a}/hon/W_{d}_48_1/deguchi.json", "w").write("{}")
def ba(n, X):
    o = f"{T}/{n}"; os.makedirs(o); open(o + "/nami.txt", "w").write("15 rows, 0 bad\n"); open(o + "/tameshi.txt", "w").write("25 rows, 0 bad\n4 rows, 0 bad\n15 rows, 0 bad\n"); a = go(o, 0, X); return o, a, go(o, 1, X)
A = G.DOUGU[0]; KAESU = {n for n in G.ZENBU if KUMI != "B" or n[2] == A[2]}; NOKORU = [n for n in D1 if n not in KAESU]      # A：わざと外す道具の走り。KAESU：流さず返す本
o, (r, q, t, _), (r1, q1, t1, h1) = ba("yoi", {}); row("外れる例の対照（無傷）：道具の走りが通り、段 1 の本を始める所まで行く", r == 0 and not q["kaesu"] and h1[:1] == D1[:1], t + t1)
o, (r, q, t, _), (r1, q1, t1, h1) = ba("hi", {n: dict(hi=1) for n in G.DOUGU}); row("当たらない例：流れ 0 の相の比の欄が毎歩 Infinity でも、通る", r == 0 and not q["kaesu"] and h1[:1] == D1[:1], t + t1)
for f, v, k in (("kn.dual_s", NAN, 5), ("kn.dual_e", INF, 5), ("kn.work_s", NAN, 9), ("E_step.visc", NAN, 5), ("work", NAN, 5), ("q_mid", INF, G.STEPS), ("dsurf", NAN, 1), ("stop.map", NAN, 5), ("stop.solve", NAN, 5), ("E", NAN, 0), ("area", NAN, 5)):
    o, (r, q, t, _), (r1, q1, t1, h1) = ba("a_" + f.replace(".", "_"), {A: dict(ran=(f, v, k))}); w = q["kaesu"]
    row(f"当たる例：{f} が {v}（歩 {k}）→ 名指して {len(KAESU)} 本を返し、段 1 でも始めない", r == 4 and set(w) == KAESU and all(NA in x for x in w.values()) and r1 in (4, 5) and h1 == NOKORU and not any(z in t + t1 + json.dumps(q) for z in (".123456", ".234567", ".345678")), f"{r} {r1} {h1} {w}")
for w0 in ("nashi", "ari"): o, (r, q, t, _), (r1, q1, t1, h1) = ba("d_" + w0, {A: dict(shinu=w0)}); w = q["kaesu"]; row(f"当たる例：足しの{'無し' if w0 == 'nashi' else '有り'}の側が died → 名指して {len(KAESU)} 本を返し、段 1 でも始めない", r == 4 and set(w) == KAESU and all(ND in x for x in w.values()) and h1 == NOKORU, f"{r} {h1} {w}")
for k, s in (("koeru", "stop が lines を超えた"), ("bit", "ビットで同じでない")): o, (r, q, t, _), (r1, q1, t1, h1) = ba("b_" + k, {A: {k: 1}}); w = q["kaesu"]; row(f"外れる例：{s}（数は有限）→ 返すが、「止まった」とは名指さない", r == 4 and set(w) == KAESU and all(s in x and "止まった" not in x for x in w.values()) and h1 == NOKORU, f"{r} {h1} {w}")
row("作り物だけが呼ばれた（台帳の入口は在りもしない道のまま）", len(YOBI) > 15 and not os.path.exists("/nonexistent/nise")); print(f"{KUMI}：{NO[0]} rows, {len(BAD)} bad" + (": " + "; ".join(BAD) if BAD else "")); sys.exit(bool(BAD))
