"""g7980.py と dougu980.g7 の試し：偽の台帳・偽の走りだけ（本物の台帳も、方式の 1 歩も呼ばない）。python tameshi_g7980.py 空の置き場
偽の走りは作った記録を書く。a・b・𝓔′(0) は手で決めた数で、場合ごとに 1 つだけ外す。"""
import sys, os, json, subprocess, time; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); T = os.path.abspath(sys.argv[1]); BAD = []; NO = [0]
def row(n, ok, more=""): NO[0] += 1; print("ok  " if ok else "BAD ", f"{NO[0]:2d}", n, more, flush=True); ok or BAD.append(n)
# 手の数：before_U = 3e-7、after_U = 2e-7、|dsurf| = 1e-8、|visc| = 9e-8（和 6e-7）、点 79000 + 2 x 500 = 80000 → a = 6e-7 x 80000 x 2^-53。2|work_s_U| + |work_e_U| = 2 x 1e-15 + 5e-16、sg mu dA = .1 x 2 x 1e-15 → b = 2.7e-15
FAKE = r'''import sys, json, os, time, numpy as np
d, what = sys.argv[1], sys.argv[2]; n = os.path.basename(d); C = json.load(open(os.environ["NISE"])); dg = "/dougu/" in d; ari = "--nashi" not in sys.argv; N = int(n.split("_")[2]); M = round(N*N/1.8); K = 64 if dg else M; os.makedirs(d, exist_ok=True)
open(os.environ["NISE"] + ".yobi", "a").write(f"{what} {'dougu' if dg else 'hon'} {n}\n"); kz = json.load(open(C["kotei"]))["hyou"]["G7"]["v"]; X = C.get(n, {}) if dg else C.get("hon_" + n, {})
if what == "gate": open(d + "/gate.jsonl", "w").writelines(json.dumps(dict(k=k)) + "\n" for k in [1, *range(10, M + 1, 10)]); sys.exit(0)
if X.get("neru"):
    open(d + "/log", "w").write('{"head": {}}\n'); time.sleep(120)
if X.get("matsu"): time.sleep(X["matsu"])
if X.get("shinu"): K = 7
E = X.get("E", 3e-7); kn = dict(dual_s=1e-15, dual_e=1e-16, work_s=1e-3, work_e=1e-3, work_s_U=X.get("ws", 1e-15), work_e_U=-5e-16, abs_work_s=1., abs_work_e=1., L0=1.7, L1=1.7, mu=2., dA=-1e-15, sg=.1, before=.5, after=.5, before_U=E, after_U=2e-7, abs_visc=1., abs_force=0., n_pts=79000, n_curve=500, ndof=[900, 900], secs=.02, rss_up_GB=0.)
def rec(k):
    a = dict(k=k, E=.5, kin_U=0., surf_U=1e-12 if k == 0 else 5., umax_L=1., umax_H=1., dumax_L=1e-3, dumax_H=1e-3, mass_L=.2, mass_H=.8, area=.2124, cells=[k//40, 0], u_rho=1.)
    if k: a.update(work=0., dsurf=-1e-8, q_mid=1e-15, q_end=1e-16, resid=1e-16, stop=dict(theta=1e-12, map=2e-16, solve=2e-11 if X.get("stop") and k == 9 else 1e-15, curve=1e-16, curve_it=[3]), E_step=dict(before=.5, after=.5, visc=9e-8), step_secs=C.get("byou", 5.4), step_cpu=5.4, rss_GB=1.)
    if k and ari: a["kn"] = dict(kn, **({"dual_s": float("nan")} if X.get("nan") and k == 5 else {}))
    if X.get("kakeru") and k == 9: del a["kn"]["before_U"]
    return a
h = dict(name=n, kn=ari, hyou=kz, M=M, N=N, U=[1.2, .6], force=False, SGM=.1, tau=1/M, rL=1e-3, rH=1., muL=.01, muH=.01)
with open(d + "/log", "w") as f:
    for q in [dict(head=h), dict(lines=dict(curve=2.6e-14, solve=1e-11, theta=3e-11, map=8.9e-16), CQ=.01), *(dict(rec=rec(k)) for k in range(K + 1))]: f.write(json.dumps(q) + "\n")
    if not X.get("kireru"): f.write(json.dumps(dict(died=K, why="nise") if K == 7 else dict(paused=K, secs=1., cpu=900., peak_GB=1., E_next=[0, 0]) if dg else dict(done=True, secs=1., cpu=1800., peak_GB=1., E_next=[0, 0])) + "\n")
for k in range(K + 1): np.savez(f"{d}/s_{k:03d}.npz", y1=np.array([float(k), 1e-3 if X.get("bit") and ari else 0.]))
for k in range(1, K + 1) if dg else (): np.savez(f"{d}/st_{k:03d}.npz", ym=np.array([float(k)]))
sys.exit(2 if K == 7 else 0)
'''
def ba(name, **c):
    d = f"{T}/{name}"; os.makedirs(d); w = lambda f, s: open(f"{d}/{f}", "w").write(s); w("run980.py", FAKE); env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", NISE=d + "/nise.json", PYTHON=sys.executable); kae = lambda **c: w("nise.json", json.dumps(dict(c, kotei=HERE + "/kotei980.json"))); kae(**c)
    w("go.sh", f'exec "$PYTHON" {d}/run980.py "$@"\n'); w("dougu.sh", f'n=$(basename "$2"); "$PYTHON" {d}/run980.py "$2/nashi/$n" run --nashi; "$PYTHON" {d}/run980.py "$2/ari/$n" run; "$PYTHON" {HERE}/dougu980.py "$2/ari/$n" "$2/nashi/$n"\n')
    w("daicho.sh", f'echo "$2 $3 $4" >> {d}/daicho.txt; if [ -e {d}/kotowaru ]; then echo "$2: NO (nise)"; echo "$2: not started"; exit 1; fi; [ "$1" = run ] && [ "$5" = -- ] || exit 9; shift 5; "$@"\n')
    def go(dan, *a): p = subprocess.run([sys.executable, HERE + "/g7980.py", d + "/out", "--ledger", d + "/daicho.sh", "--go", d + "/go.sh", "--dougu", d + "/dougu.sh", "--shiken", "--naru", "1", "--mihari", ".2", "--dan", str(dan), *a], env=env, capture_output=True, text=True); return p.returncode, p.stdout + p.stderr[-600:], (json.load(open(f"{d}/out/deguchi_{dan}.json")) if os.path.exists(f"{d}/out/deguchi_{dan}.json") else {})
    yobi = lambda: [l.split() for l in open(d + "/nise.json.yobi")] if os.path.exists(d + "/nise.json.yobi") else []; return d, go, yobi, kae
hashiri = lambda y: [n for w, g, n in y if w == "run" and g == "hon"]
assert not os.path.exists(T) or not os.listdir(T), "空の置き場が要る"; import g7980 as G, dougu980 as DG
d, go, yobi, kae = ba("yoi"); r, t, q = go(0); k = json.load(open(d + "/out/dougu/PS_l_24_1/kekka.json")); a, b = 6e-7*80000*2.**-53, 2.7e-15; eq = lambda x, y: abs(x/y - 1) < 1e-9
row("道具の走り 4 組（無し・有り）が通る。段の走りは流れない", r == 0 and not q["kaesu"] and [n for w, g, n in yobi()] == [n for n in G.DOUGU for _ in "12"], t[-300:] if r else ""); row("手の数：a・b・𝓔′(0)", eq(k["a"], a) and eq(k["b"], b) and eq(k["b_nokori"], 2.5e-15) and eq(k["b_men"], 2e-16) and eq(k["E0"], 3e-7 + 1e-12)); row("手の数：格子 24 は 320 (a + b)、36 は 720 (2.25 a + b)、線との余り", eq(k["sumK"]["24"], 320*(a + b)) and eq(k["sumK"]["36"], 720*(2.25*a + b)) and eq(k["hi_K"]["36"], 3.00001e-11/(720*(2.25*a + b))) and eq(k["hi_yure"]["24"], 3.00001e-7/1.152e-10) and eq(k["hi_yure"]["36"], 3.00001e-7/2.592e-10)); row("手の数：費用の比 (5.4 + .6)/6 = 1", eq(k["hi"], 1) and eq(k["hiyou_dan12"], 98.4))
r, t, q = go(2, "--kime", "2"); row("外れる例：段 1 の前に段 2 は始まらない", r == 5 and not hashiri(yobi())); r, t, q = go(1, "-j", "3"); y = hashiri(yobi()); row("段 1：4 本、P0_l が先", r == 0 and y[0] == "P0_l_24_1" and sorted(y) == sorted(G.DAN[1]) and len(q["sumi"]) == 4, t[-300:] if r else ""); row("  出口と画面に、段の値が出ない", not any(w in open(d + "/out/deguchi_1.json").read() + t + "".join(l for l in open(d + "/out/deguchi.jsonl") if "段 1" in l) for w in ("before_U", "dumax", "E0", "surf_U")))
r, t, q = go(2); row("外れる例：--kime が無いと段 2 は始まらない", r != 0 and len(hashiri(yobi())) == 4); r, t, q = go(2, "--kime", "2"); y = hashiri(yobi())[4:]; row("段 2：10 本、h → l → Pμ の順、全部に門", r == 0 and y == G.DAN[2] and sum(w == "gate" for w, *_ in yobi()) == 14 and q["kime"] == "2", t[-300:] if r else ""); n = len(yobi()); r, t, q = go(2, "--kime", "2"); row("  もう 1 度流しても、何も流し直さない", r == 0 and len(yobi()) == n)
ALL = dict(PS_l=["PS_l_24_1", "PSe_l_24_1", "PS_l_36_1", "PSm_l_36_1"], PL_l=["PL_l_24_1", "PL_l_36_1"], PS_h=["PS_h_36_1", "PSm_h_36_1"], PL_h=["PL_h_36_1"])
d, go, yobi, kae = ba("tani", PS_l_24_1=dict(bit=1), PL_l_24_1=dict(stop=1), PS_h_24_1=dict(ws=1e-10), PL_h_24_1=dict(E=2e-10)); r, t, q = go(0); row("外れる例：ビット・stop・ΣK_n・丸めの揺れ → 表のとおりの組を返す（PSe・PSm は同じ滴の PS に従う）", r == 4 and sorted(q["kaesu"]) == sorted(sum(ALL.values(), [])) and "ビット" in q["kaesu"]["PSe_l_24_1"] and "stop" in q["kaesu"]["PL_l_36_1"] and "ΣK_n" in q["kaesu"]["PSm_h_36_1"] and "揺れ" in q["kaesu"]["PL_h_36_1"], str(q.get("kaesu"))[:200]); r, t, q = go(1); row("  段 1 は、残った P0_l だけを流す", r == 4 and hashiri(yobi()) == ["P0_l_24_1"])
kei = [("36 の揺れだけ", dict(E=2e-10, ws=0.)), ("36 の ΣK_n だけ", dict(ws=2e-14))]      # E = 2e-10：24 の 1.15e-10 は越え、36 の 2.59e-10 に届かない。ただし ΣK_n も見るので、判じの関数だけで試す
o = dict(k, hi_yure={"24": 1.7, "36": .77}); row("判じ：格子 36 だけの外れは、格子 36 の分だけを返す", G.hanji(o, "PL_l_24_1")[0] == ["PL_l_36_1"] and G.hanji(o, "PS_l_24_1")[0] == ["PS_l_36_1", "PSm_l_36_1"] and G.hanji(o, "PS_h_24_1")[0] == ALL["PS_h"] and G.hanji(dict(k, hi_K={"24": 1.01, "36": .99}), "PL_l_24_1")[0] == ["PL_l_36_1"] and G.hanji(dict(k, hi_K={"24": .99, "36": .5}), "PL_l_24_1")[0] == ALL["PL_l"] and G.hanji(dict(k, hi_K={"24": 1., "36": 1.}), "PL_l_24_1") == ([], ""))
d, go, yobi, kae = ba("hiyou", byou=12.3); r, t, q = go(0); r1, t, q1 = go(1); row("外れる例：費用が 210 を超える → 1 本も流さない", r == 4 and r1 == 4 and not hashiri(yobi()) and "210" in q["tometa"]["G7"])
d, go, yobi, kae = ba("kireta", PL_h_24_1=dict(kireru=1)); r, t, q = go(0); kae(); r1, t, q1 = go(0); row("道具の走りが切れた → 判じずに止まり、次は始めから（よけて）流す", r == 5 and "切れた" in q["matsu"] and r1 == 0 and sum(n == "PL_h_24_1" for *_, n in yobi()) == 4 and len(json.load(open(d + "/out/dougu/PL_h_24_1/kekka.json"))["lines"]) == 4)
d, go, yobi, kae = ba("shinu", hon_PS_l_24_1=dict(neru=1), hon_PL_l_24_1=dict(shinu=1, matsu=2)); go(0); t0 = time.time(); r, t, q = go(1, "-j", "2"); dt = time.time() - t0; row("外れる例：1 本が died → 流れている物も PID で止め、残りを始めない", r == 4 and dt < 40 and q["hazure"] == ["PL_l_24_1"] and q["sumi"] == ["P0_l_24_1"] and sorted(q["NOT_RUN"]) == ["PS_l_24_1", "PSe_l_24_1"] and "PSe_l_24_1" not in hashiri(yobi()), f"{dt:.0f} 秒 {q.get('NOT_RUN')}"); n = len(yobi()); r, t, q = go(1, "-j", "3"); r2, t2, q2 = go(2, "--kime", "2"); row("  もう 1 度流しても始まらない。段 2 も始まらない", r == 4 and r2 == 5 and len(yobi()) == n, f"{r} {r2}")
d, go, yobi, kae = ba("tomeru", hon_PS_l_24_1=dict(neru=1)); go(0); p = __import__("threading").Timer(5, lambda: open(d + "/out/TOMERU_G7", "w").close()); p.start(); t0 = time.time(); r, t, q = go(1); dt = time.time() - t0; row("TOMERU_G7 を置く → 流れている物を止め、残りを始めない", r == 4 and dt < 40 and q["hazure"] == [] and q["sumi"] == ["P0_l_24_1"] and len(q["NOT_RUN"]) == 3, f"{dt:.0f} 秒")
d, go, yobi, kae = ba("oom", hon_PS_l_24_1=dict(kireru=1)); go(0); r, t, q = go(1); kae(); r1, t1, q1 = go(1); row("done も died も無く切れた → FAIL にせず待ち、続ければ済む", r == 5 and not q["hazure"] and not q["tometa"] and r1 == 0 and len(q1["sumi"]) == 4)
for w, s in (("nan", "有限でない数"), ("kakeru", "欄が欠けた")): d, go, yobi, kae = ba(w, **{"hon_PS_l_24_1": {w: 1}}); go(0); r, t, q = go(1); row(f"外れる例：{s} → 残りを始めない", r == 4 and q["hazure"] == ["PS_l_24_1"] and s in q["tometa"]["G7"] and len(q["NOT_RUN"]) == 2)
d, go, yobi, kae = ba("daicho"); open(d + "/kotowaru", "w").close(); r, t, q = go(0); os.remove(d + "/kotowaru"); r1, t, q1 = go(0); row("台帳が断る → 始めない。後で続けられる", r == 5 and "台帳" in q["matsu"] and r1 == 0); n = len(yobi()); o = [go(i, "--yotei") for i in (0, 1, 2)]; row("--yotei は何も流さない（4・4・10 行）", [x[1].count("\n") for x in o] == [4, 4, 10] and len(yobi()) == n)
p = subprocess.run([sys.executable, HERE + "/g7980.py", T + "/x", "--ledger", "x", "--naru", "1", "--dan", "0", "--go", "/bin/true"], capture_output=True, text=True); row("外れる例：偽の走りは --shiken でしか使えない", p.returncode != 0 and not os.path.exists(T + "/x"))
print(f"{NO[0]} rows, {len(BAD)} bad" + (": " + "; ".join(BAD) if BAD else "")); sys.exit(bool(BAD))
