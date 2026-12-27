"""読みの台本（yomi_mon.py・yomi_z.py・yomi.py）の試し。作り物の記録・答えの分かる例・外れる例と、格子 16 の小さい走り（tameshi_kankyo.py）だけ。基の問題も、保存した前の走りの状態も使わない。  tameshi_yomi.py 名"""
import contextlib, copy, io, json, math, os, resource, shutil, subprocess, sys, time
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import hitotsu; hitotsu.fix(); import numpy as np, tameshi_kankyo as K, terashi, yomi, yomi_mon
def kotae(W):
    """答えの分かる z（試しの走りの曲線の空間で）。子の process で流す"""
    import run_keiki, fastA, r3t as T, yomi_z; T.D.setup(); q = np.load(W + "/ari/st_001.npz"); t = []
    for _ in range(3): t0 = time.time(); S = T._space(q["cm"])["S"]; t.append(time.time() - t0)
    import hat; r = hat.kept(S); o = np.ones(S.ndof, bool); o[r] = False; yr = np.random.default_rng(943).integers(-4, 5, len(r)).astype(float); y = S.E @ yr; j = int(np.nonzero(o)[0][3]); d = 2.0**-30; y2 = y.copy(); y2[j] += d
    a, b = yomi_z.evaluate(S, y), yomi_z.evaluate(S, y2); short = yomi_z.evaluate(S, y[:1]); S2 = copy.copy(S); S2.E = S.E.copy(); i = int(np.nonzero(S.E[j])[0][0]); S2.E[j, i] += .5; half = yomi_z.evaluate(S2, y); S3 = copy.copy(S); S3.E = S.E.copy(); S3.E[j, :40] = 1.; many = yomi_z.evaluate(S3, y)
    out = W + "/z_bad.jsonl"; L = open(W + "/ari/keiki.jsonl").read().splitlines(); v = json.loads(L[1]); v["z_mid"][0] = float(np.nextafter(v["z_mid"][0], 1.)); shutil.copytree(W + "/ari", W + "/ulp"); open(W + "/ulp/keiki.jsonl", "w").write("\n".join([L[0], json.dumps(v), *L[2:]]) + "\n"); bad = yomi_z.write(out, W + "/ulp", 16, 3, lambda c: T._space(c)["S"])
    print(json.dumps(dict(zero=a, one=b, d=d, short=short, half=half, many=many, ulp=bad, build_secs=t, ndof=S.ndof)))
if sys.argv[1] == "--kotae": kotae(sys.argv[2]); sys.exit()
W = os.path.join(HERE, "_out", sys.argv[1]); os.makedirs(W + "/src"); T0 = time.time(); O = {}; BAD = []
def say(k, ok, **v): O[k] = dict(ok=bool(ok), **v); ok or BAD.append(k)
Y = yomi; L = Y.line01
# ---- 語の関数（線ちょうどを含む）
say("4a_six_words", [Y.size_word(1., None, 24, hit8=True), Y.size_word(None, None, 24, no_ld=True), Y.size_word(0., 1e-15, 24, no_K=True), Y.size_word(1., 1e-15, 24), Y.size_word(1e-15, 1e-15, 24), Y.size_word(1e-9, 1e-15, 24)] == [Y.ITER, Y.ROUND, "値が無い", Y.OVER, "丸めの大きさ（.1h⁴ の内）", Y.IN])
say("4a_exactly_on_the_lines", Y.size_word(L(24), None, 24) == Y.IN and Y.size_word(math.nextafter(L(24), 1), None, 24) == Y.OVER and Y.size_word(20*1e-13, 1e-13, 24).startswith("丸め") and Y.size_word(math.nextafter(20*1e-13, 1), 1e-13, 24) == Y.IN and Y.size_word(0., 1e-15, 24).startswith("丸め") and Y.size_word(0., None, 24) == Y.IN)
say("4b_exactly_on_the_slope_line", Y.power_word("ω′", -2.5, -2.5) == Y.power_word("S_z", -6., -6.) == "この 3 格子と両立する" and Y.power_word("ω′", -2.5000001, -2.5) == "判別不能" and Y.power_word("S_z", -6.0000001, -6.0000001) == "予測と両立しない")
w = [Y.word60("ω′", -2., -3., -3.), Y.word60("ω′", -2., -3., -2.), Y.word60("ω′", -2., -2., -2.), Y.word60("S_z", -6.5, -2., -2.), Y.word60("S_z", -2., -6.5, -2.)]
say("4c_four_words", w == ["予測と両立しない", "判別不能のまま", "4 格子（24・36・48・60）と両立する", "36・48・60 と両立する（24→36 は線の下。始めの幅で下の対：24→36）", "36・48・60 と両立する（24→36 は下でない。始めの幅で下の対：36→48）"], words=w)
say("4e_words", [Y.b3_word(.5), Y.b3_word(-.5), Y.b3_word(.4999), Y.b3_word(-.4999)] == ["増える", "減る", "動かない", "動かない"])
a, b = L(24)*2, L(24)/10
say("sum_words", [Y.sum_word([(b, None)], 24), Y.sum_word([(a, None), (a, "反復"), (None, "評価の丸め")], 24), Y.sum_word([(b, None), (a, "反復")], 24), Y.sum_word([(b, None), (None, "評価の丸め")], 24), Y.sum_word([(a, "反復"), (None, "評価の丸め")], 24)] == [Y.IN, Y.OVER, "読めない（反復）", "読めない（評価の丸め）", "読めない（反復・評価の丸め）"] and "超える。" in Y.note_double(a, 24) and "超えない。" in Y.note_double(b, 24))
n = [Y.next_word([z], [t], False) for z, t in ((Y.OVER, Y.OVER), (Y.IN, Y.OVER), (Y.IN, Y.IN), (Y.IN, Y.ITER), (Y.ROUND, Y.OVER), (Y.ROUND, Y.ROUND))]
say("5b_six_pairs", len({q["next"] for q in n}) == 6 and "台本の直しの票" in Y.next_word([Y.IN], [Y.ITER], True)["next"])
say("zsum_by_hand", Y.zsum(1., [2., 3.], [4., 5.], .25) == math.sqrt((7.**2 + 8.**2)/.25) + 15.)
# ---- 作り物の記録を read に通す。S は行の時刻で足した値
def fake(N, S={}, M=2, Kn=2, off={}, ld=True, fy=1e-30, gate=False, areas=None):
    tau = .075/N**2; v = lambda row: S.get(row, 1e-10); n = M*2; two = lambda row: {f: {p: [v(row)/n, 0.] for p in "LH"} for f in ("run", "hat")}; it = lambda row: {p: [[v(row)/(n*max(Kn, 1)), 0.]]*Kn for p in "LH"} if Kn else {p: [] for p in "LH"}; last = lambda row: {p: [v(row)/n, 0.] for p in "LH"}
    b = v("S_z")/(math.sqrt(M/tau) + M)
    mk = dict(one_pts=[[True, 1, 0.]]*Kn, one_curve=[[True, 1, 0.]]*Kn, offset=[[True, 1, 0.]]*(Kn + 1), near=dict(calls=4, it_max=8, missed=0, last_max=1e-15))
    line = dict(half=two("half"), full=two("full"), gamma=two("gamma"), theta_pts=it("ωΘ"), theta_curve=it("ω′"), eps=it("ε"), eps_last=last("ε_K"), j_stop=last("j"), varpi=dict(run=[1e-10/M, 1e-10/M], hat=[1e-10/M, 1e-10/M]), len=dict(L=1., H=1.), z_mid=[b/2, 1.], z_end=[b/2, 1.], it=dict(L=mk, H=mk), trial=dict(mid=dict(C=[1e-17, 0.]), end=dict(C=[2e-17, 0.])))
    keiki = [copy.deepcopy(line) for _ in range(M)]; keiki[0]["z_0"] = [0., 1.]
    zr = lambda k, w, x: dict(N=N, k=k, which=w, z_ld=x, z_double=x, F_y=fy)
    z = [dict(head={}), zr(0, "0", 0.), *[zr(k, w, b/2) for k in range(1, M + 1) for w in ("mid", "end")], dict(done=True, failed=[])] if ld else None
    G = [dict(k=k + 1, **{q + s: 1e-12 for q in ("eta", "m", "q", "qend") for s in ("", "_a")}, kappa=[1e-14, 1e-14], kappa_a=[1e-14, 0.], **{t: dict(C=[1e-18, 0.]) for t in ("trial_eta", "trial_eta_a", "trial_qend", "trial_qend_a")}) for k in range(M)] if gate else None
    return dict(N=N, M=M, tau=tau, keiki=keiki, area=[.25]*(M + 1) if areas is None else areas, off=off, z=z, gate=G)
def rd(per={}, b3=None, **common): return Y.read({N: fake(N, **{**common, **per.get(N, {})}) for N in (24, 36, 48, *[x for x in per if x == 60])}, b3)
pw = lambda r, row: next(q for q in r["power"] if q["row"] == row)
sz = lambda r, row, N, f="-": next(q for q in r["rows"] if q["row"] == row and q["N"] == N and q["field"] == f)
law = lambda row, p: {N: dict(S={row: 1e-9*(N/24)**(-p)}) for N in (24, 36, 48)}      # S ∝ h^p
seven = {"読めない（反復）": rd({36: dict(off={"eps": [1]})}), "値が無い": rd({36: dict(Kn=0)}), "読めない（丸めの大きさ）": rd({48: dict(S={"ω′": 1e-16})}), "予測と両立しない": rd(law("ω′", -3.)), "判別不能": rd({48: dict(S={"ω′": 1e-10*(48/36)**3})}), "この 3 格子と両立する": rd(law("ω′", -2.))}
say("4b_words_of_omega_prime", all(pw(r, "ω′")["power_word"] == k for k, r in seven.items()), words={k: pw(r, "ω′")["power_word"] for k, r in seven.items()}); say("4b_no_slopes_when_blocked", all(pw(seven[k], "ω′")["s_24_36"] is None for k in ("読めない（反復）", "値が無い", "読めない（丸めの大きさ）")))
r = rd({36: dict(ld=False)}); say("4b_z_without_long_double", pw(r, "S_z")["power_word"] == Y.ROUND and sz(r, "S_z", 36)["size_word"].startswith(Y.ROUND + "（倍精度の和は .1h⁴ を超えない") and r["sums"][36]["T3"]["word"].startswith(Y.ROUND + "（倍精度の和は") and r["next"]["S_z"] == "読めない", words=[sz(r, "S_z", 36)["size_word"], r["sums"][36]["T3"]["word"]])
r, r2 = rd(off={"eps": [1]}, ld=False), rd(off={"eps": [1]}, ld=False, S={"S_z": 1.}); say("sum_two_reasons_and_note", r["sums"][24]["T3"]["word"] == "読めない（反復・評価の丸め）（倍精度の和は .1h⁴ を超えない。信じる値ではない）" and "超える。" in r2["sums"][24]["T3"]["word"], words=[r["sums"][24]["T3"]["word"], r2["sums"][24]["T3"]["word"]])
r = rd({36: dict(Kn=3)}); q = [sz(r, "ω′", N) for N in (24, 36)]; say("S_prime_per_iteration", [v["sumK"] for v in q] == [8, 12] and abs(q[0]["S_prime"]/q[0]["S"] - .5) < 1e-12 and abs(q[1]["S_prime"]/q[1]["S"] - 1/3) < 1e-12, rows=q)
r = rd(Kn=0); say("K_zero", sz(r, "ω′", 24)["size_word"] == "値が無い" and sz(r, "ω′", 24)["S_prime"] is None and r["sums"][24]["T3"]["word"] == Y.IN)
r = rd(S={"ω′": 0., "ε": 0.}); say("S_zero", sz(r, "ω′", 24)["size_word"].startswith("丸め") and pw(r, "ω′")["power_word"] == "読めない（丸めの大きさ）")
F = sz(rd(), "half", 24, "run")["F"]; say("F_by_hand", abs(F - 2*(.5 + math.sqrt(.75))*4*2**-53) < 1e-30 and abs(sz(rd(), "ω′", 24)["F"] - 8*4*2**-53) < 1e-30 and abs(sz(rd(), "gamma", 24, "run")["F"] - 4*4*2**-53) < 1e-30)
r = Y.read({N: fake(N, S={"ω′": s}) for N, s in ((24, 1e-10), (36, 1e-10), (48, 1e-10*(48/36)**3), (60, 1e-10*(48/36)**3*(60/48)**3))}); say("4c_through_read", pw(r, "ω′")["power_word"] == "判別不能" and [q for q in r["grid60"] if q["row"] == "ω′"][0]["word"] == "予測と両立しない", grid60=r["grid60"])
r = rd(gate=True); no = rd(); say("sum_rows_with_and_without_the_gate", set(no["sums"][24]) == {"P1(run)", "P1(hat)", "T3"} and len(r["sums"][24]) == 10 and abs(sz(r, "η", 24, "run")["S"] - math.sqrt(2*4e-24/(.075/576)))<1e-20 and r["trial"][24]["zeros_cut_at_0"] == 2 and r["sums"][24]["T3"]["guide"] == "目安を超えた", names=sorted(r["sums"][24]))
# 目安の両側（手の値）：既定の ω′＋ε は 2e-10 ＞ 5.7e-13 で超、1e-13＋1e-13 ＝ 2e-13 は内
say("guide_both_sides", rd()["sums"][24]["T3"]["guide"] == "目安を超えた" and rd(S={"ω′": 1e-13, "ε": 1e-13})["sums"][24]["T3"]["guide"] == "目安の内", words=[rd()["sums"][24]["T3"]["guide"], rd(S={"ω′": 1e-13, "ε": 1e-13})["sums"][24]["T3"]["guide"]])
g = lambda **k: fake(24, **k); B = rd(b3=g(S={"half": 2e-10, "ω′": 2.5e-11, "α": 1.}, M=2)); q = {(v["row"], v["field"]): v for v in B["b3"]}
B2 = rd(b3=g(off={"eps": [1]})); B3 = rd(b3=g(ld=False)); B4 = rd(b3=g(Kn=0)); B5 = rd(b3=g(S={"half": 0.})); w = lambda r, row, f="-": next(v for v in r["b3"] if v["row"] == row and v["field"] == f).get("word")
say("4e_rows", [q["half", "run"]["word"], q["ω′", "-"]["word"], q["full", "run"]["word"]] == ["増える", "減る", "動かない"] and "word" not in q["α", "-"] and "word" not in q["ϖ_s", "run"] and [w(B2, "ε"), w(B3, "S_z"), w(B4, "ω′"), w(B5, "half", "run")] == [Y.ITER, Y.ROUND, "値が無い", "読めない（丸めの大きさ）"])
# ---- 格子 16 の小さい走り：門・long double の評価・読みを通しで
ts = W + "/src/ts.py"; open(ts, "w").write(K.toy()); env = {**K.environ(), "M": "3"}; CASE = "M=3,RHO=10,NC=12,NTH=768,NGQ=6,NGCT=12,CQ=1"; gatepy = os.path.join(terashi.STEP, "envgate.py"); rk = os.path.join(HERE, "run_keiki.py")
def py(*a, e=env): return subprocess.run([sys.executable, "-B", "-I", *a], cwd=W, env=e, capture_output=True, text=True, preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_AS, (4*2**30,)*2))
def must(p):
    if p.returncode: raise SystemExit(p.stderr[-3000:] + p.stdout[-3000:])
    return p
opt = ("--ts", "src/ts.py", "--tameshi"); must(py(gatepy, "--case", CASE, rk, "nashi", *opt, "--nashi")); must(py(gatepy, "--case", CASE, rk, "ari", *opt))
json.dump({"16": dict(steps=3, tend=.02, R=.3, Nc=12, NTH=768, r=10., CQ=1., ts=ts, center=[.52, .49])}, open(W + "/set.json", "w"))
G = lambda nashi="nashi", ari="ari": ("--tameshi", "set.json", "--nashi", nashi, "--place", f"16:{ari}")
zp = py(gatepy, "--case", CASE, os.path.join(HERE, "yomi_z.py"), "zout", "--only", "16", *G()); have = os.path.exists(W + "/zout/z_16.jsonl"); Z = [json.loads(l) for l in open(W + "/zout/z_16.jsonl")] if have else [{}]
say("yomi_z_on_the_small_run", zp.returncode == 0 and zp.stdout.strip() == "written" and len(Z) == 9 and Z[-1] == dict(done=True, failed=[], z_over_Ey=0), said=(zp.stdout + zp.stderr)[-400:].replace(HERE, "."), states=len(Z) - 2, rows=Z[1:3])
m = os.path.join(HERE, "yomi.py"); p = py(m, "--out", "yomi.json", "--z", "16:zout/z_16.jsonl", *G()); R = json.load(open(W + "/yomi.json")) if p.returncode == 0 else {}
say("yomi_on_the_small_run", p.stdout.strip() == "written" and all(q["size_word"] != Y.ROUND for q in R["rows"]) and next(q for q in R["rows"] if q["row"] == "S_z")["S"] is not None and R["power"] == [], said=p.stderr[-400:].replace(HERE, "."))
def broken(name, fn):
    d = f"{W}/{name}"; shutil.copytree(W + "/ari", d); fn(d); return name
def mark(d):
    L = open(d + "/keiki.jsonl").read().splitlines(); q = json.loads(L[1]); q["it"]["H"]["offset"][-1][:3] = [False, 20, 2e-13]; L[1] = json.dumps(q); q = json.loads(L[2]); q["it"]["L"]["near"]["last_max"] = 2e-13; L[2] = json.dumps(q); open(d + "/keiki.jsonl", "w").write("\n".join(L) + "\n")
def one_mark(i):
    def f(d): L = open(d + "/keiki.jsonl").read().splitlines(); mark(d); M = open(d + "/keiki.jsonl").read().splitlines(); L[i] = M[i]; open(d + "/keiki.jsonl", "w").write("\n".join(L) + "\n")
    return f
for name, i, step in (("m_offset", 1, 1), ("m_near", 2, 2)):
    broken(name, one_mark(i)); p = py(m, "--out", name + ".json", "--z", "16:zout/z_16.jsonl", *G(ari=name)); R = json.load(open(f"{W}/{name}.json")) if p.returncode == 0 else {"rows": []}
    say("mark_" + name, {q["row"] for q in R["rows"] if q["size_word"] == Y.ITER} == set(Y.THETA_ROWS), said=p.stderr[-300:])
open(W + "/notice", "w").write("RuntimeError: stop line not reached: theta 1.00e-09 > 5.00e-10 (N = 16)\n")
def gate_says(name, args, word):
    p = py(m, "--out", name + ".json", *args); say("gate: " + name, p.returncode == 1 and p.stdout.startswith(word + " | ") and not os.path.exists(f"{W}/{name}.json"), said=p.stdout[:200].replace(HERE, "."), err=p.stderr[-200:])
def bit(d): q = dict(np.load(d + "/st_002.npz")); q["ym"][0] = np.nextafter(q["ym"][0], 9.); np.savez(d + "/st_002.npz", **q)
broken("bit", bit); broken("short", lambda d: os.remove(d + "/s_003.npz"))
gate_says("stage_A_differs", G(ari="bit"), "開かない"); gate_says("run_cut_without_notice", G(ari="short"), "開かない"); gate_says("run_cut_with_notice", (*G(ari="short"), "--err", "notice"), "読めない（停止の線）"); gate_says("notice_with_a_complete_run", (*G(), "--err", "notice"), "読めない（停止の線）"); gate_says("gate_missing_for_B2", (*G(), "--gate"), "開かない（B2）")
p = py(gatepy, "--case", CASE, os.path.join(HERE, "yomi_z.py"), "zno", "--only", "16", *G(ari="short")); say("yomi_z_stops_at_the_gate", p.returncode == 1 and p.stdout.startswith("開かない") and not os.path.exists(W + "/zno/z_16.jsonl"))
for d, v in (("h1", 10.), ("h2", 100.)): os.makedirs(f"{W}/{d}"); open(f"{W}/{d}/log", "w").write(json.dumps(dict(head=dict(r=v, SGM=.1))) + "\n")
say("r_differs_between_grids", yomi_mon.same_heads({24: W + "/h1", 36: W + "/h2"}) == ["log head: r differs between the grids"] and yomi_mon.same_heads({24: W + "/h1", 36: W + "/h1"}) == [])
def stops(f, *a):
    try: f(*a)
    except SystemExit as e: return str(e)
say("real_grids_only_without_tameshi", all(stops(yomi_mon.settings, q, None) for q in ({16: "x"}, {24: "x", 36: "x"})) and stops(yomi_mon.settings, {24: "x"}, {"24": {}}) and [yomi_mon.settings({24: 0, 36: 0, 48: 0}, None)[N]["steps"] for N in (24, 36, 48)] == [24, 54, 96])
say("words_left_over_stop", stops(yomi_mon.args, ["--nashi", "a", "--place", "24:b", "c"]) and stops(yomi_mon.args, ["--nashi", "a", "--place", "24:b", "--place", "24:c"]))
# 本物の止まりの知らせ：粗い設定（NTH 256・CQ .01）は Θ が線に届かず止まる（README の始めの外れ）
p = py(rk, "--tameshi", "--ts", "src/ts.py", "--nashi", "real", e={**env, "NTH": "256", "CQ": ".01"}); open(W + "/real.err", "w").write(p.stderr); say("real_notice_holds_the_words", p.returncode != 0 and yomi_mon.NOTICE in p.stderr, line=p.stderr.strip().splitlines()[-1][:120] if p.stderr else "")
# ---- 計器の記録の無い状態から z だけ（計器の道と同じ値になる事）
shutil.copytree(W + "/ari", W + "/past"); os.remove(W + "/past/keiki.jsonl")
A = ("--tameshi", "set.json", "--states", "16:past"); zp = py(gatepy, "--case", CASE, os.path.join(HERE, "yomi_z.py"), "zs", "--only", "16", *A); Zs = [json.loads(l) for l in open(W + "/zs/z_16.jsonl")] if os.path.exists(W + "/zs/z_16.jsonl") else [{}]
say("z_from_states_alone", zp.stdout.strip() == "written" and Zs[1:] == Z[1:] and Zs[0]["head"]["instrument"] is False, said=(zp.stdout + zp.stderr)[-400:].replace(HERE, "."))
p = py(m, "--sz-only", "--out", "sz.json", "--z", "16:zs/z_16.jsonl", *A); R = json.load(open(W + "/sz.json")) if p.returncode == 0 else {}; full = json.load(open(W + "/yomi.json"))
say("sz_only_on_the_small_run", p.stdout.strip() == "written" and [R["rows"][0][k] for k in ("S", "F", "size_word")] == [next(q for q in full["rows"] if q["row"] == "S_z")[k] for k in ("S", "F", "size_word")] and R["power"] == [], said=p.stderr[-300:])
w16 = yomi_mon.settings({16: "x"}, json.load(open(W + "/set.json")))[16]
def head_sha(name, key, value):
    d = f"{W}/{name}"; shutil.copytree(W + "/past", d); L = open(d + "/log").read().splitlines(); q = json.loads(L[0]); q["head"]["sha256"][key] = value; open(d + "/log", "w").write("\n".join([json.dumps(q), *L[1:]]) + "\n"); return yomi_mon.states_check(d, w16, False)
tac, tsp = (terashi.sha(os.path.join(terashi.STOP, f)) for f in ("tac.py", "ts.py"))
q = [head_sha("v_ts", "ta.py", tsp), head_sha("v_tac", "ta.py", tac), head_sha("v_other", "ta.py", "0"*64), head_sha("v_part", "r2space.py", "0"*64)]
say("run_script_versions", q[0] == [] and q[1] == [] and q[2] == ["log head: version of the run script (neither ts.py nor tac.py)"] and "log head: version of r2space.py" in q[3], said=q)
shutil.copytree(W + "/past", W + "/cut"); os.remove(W + "/cut/st_002.npz"); p = py(m, "--sz-only", "--out", "cut.json", "--z", "16:zs/z_16.jsonl", "--tameshi", "set.json", "--states", "16:cut"); say("states_missing_stops", p.returncode == 1 and p.stdout.startswith("開かない | ") and "st_002.npz: missing" in p.stdout and not os.path.exists(W + "/cut.json"), said=p.stdout[:200])
say("states_gate_is_closed_until_fixed", yomi_mon.states_gate("x", False) != [] and yomi_mon.states_gate("x", True) == [])
def zf(N, S, M, F_y=1e-30, failed=()):
    b = S/(math.sqrt(M/(.075/M)) + M); v = lambda k, w, x: dict(k=k, which=w, z_ld=x, z_double=x, F_y=F_y)
    return dict(M=M, tau=.075/M, z=[dict(head={}), v(0, "0", 0.), *[v(k, w, b/2) for k in range(1, M + 1) for w in ("mid", "end")], dict(done=True, failed=list(failed))])
three = lambda f: Y.read_sz({N: f(N, M) for N, M in ((24, 24), (36, 54), (48, 96))})
grow = lambda p: three(lambda N, M: zf(N, 1e-10*(N/24)**(-p), M))
q = [three(lambda N, M: zf(N, 1e-10, M)), grow(-7.), three(lambda N, M: zf(N, 1e-10*(48/36)**7 if N == 48 else 1e-10, M)), three(lambda N, M: zf(N, 1e-10, M, F_y=1.)), three(lambda N, M: zf(N, 1e-10, M, failed=["E"] if N == 36 else []))]
say("sz_only_words", [r["power"][0]["power_word"] for r in q] == ["この 3 格子と両立する", "予測と両立しない", "判別不能", "読めない（丸めの大きさ）", Y.ROUND] and abs(q[0]["rows"][0]["S"] - 1e-10) < 1e-20 and q[4]["rows"][1]["size_word"] == Y.ROUND, words=[r["power"][0]["power_word"] for r in q])
# ---- 答えの分かる z
p = py(os.path.abspath(__file__), "--kotae", W)
if p.returncode: say("known_z", False, err=p.stderr[-1500:].replace(HERE, "."))
else:
    q = json.loads(p.stdout.splitlines()[-1]); z0, b0 = q["zero"]; z1, b1 = q["one"]
    say("known_z_zero_and_one", b0 == b1 == [] and z0["z_ld"] == 0. and z1["z_ld"] == q["d"] and z1["F_y"] == 2.1e-18*z1["Ey_abs"], zero=z0, one=z1)
    say("checks_fail_on_bad_inputs", q["short"] == [None, ["len(y)"]] and "E" in q["half"][1] and "E" in q["many"][1] and q["ulp"] == ["z_double differs from the instrument"], short=q["short"], half=q["half"][1], many=q["many"][1], ulp=q["ulp"])
    bad = [json.loads(l) for l in open(W + "/z_bad.jsonl")]; g = Y.load(W + "/ari", dict(N=16, steps=3, tau=.02/3), {}, W + "/z_bad.jsonl"); say("z_with_a_failed_check_is_not_used", Y.z_of(g) == (None, None) and bad[-1]["failed"] == q["ulp"])
    O["space_build"] = dict(N=16, ndof=q["ndof"], secs=q["build_secs"])
O["failed"] = BAD; O["secs"] = time.time() - T0; O["children_peak_GB"] = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss/2**20; print(json.dumps(O, indent=1, ensure_ascii=False)); sys.exit(int(bool(BAD)))
