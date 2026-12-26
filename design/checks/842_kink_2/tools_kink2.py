"""read_kink2.py の道具の行。作り物の記録だけ（実の走りは読まない）。答えの分かる例：成る例・外れる例・欠けた走り・NaN・止まった走り。
作り物の記録は ta_run.py の書く行（24・27・28・29）の鍵の名で手で書く（書く側の実物は流していない＝SPEC の「確かめていない所」）。
流し方：PYSH=<副の入口スクリプト> K2TMP=<作業の置き場> <入口> tools_kink2.py   （値を開く CLI の行は、--open の有無も見る）"""
import os, re, sys, json, math, shutil, subprocess, tempfile
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import read_kink2 as R

ROOT = tempfile.mkdtemp(prefix="k2tool_", dir=os.environ.get("K2TMP", here + "/../../../.."))
RES = []
def row(name, got, want):
    ok = got == want; RES.append(ok); print(("OK   " if ok else "NG   ") + name + " : " + (str(got) if ok else "得た=%r 答え=%r" % (got, want)))


def make(name, M, N=48, nth=256, r=1000., mmu=100., stop_over=0, bad_w=0, ratio=(2.5, 2.9), wk=.3, gradp=.2, resid=None, done=True, stopped=None, drop=(), nan=False,
         gradL=None, gradH=None, q2=None, cols=None, bits="a", tau=None, head_stop="tau_h4", gate_jsonl=True):
    d = os.path.join(ROOT, name); os.makedirs(d, exist_ok=True); Nc = 2 * N // 3; tau = .075 / M if tau is None else tau
    resid = .01 / N ** 4 if resid is None else resid
    L = [dict(head=dict(N=N, Nc=Nc, M=M, r=r, mmu=mmu, NTH=nth * Nc, T=.075, tau=tau))]
    L.append(dict(rec=dict(k=0, e_L=1e-3)))
    for k in range(1, M + 1):
        if k in drop: continue
        rec = dict(k=k, e_L=1e-3, ratio=list(ratio), W_kappa=float("nan") if (nan and k == 2) else wk, resid=resid, bad_w=bad_w if k == 3 else 0,
                   stop={"q": 1e-9}, stop_lines={"q": 1e-8 if k != 5 or not stop_over else 1e-10}, gradP=gradp)
        if gradL is not None: rec.update(grad_L=gradL, grad_H=gradH)
        if q2 is not None: rec["q2"] = q2
        L.append(dict(rec=rec))
    if stopped: L.append(dict(stopped=stopped, bad_w=1))
    if done is not None: L.append(dict(done=done))
    if head_stop: L[0]["head"]["stop"] = head_stop
    with open(d + "/log", "w") as f:
        for x in L: f.write(json.dumps(x) + "\n")
    if gate_jsonl:
        with open(d + "/gate.jsonl", "w") as f:
            for k in range(1, M + 1): f.write(json.dumps(dict(k=k, grad=gradp, grad_y0=gradp, eta=0., m=0., qend=0., kappa=[0., 0.], s=resid / M, st=0., area=0., omega=[0., 0.], gap=[0., 0.])) + "\n")
    json.dump(dict(cols=cols or {R.CN(c): 1.0 for c in R.COLS}, bits=bits), open(d + "/toy.json", "w"))
    return d


def lg(d): return R.read_log(d + "/log")
def gate_of(d, M, N=48, nth=256, **k): return R.gate(lg(d), M, N, nth, R.read_gj(d + "/gate.jsonl"), **k)

# ---- 歩の数・止まり・門 ----
d = make("good", 12); row("そろった走り：complete", R.complete(lg(d), 12)["state"], "終了"); row("そろった走り：門", gate_of(d, 12)[0], True)
row("歩が欠けた", R.complete(lg(make("drop", 12, drop=(7,))), 12)["state"].split("（")[0], "欠け")
row("done 行なし（途中・落ちた）", R.complete(lg(make("nodone", 12, done=None)), 12)["state"].split("（")[0], "終わらない")
row("止まった走り（stopped 行）", R.complete(lg(make("stopd", 12, stopped=7, done=False)), 12)["state"].split("（")[0], "止まった")
row("記録なし", R.complete(R.read_log(ROOT + "/nonexistent/log"), 12)["state"], "記録なし")
row("停止の線を超えた歩を数える", R.complete(lg(make("over", 12, stop_over=1)), 12)["over_stop"], [(5, "超え")])
row("停止の線を超えた歩 → 門が外れる", gate_of(make("over2", 12, stop_over=1), 12)[0], False)
row("外の点（bad_w）が歩 3 に在る", R.complete(lg(make("bw", 12, bad_w=2)), 12)["bad_w_steps"], [3]); row("外の点 → 門", gate_of(make("bw2", 12, bad_w=2), 12)[0], False)
row("NaN（W_kappa）→ 門が外れる", gate_of(make("nan", 12, nan=True), 12)[0], False)
row("局所の比が外（3.2）", gate_of(make("rat", 12, ratio=(2.5, 3.2)), 12)[0], False); row("局所の比がぎりぎり内", gate_of(make("rat2", 12, ratio=(2.346, 3.066)), 12)[0], True)
row("W·κ = 1 は外（< 1 の門）", gate_of(make("wk", 12, wk=1.0), 12)[0], False)
row("残り R > .1h⁴ → 外", gate_of(make("res", 12, resid=.2 / 48 ** 4), 12)[0], False); row("残り R = .1h⁴ は内", gate_of(make("res2", 12, resid=.1 / 48 ** 4 * (1 - 1e-9)), 12)[0], True)
row("標本 64 点の走りは 256 点の門で外れる", gate_of(make("n64", 12, nth=64), 12)[0], False); row("標本 64 点の走りは 64 点の門で通る", gate_of(make("n64b", 12, nth=64), 12, nth=64)[0], True)
row("密度比が違う走り（100）は外れる", gate_of(make("rho", 12, r=100.), 12)[0], False)
row("gate.jsonl が無い → 未評価で外れる（名指す）", (lambda r: (r[0], any("未評価" in x[2] for x in r[1])))(R.gate(lg(make("nogj", 12, gate_jsonl=False)), 12, 48, 128, None)), (False, True))
row("gate.jsonl の項から R/h⁴ を組む（s の和 = R）", abs(R.R_of(R.read_gj(d + "/gate.jsonl"), .075 / 12, 48) * 48 ** 4 - .01) < 1e-12, True)
row("head.stop が tau_h4 でない → 外れる", gate_of(make("hs", 12, head_stop="fixed"), 12)[0], False)
row("head に stop が無く lines の行も無い → 未評価で外れる", R.gate(lg(make("hs2", 12, head_stop=None)), 12, 48, 256, R.read_gj(ROOT + "/hs2/gate.jsonl"))[0], False)
row("gate_state：鍵が無いだけで落ちた → 未評価", R.gate_state([("a", False, "未評価：x"), ("b", True, "")]), "未評価"); row("gate_state：本当に外れた行が在る → False", R.gate_state([("a", False, "未評価：x"), ("b", False, "NaN")]), False)
row("(τ/2)max|∇P| = 1.1 → 外", gate_of(make("gp", 12, gradp=1.1), 12)[0], False)

# ---- 時間の読み（トイ：v(M) = v∞ + c·M^-p。比 = 2^p の答え）----
def toy_runs(p, bad_col=None, pbad=1.0, tag=""):
    out = {}
    for M in (12, 24, 48, 96):
        cols = {R.CN(c): 1.0 + 5.0 * M ** -(pbad if R.CN(c) == bad_col else p) for c in R.COLS}
        out[M] = make("t%s_%d" % (tag, M), M, cols=cols)
    return out
def tread(runs, g12=True, deep="same"):
    bk = R.ToyBackend(); ref = runs[96]; d1 = bk.diff9(runs[12], runs[24], ref); d2 = bk.diff9(runs[24], runs[48], ref); d3 = bk.diff9(runs[48], runs[96], ref)
    fl = R.read_floor(bk.diff9(runs[48], deep, ref), d3, bk.identical(runs[48], deep))
    return R.read_time(d1, d2, d3, {12: g12, 24: True, 48: True, 96: True}, fl)[0]
def deep_for(runs, nm): return make(nm, 48, cols={k: v + 0.0 for k, v in json.load(open(runs[48] + "/toy.json"))["cols"].items()}, bits="b")
ru = toy_runs(2.0, tag="a"); deep_small = make("deep_small", 48, cols={k: v + 1e-12 for k, v in json.load(open(ru[48] + "/toy.json"))["cols"].items()}, bits="b")
deep_big = make("deep_big", 48, cols={k: v + 1e-2 for k, v in json.load(open(ru[48] + "/toy.json"))["cols"].items()}, bits="c")
row("p=2（比 4）・床が小さい差 → 合う", tread(ru, deep=deep_small).split("（")[0], "時間 2 次と合う")
row("床が 2 本ビット同じ → 読まない（試していない）", tread(ru, deep=make("deep_same", 48, cols=json.load(open(ru[48] + "/toy.json"))["cols"])).startswith("読まない（床の行：2 本"), True)
row("床の差が大きい → 読まない", tread(ru, deep=deep_big).startswith("読まない（床の行が外れた"), True)
rb = toy_runs(1.0, tag="b"); row("p=1（比 2）→ 合わない（全 9 欄）", tread(rb, deep=make("deep_b", 48, cols={k: v + 1e-12 for k, v in json.load(open(rb[48] + "/toy.json"))["cols"].items()}, bits="b")).startswith("合わない（欄"), True)
rc = toy_runs(2.0, bad_col="H_T2/3", pbad=1.0, tag="c"); w = tread(rc, deep=make("deep_c", 48, cols={k: v + 1e-12 for k, v in json.load(open(rc[48] + "/toy.json"))["cols"].items()}, bits="b"))
row("1 欄だけ p=1 → 合わない（その欄だけを名指す）", w, "合わない（欄 ['H_T2/3']）")
rd_ = toy_runs(1.7, tag="d"); row("p=1.7（比 3.25）→ 読めない（ほか）", tread(rd_, deep=make("deep_d", 48, cols={k: v + 1e-12 for k, v in json.load(open(rd_[48] + "/toy.json"))["cols"].items()}, bits="b")).startswith("読めない（ほか）"), True)
re_ = toy_runs(math.log2(3.29), tag="e"); row("p=1.72（比 3.29：3.3 未満）→ 読めない（ほか）", tread(re_, deep=deep_for(re_, "de")).startswith("読めない（ほか）"), True)
row("p=log2(3.3)（比がちょうど 3.3）→ 合う（以上）", tread((rf_ := toy_runs(math.log2(3.3 + 1e-9), tag="e2")), deep=deep_for(rf_, "df")).startswith("時間 2 次と合う"), True)
row("12 歩の門が外れ p=1 → 合わない（比 1 組）", tread(rb, g12=False, deep=make("deep_b2", 48, cols={k: v + 1e-12 for k, v in json.load(open(rb[48] + "/toy.json"))["cols"].items()}, bits="b")).startswith("合わない（比 1 組"), True)
row("12 歩の門が外れ p=2 → 読めない（「合う」とは言わない）", tread(ru, g12=False, deep=deep_small).startswith("読めない（比 1 組。「合う」とは言わない"), True)
row("24 歩の門が外れる → 読めない", R.read_time({}, {}, {}, {12: True, 24: False, 48: True, 96: True}, True)[0].startswith("読めない（24・48・96"), True)
zero = make("zero", 48, cols={R.CN(c): 1.0 for c in R.COLS}); rz = dict(ru); rz[96] = make("zero96", 96, cols={R.CN(c): 1.0 for c in R.COLS}); rz[48] = zero; rz[24] = zero
row("差が 0 → 読めない（未決 6）", tread(rz, deep=deep_for(rz, "dz")).startswith("読めない（差が 0"), True)

# ---- 64 点と 128 点の比べ・同じ答えの確かめ ----
bk = R.ToyBackend(); c0 = {R.CN(c): 1.0 for c in R.COLS}; d3 = {k: 1e-4 for k in c0}
mk = lambda n, dv: make(n, 48, cols={k: v + dv.get(k, 0) for k, v in c0.items()})
a64, a128 = mk("nth64", {}), mk("nth128", {"L_T": 5e-6})
row("64 点と 128 点の差 ≤ d3/10 の全部 → 標本の数で替わらない", R.read_nth(bk.diff9(a64, a128), d3, True), "標本の数で替わらない")
a128b = mk("nth128b", {"H_T/3": 2e-5})
row("1 欄だけ d3/10 を超える → 替わる（欄を名指す）", R.read_nth(bk.diff9(a64, a128b), d3, True).startswith("標本の数で替わる（欄 ['H_T/3']）"), True)
row("64 点の走りが門の外 → 比べられない", R.read_nth({}, {}, False).startswith("比べられない"), True)
row("差が NaN → 読めない", R.read_nth({R.CN(c): float("nan") for c in R.COLS}, d3, True).startswith("読めない"), True)
mkd = lambda dv: {k: SAME * dv for k, SAME in R.SAME_D3.items()}
row("同じ答え：全欄が d3/10 の 0.9 倍 → 合う", R.read_same(mkd(.09), True).startswith("合う"), True)
row("同じ答え：全欄が d3/10 の 1.1 倍 → 合わない（欄 9 つ）", R.read_same(mkd(.11), True).count("_") >= 9, True)
x = mkd(.09); x["I_T"] = R.SAME_D3["I_T"] * .11
row("同じ答え：界面 T の 1 欄だけ超える → その欄だけ", "欄 ['I_T']" in R.read_same(x, True), True)
row("同じ答え：128 点の走りが終わらない → 合わない", R.read_same(None, False).startswith("合わない：128 点の走りが終わらない"), True)
row("同じ答え：差が NaN → 合わない", R.read_same({k: float("nan") for k in R.SAME_D3}, True).startswith("合わない（差が有限"), True)
row("SAME_D3 の字（TABLE_KINK の d3 の 9 つ）", [R.SAME_D3[k] for k in ("L_T/3", "L_T2/3", "L_T", "H_T/3", "H_T2/3", "H_T", "I_T/3", "I_T2/3", "I_T")], [1.04e-5, 1.99e-5, 2.02e-5, 3.09e-6, 5.90e-6, 1.01e-5, 1.27e-6, 2.50e-6, 3.63e-6])

# ---- G5：Q1・Q2 の傾き（E = C N^-p。傾きは p）----
def g5vals(p1, p2, pq2=2.0):
    v = {}
    for n in (24, 36, 48):
        v[n] = dict(Q1L=1e-2 * n ** -p1, Q1H=2e-2 * n ** -p2, Q2=3e-2 * n ** -pq2)
    return v
G = {24: True, 36: True, 48: True}
w, sl = R.read_g5(g5vals(2.0, 2.0), G); row("G5：p=2 の 3 欄 → 超えた", w.startswith("この問題で、数値で線を超えた"), True); row("G5：傾きの値 = p", all(abs(v - 2.0) < 1e-12 for v in sl.values()) and len(sl) == 6, True)
w, sl = R.read_g5(g5vals(2.0, 1.5), G); row("G5：重い相の Q1 が p=1.5 → 超えない（Q1H の 2 組）", w, "超えない(['Q1H 24→36', 'Q1H 36→48'])".replace("(", "（").replace(")", "）") if False else "超えない（['Q1H 24→36', 'Q1H 36→48']）")
v = g5vals(2.0, 2.0); v[36]["Q1H"] *= 1.3; w, sl = R.read_g5(v, G); row("G5：36 の値だけ崩す → 2 組とも名指し（1.8 を割る組だけ）", w.startswith("超えない") and "Q1H 24→36" in w, True)
row("G5：傾き 1.8 ちょうど → 超えた（以上）", R.read_g5(g5vals(1.8 + 1e-9, 1.8 + 1e-9, 1.8 + 1e-9), G)[0].startswith("この問題で、数値で線を超えた"), True)
row("G5：Q2 が無い（鍵なし）→ 読めない", R.read_g5({n: dict(Q1L=1., Q1H=1., Q2=None) for n in (24, 36, 48)}, G)[0].startswith("読めない"), True)
row("G5：門の外れ → 読めない", R.read_g5(g5vals(2, 2), {24: True, 36: False, 48: True})[0].startswith("読めない"), True)
row("G5：値が負・0 → 読めない", R.read_g5(g5vals(0, 0, 0) if False else {n: dict(Q1L=0., Q1H=1., Q2=1.) for n in (24, 36, 48)}, G)[0].startswith("読めない"), True)
# Q1・Q2 を記録から（Q1 = sqrt(Σ τ grad)）
dq = make("q1_48", 96, N=48, gradL=4e-2 * 0 + 1e-6, gradH=2e-6, q2=3e-4)
row("Q1 = sqrt(Σ τ·grad)（grad 一定 g → sqrt(T g)）", abs(R.q1(lg(dq), "L") - math.sqrt(.075 * 1e-6)) < 1e-15, True)
row("Q2 = 2 乗平均の根 ÷ μ_max", abs(R.q2(lg(dq), "q2") - 3e-4 / .01) < 1e-12, True); row("Q2 の鍵が無い → None", R.q2(lg(dq), "nokey"), None)

# ---- 命令の行：--open が無ければ値を開かない、同じ答えの前は開かない ----
py = os.environ["PYSH"]
def cli(*args):
    p = subprocess.run([py, here + "/read_kink2.py", *args], capture_output=True, text=True, timeout=50); return p.returncode, p.stdout + p.stderr
rc_, out = cli("time", "--backend", "toy", *sum([["--run", "m%d=%s" % (M, ru[M])] for M in ru], []))
row("--open なし：終了コード 2・値を出さない", (rc_, "toy.cols" in out, "--open が無い" in out), (2, False, True))
runs_t = [("m%d" % M, ru[M]) for M in ru] + [("deep48", deep_small)]
rc_, out = cli("time", "--open", "--backend", "toy", "--same-answer-256", "8099999999", *sum([["--run", "%s=%s" % t] for t in runs_t], []))
row("--open あり・トイ：語・同じ答えの確かめの 1 行・読んだ鍵の一覧を出す", (rc_, "時間 2 次と合う" in out, "8099999999" in out and "1 区間 256 点の設定で" in out and "A 8098919783" in out, "読んだ鍵" in out, "toy.cols" in out), (0, True, True, True, True))
rc_, out = cli("complete", *sum([["--run", "%s=%s" % t] for t in [("m12", ru[12]), ("nodone", ROOT + "/nodone")]], []))
row("complete：--open なしで動く・誤差の鍵を読まない", (rc_, "e_L" in out.split("読んだ鍵")[-1]), (0, False))
rc_, out = cli("gate", "--run", "g=" + ru[12])
row("gate：--open なしで動く", (rc_, "門 通る" in out), (0, True))

# ---- 標本の点数は記録の頭から読む（台本に 128 を書き込まない）----
d256 = make("n256", 12); d100 = make("n100", 12, nth=100)
row("256 点の作り物：点数を指定せず、記録の頭から読んで門が通る", R.gate(lg(d256), 12, 48, None, R.read_gj(d256 + "/gate.jsonl"))[0], True)
row("256 点の作り物を 128 点と指定すると外れる（頭と照らす）", R.gate(lg(d256), 12, 48, 128, R.read_gj(d256 + "/gate.jsonl"))[0], False)
row("頭の点数が 64・128・256 以外（100）は外れる", R.gate(lg(d100), 12, 48, None, R.read_gj(d100 + "/gate.jsonl"))[0], False)
row("門の行に、読んだ 1 区間の点数が出る", any("1 区間 256 点" in x[2] for x in R.gate(lg(d256), 12, 48, None, R.read_gj(d256 + "/gate.jsonl"))[1]), True)
row("台本に標本の点数 128 の固定が残っていない（== 128・=128・* 128 の形が無い）", [l for l in open(os.path.join(here, "read_kink2.py")) if re.search(r"(==|=|\*)\s*128\b", l)], [])

# ---- 256 点の固定（足し書き 3・4）：差を取る前に終わる（値の欄を 1 つも計算しない＝「toy.cols」を読まない）----
def tcli(cmd, runs_, num="8099999999", extra=()):
    a_ = ["--open", "--backend", "toy"] + (["--same-answer-256", num] if num else []) + list(extra) + sum([["--run", "%s=%s" % t] for t in runs_], [])
    return cli(cmd, *a_)
ok_ = lambda out: "toy.cols" not in out
runs128 = [("m%d" % M, make("p128_%d" % M, M, nth=128)) for M in (12, 24, 48, 96)] + [("deep48", make("p128_d", 48, nth=128))]
rc_, out = tcli("time", runs128); row("time：128 点の組 → 読めない（差を取る前）", (rc_, "読めない（頭の NTH" in out, ok_(out), "時間 2 次" in out), (0, True, True, False))
runs_f = [("m%d" % M, ru[M]) for M in ru] + [("deep48", make("p128_f", 48, nth=128))]
rc_, out = tcli("time", runs_f); row("time：床だけ 128 点 → 読めない（差を取る前。名指す）", (rc_, "deep48: NTH" in out, ok_(out)), (0, True, True))
rc_, out = tcli("time", runs_t, num=None); row("time：256 点の確かめの番号なし → 開かない（値を計算しない）", (rc_, "開かない" in out, ok_(out), "読んだ鍵" in out), (0, True, True, False))
rc_, out = tcli("time", runs_t, num="8089672120"); row("time：128 点の確かめの番号（8089672120）は根拠にしない → 開かない", (rc_, "開かない" in out, ok_(out)), (0, True, True))
rc_, out = tcli("time", runs_t, num="abc"); row("time：番号が数字でない → 開かない", (rc_, "開かない" in out), (0, True))
rc_, out = tcli("nth", [("m48_64", make("p64", 48, nth=64)), ("m48", make("p128_n48", 48, nth=128)), ("m96", make("p128_n96", 96, nth=128))]); row("nth：256 点でない 48・96 歩 → 読めない（差を取る前）", (rc_, "読めない（頭の NTH" in out, ok_(out)), (0, True, True))
rc_, out = tcli("nth", [("m48_64", make("p64b", 48, nth=128)), ("m48", ru[48]), ("m96", ru[96])]); row("nth：64 点の相手が 128 点 → 読めない", (rc_, "m48_64" in out and "64 点でない" in out, ok_(out)), (0, True, True))
rc_, out = tcli("g5q", [("g24", make("g24_128", 24, N=24, nth=128))]); row("g5q：128 点の走り → 読めない（Q2 を計算する前）", (rc_, "読めない（頭の NTH" in out, ok_(out)), (0, True, True))
js = []
for n_, nth_ in ((24, 256), (36, 256), (48, 128)):
    fn = os.path.join(ROOT, "g5_%d.json" % n_); json.dump(dict(N=n_, M=24, gate=True, Q1L=1., Q1H=1., Q2=1., head=dict(NTH=nth_ * (2 * n_ // 3))), open(fn, "w")); js.append(fn)
rc_, out = cli("g5", "--open", "--same-answer-256", "8099999999", *sum([["--json", f] for f in js], [])); row("g5：3 本の NTH が揃わない（48 だけ 128）→ 読めない", (rc_, "読めない（3 本の頭の NTH" in out, "傾き" in out or "超え" in out), (0, True, False))
for n_ in (24, 36, 48): json.dump(dict(N=n_, M=24, gate=True, Q1L=1e-2 * n_ ** -2., Q1H=1e-2 * n_ ** -2., Q2=1e-2 * n_ ** -2., head=dict(NTH=256 * (2 * n_ // 3))), open(os.path.join(ROOT, "g5_%d.json" % n_), "w"))
rc_, out = cli("g5", "--open", "--same-answer-256", "8099999999", *sum([["--json", os.path.join(ROOT, "g5_%d.json" % n_)] for n_ in (24, 36, 48)], [])); row("g5：3 本とも 256 点 → 語と「1 区間 256 点の設定で」・A 8098919783 の記録", (rc_, "線を超えた" in out, "1 区間 256 点の設定で" in out, "A 8098919783" in out), (0, True, True, True))
rc_, out = cli("g5", "--open", *sum([["--json", os.path.join(ROOT, "g5_%d.json" % n_)] for n_ in (24, 36, 48)], [])); row("g5：番号なし → 開かない", (rc_, "開かない" in out, "線を超えた" in out), (0, True, False))
row("256 は 1 か所（TABLE_NTH = 256 の 1 行。ほかは（64, 128, 256）の許す一覧だけ）", [l.strip()[:40] for l in open(os.path.join(here, "read_kink2.py")) if re.search(r"(==|=|\*)\s*256\b|\b256\s*\*", l)], ["TABLE_NTH = 256          # 表の足し書き 3（fe9e"])

shutil.rmtree(ROOT, ignore_errors=True)
print("行の数 %d、合う %d、外れ %d" % (len(RES), sum(RES), len(RES) - sum(RES)))
sys.exit(0 if all(RES) else 1)
