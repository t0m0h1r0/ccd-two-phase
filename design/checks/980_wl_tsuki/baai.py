# ---------------- 実の記録の形（Infinity 6 欄が在る）
JITSU = {}
qa = {n: yomu(ROOTJ, n) for n in NA}; JITSU["a"] = {n: q[0]["fuda"] for n, q in qa.items()}; JITSU["b"] = {n: (q[1]["state"], q[1]["why"][:4]) for n, q in qa.items()}
print("実の記録（全部が正しい 14 本）：a", collections.Counter(JITSU["a"].values()), "b", collections.Counter(v[0] for v in JITSU["b"].values()), JITSU["b"]["W_l_24_1"][1])
case("正", "【実の記録】正しい 14 本、st_*・st11_* の Infinity 在り", qa, {n: "記録" for n in NA[:2]})
# ---------------- 壊れていない記録
case("正", "全部が線の内", {}, {"(イ)・G4": "判定不能・判定不能", "14 本の文": True})
for p, n in (("1", "W_l_48_1"), ("2", "W_l_48_2"), ("3", "W_l_48_3")):
    for om, ga, w in ((.00034, 0, 0), (-.00036, 0, 1), (.00036, 0, 1), (0, .0069, 0), (0, -.0069, 0), (0, .0071, 1), (.001, 0, 1))[slice(None) if p == "1" else slice(0, 3)]: case("正", f"線 11：位置 {p}、角振動数 {100*om:+.3f} %、減衰率 {100*ga:+.2f} %", ichi(p, b=nami(om, ga)), {n: "FAIL 行 4" if w else "内", "(イ)・G4": "未達・未達" if w else "判定不能・判定不能"})
for n in NA[:2]: case("正", f"{n} の角振動数 1 % の外れは線に当てない", ippon(n, nami(.01)), {n: "記録", "(イ)・G4": "判定不能・判定不能"})
for p in "123":
    for i in (1, 2):
        for q in (3.2, 3.5): d3 = 1e-5; d = (q*4*d3, 4*d3, d3) if i == 1 else (4*q*d3, q*d3, d3); case("正", f"線 10t：位置 {p} の比 {i} が {q}（床 1e-8）", ichi(p, d), {f"{p}:{i}": "内" if q > 3.3 else "FAIL 行 6", f"{p}:{3 - i}": "内"})
F = 1e-6; s0b = 10*S0A[1]/WARU
for nm, F_, w in (("合格の端のすぐ内", (3.3*1 + 0), 0),):
    for e, w in ((+2e-9, "内"), (-2e-9, "間")):
        Fx = F + s0b; d3 = 1e-4; d = (20*d3, 3.3*(d3 + 2*Fx) + 2*Fx + e, d3); d = (4*d[1], d[1], d3); case("正", f"両端：合格の端の {'内' if e > 0 else '外'} 2e-9（床 F {Fx:.2e}）", ichi("1", d, F=F - 1.2e-10), {"1:2": w})
    for e, w in ((-2e-9, "FAIL 行 6"), (+2e-9, "間")):
        Fx = F + s0b; d3 = 1e-4; m = 3.3*(d3 - 2*Fx) - 2*Fx + e; case("正", f"両端：未達の端の {'外' if e < 0 else '内'} 2e-9", ichi("1", (4*m, m, d3), F=F - 1.2e-10), {"1:2": w})
case("正", "Δ3 ≤ 2F（合格の端は 3.3 以上でも「間」。補いの 1 節）", ichi("2", (4e-4, 1e-4, 9.5e-6), F=5e-6), {"2:2": "間"})
case("正", "比の 1 つが未達、1 つが間：組は未達", ichi("2", (2e-4, 1e-4, 9.5e-6), F=5e-6), {"2:1": "FAIL 行 6", "2:2": "間", "(イ)・G4": "未達・未達"})
for M in (60, 120, 240, 480): case("正", f"床の一番大きい物が {M} 歩の走りだけ（6e-6）：2 つの比の両方が使う", ichi("3", FF={M: 6e-6}), {"3:2": "間"})
z = np.abs(nami()) + .01
for n in ("W_l_24_1", "W_l_36_1", "W_l_48_1"): case("正", f"行 2：{n} の a の符号が替わらない（格子 48 は、その走りを使う単位の Δ も外）", ippon(n, z), {n: "行 2"})
def a0(b, off): b = b.copy(); b[0] = K.ANS[0] + off; return b
for n in ("W_l_24_1", "W_l_48_2_60", "W_l_48_2_120", "W_l_48_3"):
    for off, w in ((9e-4, 0), (1.1e-3, 1), (-1.1e-3, 1)): case("正", f"行 2：{n} の a(0) の外れ {off:+.1e}（ほかの 15 点は正しい）", ippon(n, a0(BASE[n], off)), {n: "行 2" if w else "記録" if n != "W_l_48_3" else "内"})
o = ichi("1", (3.2*4e-5, 4e-5, 1e-5)); o.update(ippon("W_l_48_1_60", a0(yon((3.2*4e-5, 4e-5, 1e-5))[60], 2e-3))); case("正", "行 2 の走り（60 歩）を使う単位が、線 10t の外", o, {"W_l_48_1_60": "行 2", "1:1": "FAIL 行 6", "(イ)・G4": "未達・未達"})
o = ichi("1", (4e-5*4, 3.2e-5, 1e-5)); o.update(ippon("W_l_48_1", a0(yon((4e-5*4, 3.2e-5, 1e-5))[480], 2e-3))); case("正", "行 2 の走り（480 歩）を使う単位が、線 10t の外", o, {"W_l_48_1": "行 2", "1:2": "FAIL 行 6", "(イ)・G4": "未達・未達"})
case("正", "行 2 の走りの、線 11 の外（FAIL にしない）", ichi("3", b=a0(nami(.001), 2e-3)), {"W_l_48_3": "行 2"})
case("正", "行 2 の走りが在り、ほかに線 11 の外", {**ippon("W_l_48_1_60", a0(BASE["W_l_48_1_60"], 2e-3)), **ichi("2", b=nami(.001))}, {"W_l_48_2": "FAIL 行 4", "(イ)・G4": "未達・未達"})
h = np.array([(-1.)**j for j in range(16)])*.9; h[0] = K.ANS[0]
for n in ("W_l_24_1", "W_l_36_1", "W_l_48_1"): case("正", f"行 5：{n} の当てはめが収束しない", ippon(n, h), {n: "行 5"})
def shinu(k, why="RuntimeError: stop line not reached: theta"): return dict(f=lambda L: L[:3 + k] + [dict(died=k, why=why)], g=lambda i: True if i < k else None)
def kire(k, g=True): return dict(f=lambda L: L[:3 + k], g=lambda i: True if i <= k else None)
for n in ("W_l_24_1", "W_l_36_1", "W_l_48_1_60", "W_l_48_2_120", "W_l_48_3_240", "W_l_48_1"): case("正", f"{n} が途中で止まった（died）", ippon(n, **shinu(9)), {n: "INVALID"} | ({"1:1": "INVALID", "1:2": "内"} if n == "W_l_48_1_60" else {}))
case("正", "60 歩が止まり、別の位置が線 11 の外：組は未達", {**ippon("W_l_48_1_60", **shinu(3)), **ichi("2", b=nami(.001))}, {"W_l_48_1_60": "INVALID", "(イ)・G4": "未達・未達"})
case("正", "60 歩が止まり、同じ位置の Δ2/Δ3 が未達（F は読める 3 本）", {**ichi("1", (1.6e-4, 3.2e-5, 1e-5)), **ippon("W_l_48_1_60", **shinu(3))}, {"1:1": "INVALID", "1:2": "FAIL 行 6", "(イ)・G4": "未達・未達"})
case("正", "60 歩が 59 歩まで歩いて止まり、その途中までの床が大きい（6e-6 の 59/60）", ippon("W_l_48_1_60", F=6e-6, **shinu(59)), {"1:1": "INVALID"})
case("正", "最後の歩の記録の後に died（歩の記録と状態は全部在る）", ippon("W_l_48_1_60", f=lambda L: L[:-1] + [dict(died=60, why="points outside")]), {"W_l_48_1_60": "INVALID", "1:1": "INVALID", "1:2": "内"})
for n in ("W_l_48_1_60", "W_l_48_2_240"): case("正", f"{n} が途中で切れた（done も died も無い）", ippon(n, **kire(20)), {n: "NOT RUN"})
case("正", "paused で終わる", ippon("W_l_48_1_60", f=lambda L: L[:23] + [dict(paused=20, secs=1.)], g=lambda i: True if i <= 20 else None), {"W_l_48_1_60": "NOT RUN"})
case("正", "paused・resumed の後に最後まで済む", ippon("W_l_48_1_60", f=lambda L: L[:23] + [dict(paused=20, secs=1.), dict(resumed=20)] + L[23:]), {"W_l_48_1_60": "記録"})
case("正", "置き場が無い（段 2 を流していない）", {n: yomu(basho(), n) for n in D6}, {n: "NOT RUN" for n in D6} | {"(イ)・G4": "判定不能・判定不能"})
case("正", "INVALID と NOT RUN が同じ単位", {**ippon("W_l_48_1_60", **shinu(3)), **ippon("W_l_48_1_120", **kire(20))}, {"1:1": "INVALID", "1:2": "NOT RUN"})
case("正", "書きかけの行で切れた【実の記録の形。行の前半に e_L の Infinity】", ippon("W_l_48_1_60", st=True, f=lambda L: L[:20] + [json.dumps(L[20])[:700]], g=lambda i: True if i <= 17 else None), {"W_l_48_1_60": "NOT RUN"})
case("正", "書きかけの行で切れた（行の頭だけ）", ippon("W_l_48_1_60", f=lambda L: L[:20] + ['{"rec": {"k": 18, "cel'], g=lambda i: True if i <= 17 else None), {"W_l_48_1_60": "NOT RUN"})
# ---------------- 壊れた記録
NAN, INF = math.nan, math.inf; N60 = "W_l_48_1_60"
def wo(p, v, k=7):
    def f(L):
        q = L[2 + k]["rec"]
        for x in p[:-1]: q = q[x]
        if v is None: q.pop(p[-1])
        else: q[p[-1]] = v
    return f
def tsu(*f):
    def g(L):
        for x in f: L = x(L) or L
        return L
    return g
kiru = lambda L: L[:23]; hd = lambda **k: (lambda L: L[0]["head"].update(k)); hn = lambda *k: (lambda L: [L[0]["head"].pop(x) for x in k] and None); g20 = lambda i: True if i <= 20 else None
def k1(what, f=None, want=None, g=None, n=N60, kind="壊", **kw): case(kind, what, ippon(n, f=f, g=g, **kw), None if want is None else {n: want})
for p in (("kn", "dual_s"), ("kn", "dual_e"), ("E_step", "visc"), ("stop", "theta"), ("stop", "map"), ("stop", "curve"), ("stop", "solve")):
    k1(f"線に使う欄 {'.'.join(p)} の NaN、done 在り", wo(p, NAN), "INVALID"); k1(f"  同、done も died も無い", tsu(wo(p, NAN), kiru), "INVALID", g20)
k1("線に使う欄 E_step.visc の Infinity", wo(("E_step", "visc"), INF), "INVALID")
for q in ("area", "u_rho", "E", "umax_L", "kin_U"): k1(f"記録だけの欄 {q} の NaN、done 在り（8172514032 の 5 の一覧に在る欄）", wo((q,), NAN), "INVALID"); k1(f"  同、done も died も無い", tsu(wo((q,), NAN), kiru), "NOT RUN", g20)
k1("記録だけの欄 kn.drop の NaN、done 在り（同じ一覧）", wo(("kn", "drop"), NAN), "INVALID")
for q in ("dG", "dw_L", "surf_U", "mass_L", "st_K", "e_G", "smin"): k1(f"一覧に無い欄 {q} の NaN、done 在り", wo((q,), NAN))
k1("比の欄 sat の NaN（並べるだけ）", wo(("sat",), NAN), "記録"); k1("歩の欄 theta（列）の NaN", wo(("theta",), dict(L=[1, NAN])))
k1("done と、間の壊れた行の stop.theta の NaN", lambda L: L[:30] + ['{"rec": {"k": 28, "stop": {"curve": 1e-15, "theta": NaN, "ma\n'] + L[31:], "INVALID")
k1("壊れた行で切れ、線に使う欄の NaN（名が読める）", lambda L: L[:20] + ['{"rec": {"k": 18, "stop": {"curve": 1e-15, "theta": NaN, "ma'], "INVALID", lambda i: True if i < 18 else None)
k1("壊れた行で切れ、線に使わない欄 u_rho の NaN", lambda L: L[:20] + ['{"rec": {"k": 18, "u_rho": NaN, "ma'], "NOT RUN", lambda i: True if i < 18 else None)
k1("壊れた行で切れ、NaN の欄の名が読めない", lambda L: L[:20] + ['NaN, 1.0], "x": 3'], "NOT RUN", lambda i: True if i < 18 else None)
k1("壊れた行で切れ、後ろ半分だけ：\"theta\": NaN（stop の中か歩の欄か決まらない）", lambda L: L[:20] + ['"theta": NaN, "q'], "NOT RUN", lambda i: True if i < 18 else None)
k1("壊れた行の中の died", lambda L: L[:20] + ['{"died": 18, "why": "Run'], "INVALID", lambda i: True if i < 18 else None)
k1("died の後に切れた行", lambda L: L[:20] + [dict(died=18, why="x"), '{"rec": {"k'], "INVALID", lambda i: True if i < 18 else None)
k1("died と線に使う欄の NaN と欄の欠け", lambda L: tsu(wo(("kn", "dual_s"), NAN), wo(("stop",), None, 9), shinu(18)["f"])(L), "INVALID", lambda i: True if i < 18 else None)
k1("曲線 c1（読みに使う歩 8）の NaN", None, "INVALID", lambda i: dict(c1=np.full(32, NAN + 0j)) if i == 8 else True); k1("  同、done も died も無い", kiru, "INVALID", lambda i: (dict(c1=np.full(32, NAN + 0j)) if i == 8 else True) if i <= 20 else None)
k1("曲線 c1（読みに使わない歩 9）の NaN", None, None, lambda i: dict(c1=np.full(32, NAN + 0j)) if i == 9 else True)
k1("状態（読みに使う歩 8）が無い", None, "INVALID", lambda i: None if i == 8 else True); k1("状態（読みに使わない歩 9）が無い", None, None, lambda i: None if i == 9 else True); k1("状態の c1 の形が違う（歩 8）", None, "INVALID", lambda i: dict(c1=np.zeros(31, complex)) if i == 8 else True)
k1("記録の cells が 0 でない、done 在り", wo(("cells",), [1, 0]), "INVALID"); k1("  同、done も died も無い（表の 4.2 節は条件なしに INVALID）", tsu(wo(("cells",), [1, 0]), kiru), "INVALID", g20); k1("状態の cells が 0 でない（歩 8）", None, "INVALID", lambda i: dict(cells=np.array([0, 1])) if i == 8 else True); k1("状態の cells が 0 でない（読みに使わない歩 9。記録の cells は 0）", None, "INVALID", lambda i: dict(cells=np.array([0, 1])) if i == 9 else True); k1("状態に cells が無い（歩 8）", None, "INVALID", lambda i: dict(cells=None) if i == 8 else True)
for p in (("kn", "dual_e"), ("stop",), ("E_step",), ("area",), ("cells",)): k1(f"欄 {'.'.join(p)} が欠ける", wo(p, None), "INVALID")
k1("欄 u_rho が欠ける（W の線・表の記録に使わない）", wo(("u_rho",), None)); k1("欄 bad_w が欠ける", wo(("bad_w",), None)); k1("欄 dG が欠ける", wo(("dG",), None)); k1("歩 0 の area が欠ける", wo(("area",), None, 0), "INVALID"); k1("dual_s が字", wo(("kn", "dual_s"), "x"), "INVALID")
k1("歩が 1 つ欠ける", lambda L: L[:20] + L[21:], "INVALID"); k1("同じ歩が 2 度", lambda L: L[:21] + L[20:], "INVALID"); k1("61 歩目が在る", lambda L: L[:-1] + [dict(rec=dict(L[-2]["rec"], k=61)), L[-1]], "INVALID"); k1("歩の順が逆", lambda L: L[:20] + [L[21], L[20]] + L[22:], "INVALID"); k1("頭が 2 つ", lambda L: L[:1] + L, "INVALID"); k1("done の後に歩の行", lambda L: L + [L[10]], "INVALID"); k1("done が 2 つ", lambda L: L + [L[-1]], "INVALID"); k1("done の後に知らない行", lambda L: L + [dict(foo=1)]); k1("間の行が壊れ、done 在り", lambda L: L[:30] + ['{"rec": {"k": 28, "ce\n'] + L[31:], "INVALID"); k1("最後の done の行が書きかけ", lambda L: L[:-1] + ['{"done": true, "secs": 1.'])
k1("空の記録", lambda L: [""], "NOT RUN", lambda i: None); k1("頭の行だけが書きかけ", lambda L: ['{"head": {"name": "W_l'], "NOT RUN", lambda i: None); k1("頭の行が無く、ほかは全部在る", lambda L: L[1:], "INVALID"); k1("頭の行が壊れ、ほかは全部在る", lambda L: ['{"head": {"name": "W_l\n'] + L[1:], "INVALID"); k1("lines の行が無い", lambda L: L[:1] + L[2:], "INVALID"); k1("lines の数が、停止の線の式と違う（stop は両方の内）", lambda L: L[1]["lines"].update(theta=1.))
for q in ("curve", "solve", "theta", "map"): k1(f"stop.{q} が lines を超えたのに done", wo(("stop", q), 1e-6), "INVALID")
k1("  同、done も died も無い（並べて P へ）", tsu(wo(("stop", "solve"), 1e-6), kiru), "NOT RUN", g20); k1("bad_w > 0 なのに done", wo(("bad_w",), 1e-9), "INVALID"); k1("E_step.visc が負", wo(("E_step", "visc"), -1e-9), "記録")
for q, v in (("ten", 64), ("hyou", "1006703c64488ebdf8b1c93542719689b80ee93a138830c292e1770425ac0745")): k1(f"頭の {q} が違う（64 点の物）", hd(**{q: v}), "INVALID"); k1(f"頭の {q} が無い", hn(q), "INVALID")
k1("頭の ten が違い、died も在る", tsu(hd(ten=64), shinu(9)["f"]), "INVALID", shinu(9)["g"]); k1("頭の ten が違い、途中で切れた", tsu(hd(ten=64), kiru), "INVALID", g20)
for q, v in (("muL", .02), ("rL", .002), ("M", 61), ("N", 36), ("theta", .1), ("CQ", .001), ("kn", False), ("force", False), ("center", [.5 + .31/48, .5 + .17/48]), ("pos", "2"), ("U", [1.2, .6]), ("SGM", .2)): k1(f"頭の設定 {q} が違う", hd(**{q: v}), "INVALID")
k1("頭の設定が違い、途中で切れた", tsu(hd(muL=.02), kiru), "INVALID", g20); k1("頭の設定が違い、died", tsu(hd(muL=.02), shinu(9)["f"]), "INVALID", shinu(9)["g"]); k1("頭の欄 muL が無い", hn("muL"), "INVALID"); k1("  同、途中で切れた", tsu(hn("muL"), kiru), "NOT RUN", g20)
k1("頭の sha256 の欄が無い", hn("sha256")); k1("頭の sha256 の nami980.py が違う", lambda L: L[0]["head"]["sha256"].update({"nami980.py": "0"*64})); k1("頭の start_sha256 が s_000 と違う", hd(start_sha256="0"*64)); k1("dual_s が 1e999（Python は書かない字）", lambda L: L[:9] + [json.dumps(L[9]).replace('"dual_s": ', '"dual_s": 1e999, "zzz": ') + "\n"] + L[10:], "INVALID")
case("壊", "頭の設定が違う走りだけが線 11 の外、ほかは内", ippon("W_l_48_1", nami(.001), f=hd(muL=.02)), {"W_l_48_1": "INVALID"})
case("壊", "頭の設定が違う走りが在り、正しい走りが線 11 の外", {**ippon(N60, f=hd(muL=.02)), **ichi("2", b=nami(.001))}, {"(イ)・G4": "未達・未達"})
case("壊", "欠けた走り（dual_e が無い）の、線 11 の外", ippon("W_l_48_1", nami(.001), f=wo(("kn", "dual_e"), None)), {"W_l_48_1": "INVALID", "(イ)・G4": "判定不能・判定不能"})
case("壊", "位置 2 の走りを、位置 1 の名で置く（頭の pos・center も名も位置 2）", {"W_l_48_1": (lambda r: (os.rename(f"{r}/W_l_48_2", f"{r}/W_l_48_1"), yomu(r, "W_l_48_1"))[1])((lambda r: (K.oku(r, DAI, "W_l_48_2", BASE["W_l_48_2"], 1e-16, False), r)[1])(basho()))}, {"W_l_48_1": "INVALID"})
# ---------------- 量だけを直に入れた、でたらめな 14 本（記録は通さない）
RAN = dict(kazu=0, ware=0, gyou2=0, hoka=[]); R_ = np.random.default_rng(980)
def chi(a, st, F): e = F*WARU; return (dict(name="", fuda=st, ban=None if st == "読める" else 2, wake=[], chui=[], aruita=0, ryou=dict(a=list(a), e_kazu=0, e_wa=e, menseki=0.)), dict(state={"読める": "OK", "INVALID": "INVALID", "NOT RUN": "NOTRUN"}[st], why=[], note=[], setting=[], a=list(a), a0=a[0], esum=e, area=0.))
KOTO = collections.Counter()
for i in range(1500):
    Q = {}; F = 10.**R_.uniform(-8, -5.3)
    for n in NA[:2]: Q[n] = chi(nami(R_.normal()*1e-3, R_.normal()*1e-2), "読める", F)
    for p in "123":
        d3 = 10.**R_.uniform(-5.3, -4); q2, q1 = R_.uniform(2.6, 4.6, 2); x = yon((q1*q2*d3, q2*d3, d3), nami(R_.normal()*2e-4, R_.normal()*4e-3))
        for n in D6:
            if K.bunkai(n)[1] == p: a = x[STEP(n)]; a = a0(a, 2e-3) if R_.random() < .03 else a; Q[n] = chi(a, R_.choice(["読める", "INVALID", "NOT RUN"], p=[.94, .04, .02]), F*R_.uniform(.2, 1.5))
    x, y, px, py, oa, ob = hon(Q); d = {k for k in x if x[k] != y[k]}; RAN["kazu"] += 1; [KOTO.update([v]) for k, v in x.items() if ":" in k or k in B.LINE11]
    if d:
        RAN["ware"] += 1; two = {k for k in d if ":" in k and y[k] == "行 2"}; rest = d - two - {"(イ)・G4", "14 本の文"}
        if rest or not two: RAN["hoka"].append({k: (x[k], y[k]) for k in d})
        else: RAN["gyou2"] += 1; RAN["go"] = RAN.get("go", 0) + (x["(イ)・G4"] != y["(イ)・G4"])
print("でたらめな 14 本：", {k: v if k != "hoka" else len(v) for k, v in RAN.items()}, dict(KOTO)); print(RAN["hoka"][:3])
