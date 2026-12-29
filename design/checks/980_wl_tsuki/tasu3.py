# ---------------- 3 回目：頭の台本の SHA を Y（f14db4ff）と照らす（8174091878）。「版」＝ 形は壊れていないが、流した台本の版が違う
YS = K.SHA17; assert dict(A.Y_MEI) == YS == dict(B.Y_SHA) and A.Y_HAN == B.Y_COMMIT; print("2 本の定数の 17 個は、Y の木の中身と同じ")
X1, X2, X3 = ("%064x" % i for i in (1, 2, 3)); SOTO = (3.2*4e-5, 4e-5, 1e-5); NA_ = []
def narabe(what, oa, ob, want_g=None):
    """違う時に、全部の走りの SHA が並ぶか、FAIL の一覧が単位・走りの札と合い、2 本で同じ数か"""
    h = {n: oa["hashiri"][n].get("sha") or json.loads(json.dumps(ob["runs"][n].get("sha256") or {})) for n in NA}; bad = []
    df = {f for n in NA for f, v in (ob["runs"][n].get("sha256") or {}).items() if YS.get(f) != v}
    for f in df:
        w = oa["sha_wakare"].get(f, {}); ns = sorted(m for v in w.values() for m in v); 
        if ns != sorted(n for n in NA if f in (ob["runs"][n].get("sha256") or {})): bad.append(f"a：{f} の別れに全部の走りが無い")
        if not all(any(f in c and s in c for c in oa["chui"]) for s in w): bad.append(f"a：{f} の SHA が画面の字に無い")
    if {n for n in NA if any(YS.get(f) != v for f, v in (ob["runs"][n].get("sha256") or {}).items())} - set(ob["group"]["sha_differs"]): bad.append("b：sha_differs に違う走りが欠ける")
    fa = sum(q.get("sen11") == "FAIL" for q in oa["hashiri"].values()) + sum(q["go"] == "未達" for q in oa["tani"].values()); fb = len(ob["group"]["fails"])
    if not len(oa["FAIL"]) == fa == fb: bad.append(f"FAIL の数：a {len(oa['FAIL'])}（札 {fa}）、b {fb}")
    if fa and df and not any("Y と同じ走りだけ" in c for c in oa["chui"]): bad.append("a：Y の走りだけの単位の FAIL の 1 行が無い")
    NA_.append((what, bad)); bad and print(f"      並べ方：{bad}"); return bad
def ver(what, kw, want=None, kind="版"):
    case(kind, what, kw, want); r = hon({**ZEN, **kw}); narabe(what, r[4], r[5])
sx = lambda d: (lambda L: L[0]["head"]["sha256"].update(d)); sp = lambda *k: (lambda L: [L[0]["head"]["sha256"].pop(x) for x in k] and None); INVs = lambda ns: {n: "INVALID" for n in ns}
for n in ("W_l_24_1", "W_l_36_1", "W_l_48_2_240", "W_l_48_3"): ver(f"1 本だけ（{n}）run980.py が違う、ほかは内", ippon(n, f=sx({"run980.py": X1})), {n: "INVALID", G: TS})
for f in YS: ver(f"1 本だけ {f} が違う", ippon(N60, f=sx({f: X1})), {N60: "INVALID", "1:1": "INVALID", "1:2": "内", G: TS})
AL = lambda m: {k: v for n in NA for k, v in ippon(n, f=sx(m(n)) if m(n) else None).items()}
ver("全部が Y と違い、そろう（kotei980.json と run980.py）", AL(lambda n: {"run980.py": X1, "kotei980.json": X2}), INVs(NA) | {G: TS})
ver("全部が Y と違い、そろう（stop.py だけ）", AL(lambda n: {"stop.py": X1}), INVs(NA) | {G: TS})
ver("半々：格子・位置 1 の側が Y、ほか 7 本が別の値", AL(lambda n: {} if NA.index(n) % 2 else {"run980.py": X1}), INVs(NA[::2]) | {G: TS})
ver("半々：どちらも Y と違う 2 つ", AL(lambda n: {"run980.py": X1 if NA.index(n) % 2 else X2}), INVs(NA) | {G: TS})
ver("3 つに割れる（Y・別・別）", AL(lambda n: [{}, {"run980.py": X1}, {"run980.py": X2}][NA.index(n) % 3]), INVs([n for i, n in enumerate(NA) if i % 3]) | {G: TS})
ver("13 本が同じ別の値、1 本だけが Y（多数が Y と違う）", AL(lambda n: {} if n == "W_l_48_1" else {"run980.py": X1}), INVs([n for n in NA if n != "W_l_48_1"]) | {"W_l_48_1": "内", G: TS})
ver("違うファイルが走りごとに別", {**ippon(N60, f=sx({"kn980.py": X1})), **ippon("W_l_48_2", f=sx({"theta.py": X2}))}, INVs([N60, "W_l_48_2"]) | {G: TS})
al2 = lambda p, d, b, m, F=1e-8: {n: ippon(n, yon(d, b)[STEP(n)], F, f=sx(m(n)) if m(n) else None)[n] for n in D6 if K.bunkai(n)[1] == p}; no = lambda n: {}; yes = lambda n: {"run980.py": X1}
ver("版の違い（位置 1 の 60 歩）と、Y の走りだけの単位（位置 2）の線 10t の外", {**ippon(N60, f=sx({"run980.py": X1})), **al2("2", SOTO, None, no)}, {N60: "INVALID", "2:1": "FAIL 行 6", G: TS})
ver("版の違いと、Y の走りの線 11 の外", {**ippon(N60, f=sx({"run980.py": X1})), **al2("2", (1.6e-4, 4e-5, 1e-5), nami(.001), no)}, {"W_l_48_2": "FAIL 行 4", G: TS})
ver("違う版の走りだけが、線 10t の外（位置 1 の 4 本）", al2("1", SOTO, None, yes), {"1:1": "INVALID", "1:2": "INVALID", G: TS})
ver("違う版の走りだけが、線 11 の外", ippon("W_l_48_1", nami(.001), f=sx({"run980.py": X1})), {"W_l_48_1": "INVALID", G: TS})
ver("同じ位置：60 歩だけ違う版、Δ2/Δ3（Y の 3 本）が外", {n: ippon(n, yon((1.6e-4, 3.2e-5, 1e-5))[STEP(n)], f=sx({"run980.py": X1}) if n == N60 else None)[n] for n in D6 if K.bunkai(n)[1] == "1"}, {"1:1": "INVALID", "1:2": "FAIL 行 6", G: TS})
ver("全部が Y と違い、線 10t と線 11 の外が在る", {**AL(yes), **al2("2", SOTO, nami(.001), yes)}, INVs(NA) | {"2:1": "INVALID", G: TS})
ver("版の違いと、別の走りの粘性の違い、Y の走りだけの FAIL", {**ippon(N60, f=sx({"run980.py": X1})), **ippon("W_l_48_3_60", f=hd(muL=.02)), **al2("2", SOTO, None, no)}, {G: TS, "2:1": "FAIL 行 6"}, "壊")
ver("版の違いと、別の走りの ten の違い", {**ippon(N60, f=sx({"run980.py": X1})), **ippon("W_l_48_3_60", f=hd(ten=64))}, {G: TS}, "壊")
ver("版の違いと、別の走りの died", {**ippon(N60, f=sx({"run980.py": X1})), **ippon("W_l_48_3_60", **shinu(9))}, {N60: "INVALID", "W_l_48_3_60": "INVALID", G: TS})
ver("版の違いと、別の走りが途中で切れた", {**ippon(N60, f=sx({"run980.py": X1})), **ippon("W_l_48_3_60", **kire(20))}, {"W_l_48_3_60": "NOT RUN", G: TS})
ver("版の違う走り自身が died", ippon(N60, f=tsu(sx({"run980.py": X1}), shinu(9)["f"]), g=shinu(9)["g"]), {N60: "INVALID", G: TS})
ver("版の違う走り自身が途中で切れた（done も died も無い）", ippon(N60, f=tsu(sx({"run980.py": X1}), kiru), g=g20), {N60: "INVALID", G: TS})
ver("版の違う走り自身が paused で終わる", ippon(N60, f=tsu(sx({"run980.py": X1}), lambda L: L[:23] + [dict(paused=20, secs=1.)]), g=g20), {N60: "INVALID", G: TS})
ver("版の違う走り自身が paused・resumed の後に済む", ippon(N60, f=tsu(sx({"run980.py": X1}), lambda L: L[:23] + [dict(paused=20, secs=1.), dict(resumed=20)] + L[23:])), {N60: "INVALID", G: TS})
ver("版の違う走りの床が大きい（6e-6）：入れると単位の語が替わる", {**ichi("1"), **ippon(N60, F=6e-6, f=sx({"run980.py": X1}))}, {"1:1": "INVALID", "1:2": "付けない", G: TS})
ver("版の違いと、別の位置の行 2", {**ippon(N60, f=sx({"run980.py": X1})), **ichi("2", b=a0(nami(), 2e-3))}, {"W_l_48_2": "行 2", G: TS})
case("正", "paused の行が無く resumed（殺された後に続けた）、最後まで済む", ippon(N60, f=lambda L: L[:23] + [dict(resumed=20)] + L[23:]), {N60: "記録", G: HK})
case("正", "2 度止まって 2 度続けた", ippon("W_l_48_2_120", f=lambda L: L[:13] + [dict(paused=10, secs=1.), dict(resumed=10)] + L[13:33] + [dict(resumed=30)] + L[33:]), {"W_l_48_2_120": "記録", G: HK})
print("## 17 ファイルの欄の欠け（run980.py は 17 個を 1 度に書くので、書き得ない）")
for f in YS: ver(f"欠け：頭の sha256 に {f} が無い（1 本だけ）", ippon(N60, f=sp(f)), {N60: "INVALID"}, "壊")
for f in ("run980.py", "kn980.py", "kotei980.json"): ver(f"欠け：14 本の全部で {f} が無い", {k: v for n in NA for k, v in ippon(n, f=sp(f)).items()}, None, "壊")
for f in ("run980.py", "kn980.py"): ver(f"欠け：{f} が無い走りが在り、Y の走りだけの単位に FAIL", {**ippon(N60, f=sp(f)), **al2("2", SOTO, None, no)}, {"2:1": "FAIL 行 6"}, "壊")
ver("欠け：sha256 の欄ごと無い", ippon(N60, f=hn("sha256")), {N60: "INVALID"}, "壊"); ver("欠け：sha256 が空の {}", ippon(N60, f=hd(sha256={})), {N60: "INVALID"}, "壊")
ver("欠け：sha256 が null", ippon(N60, f=hd(sha256=None)), {N60: "INVALID"}, "壊"); ver("run980.py の値が null", ippon(N60, f=sx({"run980.py": None})), {N60: "INVALID"}, "壊")
ver("知らない名が 1 つ多い", ippon(N60, f=sx({"foo.py": X1})), None, "壊"); ver("欠けと違いが同じ走りに在る", ippon(N60, f=tsu(sp("kn980.py"), sx({"run980.py": X1}))), {N60: "INVALID", G: TS}, "壊")
print("## 歩の記録と died の間で殺された形（最後の歩の行だけが悪い。書き得る）")
for q, v in (("area", NAN), ("u_rho", NAN), ("E", NAN), ("umax_L", NAN), ("bad_w", 1e-9), ("cells", [1, 0])): case("窓", f"最後の歩の行の {q} が {v}、done も died も無い", ippon(N60, f=tsu(wo((q,), v, 20), kiru), g=g20))
for q, v in (("bad_w", 1e-9), ("area", NAN)): case("窓", f"  同じ {q} の行の後に resumed で続け、done", ippon(N60, f=tsu(wo((q,), v, 20), lambda L: L[:23] + [dict(resumed=20)] + L[23:])))
print("## でたらめな版の混ぜ（本物の形の記録を読ませた物の組み合わせ。答えは別に書いた決めと照らす）")
VAR = {}; TO = {"済": (None, None), "切": (kiru, g20), "死": (shinu(9)["f"], shinu(9)["g"])}; IV = "INVALID"
for p in "123":
    for so in (0, 1):
        for n in [m for m in D6 if K.bunkai(m)[1] == p] + (NA[:2] if p == "1" else []):
            a = yon(SOTO, nami(.001))[STEP(n)] if so and n in D6 else BASE[n]
            for vi, d in enumerate(({}, {"run980.py": X1}, {"run980.py": X2, "kn980.py": X3})):
                for tn, (f1, g1) in TO.items():
                    if (vi, tn) in ((2, "切"), (2, "死")): continue
                    VAR[n, so, vi, tn] = ippon(n, a, f=tsu(sx(d), *([f1] if f1 else [])), g=g1)[n]
RM_ = np.random.default_rng(8174); KM = dict(kazu=0, ware=0, ware_kire=0, chigau_a=0, chigau_b=0, narabe=0, go=collections.Counter()); REI = []
for i in range(800):
    so = {p: int(RM_.random() < .35) for p in "123"}; pv = [(1, 0, 0), (.93, .07, 0), (.5, .5, 0), (0, 1, 0), (0, .5, .5), (.07, .93, 0), (.8, .1, .1)][RM_.integers(7)]; Q = {}; S = {}
    for n in NA: S[n] = (so[n[7]] if n in D6 else 0, int(RM_.choice(3, p=pv)), str(RM_.choice(["済", "切", "死"], p=[.94, .03, .03]))); S[n] = (S[n][0], S[n][1], "済" if S[n][1] == 2 else S[n][2]); Q[n] = VAR[(n, *S[n])]
    x, y, px, py, oa, ob = hon(Q); w = {}
    for n in NA: s, v, u = S[n]; w[n] = IV if v or u == "死" else "NOT RUN" if u == "切" else ("FAIL 行 4" if s else "内") if n in B.LINE11 else "記録"
    for p in "123":
        for i_, m3 in ((1, D6_ := [m for m in D6 if K.bunkai(m)[1] == p][:3]), (2, [m for m in D6 if K.bunkai(m)[1] == p][1:])): t3 = [w[m] for m in m3]; w[f"{p}:{i_}"] = IV if IV in t3 else "NOT RUN" if "NOT RUN" in t3 else "FAIL 行 6" if so[p] and i_ == 1 else "内"
    w[G] = TS if any(S[n][1] for n in NA) else MT if any(v.startswith("FAIL") for v in w.values()) else HK
    d = {k for k in x if x[k] != y[k]}; ca = {k for k in w if x[k] != w[k]}; cb = {k for k in w if y[k] != w[k]}; KM["kazu"] += 1; KM["go"].update([w[G]]); KM["chigau_a"] += bool(ca); KM["chigau_b"] += bool(cb); KM["ware"] += bool(d); km = {n for n in NA if S[n][1] and S[n][2] == "切"}; KM["ware_kire"] += bool(d) and bool(km)
    with __import__("contextlib").redirect_stdout(__import__("io").StringIO()): KM["narabe"] += bool(narabe("乱", oa, ob))
    if d and not km or (px != py): REI.append((S, {k: (x[k], y[k], w.get(k)) for k in d}, {k: (px[k], py[k]) for k in px if px[k] != py[k]}))
print("でたらめな版の混ぜ：", KM); print(REI[:3])
