# ---------------- 4 回目：始めの状態の SHA（8184284558・8184337067）、died の前に殺された形。「環」＝ 数値の道具か機械が替わった時だけ書き得る
P1 = [n for n in D6 if K.bunkai(n)[1] == "1"]; P2 = [n for n in D6 if K.bunkai(n)[1] == "2"]; ZERO = "0"*64; I1 = INVs(P1); HJN = []
def narabeH(what, r):
    """始めの状態が違う時に、違った SHA の値と、どの走りかが、2 本とも並ぶか"""
    oa, ob = r[4], r[5]; bad = []; hs = {h for v in oa["hajime_wakare"].values() for h in v}; tb = " ".join(t for v in ob["group"]["sha_differs"].values() for t in v)
    for v in oa["hajime_wakare"].values():
        for h, ms in v.items():
            if h not in tb: bad.append(f"b に {h[:8]} が無い")
            if not any(h in c and ms[0].split()[0] in c for c in oa["chui"]): bad.append(f"a の画面に {h[:8]} が無い")
    if bool(hs) != ("始めの状態" in tb): bad.append(f"違いを見た・見ない：a {bool(hs)}、b {'始めの状態' in tb}")
    HJN.append((what, bad)); bad and print(f"      並べ方（始めの状態）：{bad}")
def haj(kind, what, kw, want=None): case(kind, what, kw, want); narabeH(what, hon({**ZEN, **kw}))
kawari = lambda n, d=1e-15: a0(BASE[n], BASE[n][0] - K.ANS[0] + d); P2F = lambda: al2("2", SOTO, None, no)
def c0k(v, stop=None):
    """s_000 の c1 だけを替える（頭はそのまま）。stop：その歩で切れた"""
    return lambda k: None if stop is not None and k > stop else (v if k == 0 else True)
with np.load(K.joutai(DAI, N60, BASE[N60])[0] + "/s_000.npz") as z_: C00 = z_["c1"]
C1 = C00.copy(); C1[3] = complex(np.nextafter(C1[3].real, 9), C1[3].imag); CN = C00.copy(); CN[3] = NAN; CI = C00.copy(); CI[3] = INF
print("## 始めの状態：道具か機械が替わった時の形（頭と s_000 は合う）")
haj("環", "1 本だけ違う（最後の桁）", ippon(N60, kawari(N60)), I1 | {"1:1": IV, "1:2": IV, G: TS})
haj("環", "2 本ずつに割れる", {n: ippon(n, kawari(n))[n] for n in P1[:2]}, I1 | {G: TS})
haj("環", "1 本だけ違い、位置 2 に線 10t の外", {**ippon(N60, kawari(N60)), **P2F()}, I1 | {"2:1": "FAIL 行 6", G: TS})
haj("環", "1 本だけ違い、位置 3 に線 11 の外", {**ippon(N60, kawari(N60)), **ichi("3", b=nami(.001))}, I1 | {"W_l_48_3": "FAIL 行 4", G: TS})
haj("環", "1 本だけ違い、同じ位置のほかの 3 本だけの単位が外", {n: ippon(n, a0(q, q[0] - K.ANS[0] + 1e-15) if n == N60 else q)[n] for n in P1 for q in [yon((1.6e-4, 3.2e-5, 1e-5))[STEP(n)]]}, I1 | {"1:2": IV, G: TS})
haj("環", "位置 1 の 4 本がそろって別の値（位置の中では同じ）", {n: ippon(n, kawari(n))[n] for n in P1}, {"1:1": "内", G: HK})
haj("環", "違う 1 本が途中で切れた", ippon(N60, kawari(N60), **kire(20)), I1 | {G: TS}); haj("環", "違う 1 本が died", ippon(N60, kawari(N60), **shinu(9)), I1 | {G: TS})
haj("環", "違う 1 本が paused", ippon(N60, kawari(N60), f=lambda L: L[:23] + [dict(paused=20, secs=1.)], g=g20), I1 | {G: TS})
haj("環", "違う 1 本と、同じ位置の別の 1 本が途中で切れた", {**ippon(N60, kawari(N60)), **ippon("W_l_48_1_120", **kire(20))}, I1 | {G: TS})
haj("環", "違う 1 本と、同じ位置に記録の無い（始めていない）走り", {**ippon(N60, kawari(N60)), "W_l_48_1_120": yomu(basho(), "W_l_48_1_120")}, {N60: IV, "W_l_48_1_120": "NOT RUN", "W_l_48_1": IV, G: TS})
haj("環", "違う 1 本と、同じ位置に、log が空の走り（始まってすぐ殺された。s_000 も無い）", {**ippon(N60, kawari(N60)), **ippon("W_l_48_1_120", f=lambda L: [""], g=lambda k: None)}, {N60: IV, G: TS})
haj("環", "違う 1 本と、同じ位置に、頭だけ書いた走り", {**ippon(N60, kawari(N60)), **ippon("W_l_48_1_120", f=lambda L: L[:1], g=lambda k: None)}, I1 | {G: TS})
haj("環", "違う 1 本が、頭だけ書いて切れた（s_000 も無い）", ippon(N60, kawari(N60), f=lambda L: L[:1], g=lambda k: None), I1 | {G: TS})
haj("環", "違う 1 本と、別の走りの台本の版の違い", {**ippon(N60, kawari(N60)), **ippon("W_l_48_2_60", f=sx({"run980.py": X1}))}, I1 | {"W_l_48_2_60": IV, G: TS})
haj("環", "違う 1 本と、別の位置の ten の違い", {**ippon(N60, kawari(N60)), **ippon("W_l_48_2_60", f=hd(ten=64))}, I1 | {G: TS}); haj("環", "違う 1 本と、同じ位置の粘性の違い", {**ippon(N60, kawari(N60)), **ippon("W_l_48_1_120", f=hd(muL=.02))}, I1 | {G: TS})
haj("正", "log が空の走り（始まってすぐ殺された）。ほかは正しい", ippon(N60, f=lambda L: [""], g=lambda k: None), {N60: "NOT RUN", G: HK})
print("## 始めの状態：1 本の中で、頭と s_000 が合わない（書き手は同じ値を 2 つに書くので、書き得ない）")
for n in (N60, "W_l_48_1", "W_l_24_1", "W_l_36_1"):
    q = {m: IV for m in (P1 if n in D6 else [n])} | {G: TS}; haj("壊", f"頭の SHA だけ違う（{n}）", ippon(n, f=hd(start_sha256=ZERO)), q)
haj("壊", "頭だけ違い、位置 2 に線 10t の外", {**ippon(N60, f=hd(start_sha256=ZERO)), **P2F()}, I1 | {"2:1": "FAIL 行 6", G: TS})
haj("壊", "格子 24 の頭だけ違い、位置 2 に線 10t の外", {**ippon(NA[0], f=hd(start_sha256=ZERO)), **P2F()}, {NA[0]: IV, "2:1": "FAIL 行 6", G: TS})
haj("壊", "頭だけ違い、途中で切れた", ippon(N60, f=tsu(hd(start_sha256=ZERO), kiru), g=g20), I1 | {G: TS}); haj("壊", "頭だけ違い、died", ippon(N60, f=tsu(hd(start_sha256=ZERO), shinu(9)["f"]), g=shinu(9)["g"]), I1 | {G: TS})
haj("壊", "4 本の頭がそろって同じ別の値", {n: ippon(n, f=hd(start_sha256=ZERO))[n] for n in P1}, I1 | {G: TS})
for tt, v in (("1 ビット違う", C1), ("NaN", CN), ("無限", CI)):
    haj("壊", f"s_000 の曲線だけ {tt}", ippon(N60, g=c0k(dict(c1=v))), I1 | {G: TS}); haj("壊", f"  同、途中で切れた", ippon(N60, f=kiru, g=c0k(dict(c1=v), 20)), I1 | {G: TS})
haj("壊", "s_000 の NaN と、位置 2 に線 10t の外", {**ippon(N60, g=c0k(dict(c1=CN))), **P2F()}, I1 | {"2:1": "FAIL 行 6", G: TS})
haj("壊", "s_000 の点の数が違う", ippon(N60, g=c0k(dict(c1=C00[:-1]))), {N60: IV}); haj("壊", "s_000 の点の数が違う、途中で切れた", ippon(N60, f=kiru, g=c0k(dict(c1=C00[:-1]), 20)), {N60: IV})
haj("壊", "s_000 が無い", ippon(N60, g=c0k(None)), {N60: IV}); haj("壊", "s_000 が無い、途中で切れた", ippon(N60, f=kiru, g=c0k(None, 20))); haj("壊", "s_000 に c1 が無い", ippon(N60, g=c0k(dict(c1=None))), {N60: IV}); haj("壊", "s_000 に c1 が無い、途中で切れた", ippon(N60, f=kiru, g=c0k(dict(c1=None), 20)))
haj("壊", "s_000 に cells が無い", ippon(N60, g=c0k(dict(cells=None))), {N60: IV}); haj("壊", "s_000 の c1 が違い、cells も無い", ippon(N60, g=c0k(dict(c1=C1, cells=None))), {N60: IV})
haj("壊", "start_sha256 が無い（1 本）", ippon(N60, f=hn("start_sha256")), {N60: IV, G: HK}); haj("壊", "start_sha256 が無い、途中で切れた", ippon(N60, f=tsu(hn("start_sha256"), kiru), g=g20), {N60: "NOT RUN", G: HK})
haj("壊", "start_sha256 が 4 本とも無い", {n: ippon(n, f=hn("start_sha256"))[n] for n in P1}, I1 | {G: HK}); haj("壊", "start_sha256 が無く、位置 2 に線 10t の外", {**ippon(N60, f=hn("start_sha256")), **P2F()}, {N60: IV, G: MT})
haj("壊", "start_sha256 が無く、s_000 も違う", ippon(N60, f=hn("start_sha256"), g=c0k(dict(c1=C1))), I1 | {G: TS}); haj("壊", "start_sha256 が null", ippon(N60, f=hd(start_sha256=None)), {N60: IV}); haj("壊", "start_sha256 が数", ippon(N60, f=hd(start_sha256=5)), I1 | {G: TS})
haj("壊", "log が無く、s_000 だけ違う中身で在る", (lambda r: (K.oku(r, DAI, N60, BASE[N60], 1e-9, True, None, c0k(dict(c1=C1))), os.remove(f"{r}/{N60}/log"), {N60: yomu(r, N60)})[2])(basho()), {N60: "NOT RUN"})
haj("壊", "log が空で、s_000 だけ違う中身で在る", ippon(N60, f=lambda L: [""], g=c0k(dict(c1=C1), 0))); haj("壊", "頭の行だけ壊れて切れ、s_000 が違う", ippon(N60, f=lambda L: ['{"head": {"name": "W_l'], g=c0k(dict(c1=C1), 0)))
haj("壊", "頭が 2 つで、始めの状態の SHA が違う（1 つ目が正しい）", ippon(N60, f=lambda L: [L[0], dict(head=dict(L[0]["head"], start_sha256=ZERO)), *L[1:]]), {N60: IV})
print("## 歩の行と died の間で殺された形（書き得る）。書き手の died の条件：bad_w ≠ 0（NaN も）、相の面積、E・area・more の全部が有限でない")
DIED = [("area", NAN), ("area", INF), ("area", -INF), ("bad_w", 1e-9), ("bad_w", 1.), ("bad_w", NAN)]; MORE = ["E", "kin_U", "surf_U", "dG", "dw_L", "dw_H", "umax_L", "umax_H", "dumax_L", "dumax_H", "u_rho"]
for q, v in DIED:
    f1 = wo((q,), v, 20); case("窓", f"最後の行の {q} が {v}", ippon(N60, f=tsu(f1, kiru), g=g20), {N60: IV, "1:1": IV, "1:2": "内", G: HK})
    case("窓", f"  同、続く行が書きかけ（died の行の途中）", ippon(N60, f=tsu(f1, lambda L: L[:23] + ['{"di']), g=g20), {N60: IV})
    case("窓", f"  同、続けた後に、歩の行の前で切れた（resumed で終わる）", ippon(N60, f=tsu(f1, lambda L: L[:23] + [dict(resumed=20)]), g=g20)); case("窓", f"  同、続けて 5 歩歩いた後に切れた", ippon(N60, f=tsu(f1, lambda L: L[:23] + [dict(resumed=20)] + L[23:28]), g=lambda i: True if i <= 25 else None)); case("窓", f"  同、続けて done まで", ippon(N60, f=tsu(f1, lambda L: L[:23] + [dict(resumed=20)] + L[23:])), {N60: IV})
case("窓", "最後の行の bad_w > 0 と、位置 2 に線 10t の外", {**ippon(N60, f=tsu(wo(("bad_w",), 1e-9, 20), kiru), g=g20), **P2F()}, {N60: IV, "2:1": "FAIL 行 6", G: MT}); case("窓", "最後の行の area の NaN、違う版の走り", ippon(N60, f=tsu(wo(("area",), NAN, 20), sx({"run980.py": X1}), kiru), g=g20), {N60: IV, G: TS})
case("窓", "0 歩目の行の area が NaN で切れた", ippon(N60, f=tsu(wo(("area",), NAN, 0), lambda L: L[:3]), g=lambda i: True if i == 0 else None)); case("窓", "終わりの歩（60）の行の bad_w > 0、done も died も無い", ippon(N60, f=tsu(wo(("bad_w",), 1e-9, 60), lambda L: L[:-1])), {N60: IV})
for q in MORE:
    for v in (NAN, INF): case("窓", f"最後の行の {q} が {v}", ippon(N60, f=tsu(wo((q,), v, 20), kiru), g=g20), {N60: "NOT RUN"})
    case("窓", f"  {q} の NaN の行の後に続けて done まで（状態が有限なら書き得るが、起こりにくい）", ippon(N60, f=tsu(wo((q,), NAN, 20), lambda L: L[:23] + [dict(resumed=20)] + L[23:])))
case("窓", "最後の行の mass_L が NaN", ippon(N60, f=tsu(wo(("mass_L",), NAN, 20), kiru), g=g20)); case("窓", "最後の行の相の面積だけが合わない（mass_L/area − 1 = 1e-6）", ippon(N60, f=tsu(wo(("mass_L",), math.pi*K.R**2*(1 + 1e-6), 20), kiru), g=g20)); case("窓", "  同じ行の後に続けて done まで", ippon(N60, f=tsu(wo(("mass_L",), math.pi*K.R**2*(1 + 1e-6), 20), lambda L: L[:23] + [dict(resumed=20)] + L[23:])))
for p in (("kn", "dual_s"), ("stop", "theta"), ("E_step", "visc")): case("窓", f"最後の行の {'.'.join(p)} が NaN（died の条件の外）", ippon(N60, f=tsu(wo(p, NAN, 20), kiru), g=g20), {N60: IV})
print("## 続きから流す道の、ほかの形（書き得る）")
case("続", "歩 0 の行の前で殺され、続けた（頭と lines が 2 つずつ）、done まで", ippon(N60, f=lambda L: L[:2] + L)); case("続", "頭だけで殺され、続けた（頭が 2 つ）、done まで", ippon(N60, f=lambda L: L[:1] + L)); case("続", "  同、途中で切れた", ippon(N60, f=lambda L: L[:2] + L[:23], g=g20), {N60: "NOT RUN"}); case("続", "  同、died", ippon(N60, f=lambda L: L[:2] + shinu(9)["f"](L), g=shinu(9)["g"]), {N60: IV})
case("続", "終わりの歩の行の後、done の前で殺された", ippon(N60, f=lambda L: L[:-1]), {N60: "NOT RUN"}); case("続", "  同、続けて done", ippon(N60, f=lambda L: L[:-1] + [dict(resumed=60), L[-1]]), {N60: "記録", G: HK}); case("続", "resumed で終わる", ippon(N60, f=lambda L: L[:23] + [dict(resumed=20)], g=g20), {N60: "NOT RUN"}); case("続", "状態は在り、歩の行が無い所で殺された", ippon(N60, f=kiru, g=lambda i: True if i <= 21 else None), {N60: "NOT RUN"})
case("続", "頭と lines だけ（歩 0 の前で殺された）", ippon(N60, f=lambda L: L[:2], g=lambda i: None), {N60: "NOT RUN"})
print("## でたらめな混ぜ：版・始めの状態の SHA・died・切れ・線の外")
for (n, s, vi, u) in list(VAR):
    if vi == 0: f1, g1 = TO[u]; a = yon(SOTO, nami(.001))[STEP(n)] if s and n in D6 else BASE[n]; VAR[n, s, 3, u] = ippon(n, a0(a, a[0] - K.ANS[0] + 1e-12), f=f1, g=g1)[n]
KH = dict(kazu=0, ware=0, chigau_a=0, chigau_b=0, go=collections.Counter(), hajime=0); REH = []; nin = len(HJN)
for i in range(1000):
    so = {p: int(RM_.random() < .35) for p in "123"}; S = {}; pv = [(1, 0, 0, 0), (.9, .1, 0, 0), (.9, 0, 0, .1), (.8, .1, 0, .1), (.5, 0, 0, .5), (0, 0, 0, 1)][RM_.integers(6)]
    for n in NA: v = int(RM_.choice(4, p=pv)); S[n] = (so[n[7]] if n in D6 else 0, v, str(RM_.choice(["済", "切", "死"], p=[.92, .04, .04])))
    x, y, px, py, oa, ob = hon({n: VAR[(n, *S[n])] for n in NA}); w = {}; hj = {p for p in "123" if len({S[m][1] == 3 for m in D6 if m[7] == p}) > 1}
    for n in NA: s, v, u = S[n]; w[n] = IV if v in (1, 2) or u == "死" or (n in D6 and n[7] in hj) else "NOT RUN" if u == "切" else ("FAIL 行 4" if s else "内") if n in B.LINE11 else "記録"
    for p in "123":
        q = [m for m in D6 if m[7] == p]
        for i_, m3 in ((1, q[:3]), (2, q[1:])): t3 = [w[m] for m in m3]; w[f"{p}:{i_}"] = IV if IV in t3 else "NOT RUN" if "NOT RUN" in t3 else "FAIL 行 6" if so[p] and i_ == 1 else "内"
    w[G] = TS if hj or any(S[n][1] in (1, 2) for n in NA) else MT if any(v.startswith("FAIL") for v in w.values()) else HK
    d = {k for k in x if x[k] != y[k]}; ca = {k for k in w if x[k] != w[k]}; cb = {k for k in w if y[k] != w[k]}; KH["kazu"] += 1; KH["go"].update([w[G]]); KH["ware"] += bool(d); KH["chigau_a"] += bool(ca); KH["chigau_b"] += bool(cb); KH["hajime"] += bool(hj)
    with __import__("contextlib").redirect_stdout(__import__("io").StringIO()): narabeH("乱", (x, y, px, py, oa, ob))
    if d or ca or cb or px != py: REH.append((S, {k: (x[k], y[k], w.get(k)) for k in d | ca | cb}, {k: (px[k], py[k]) for k in px if px[k] != py[k]}))
print("でたらめな混ぜ（始めの状態も）：", KH, "並べ方の抜け", sum(bool(b) for _, b in HJN[nin:])); print(REH[:3])
