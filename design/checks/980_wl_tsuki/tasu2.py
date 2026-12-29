# ---------------- P 統括 8173613033 の 2・4・5 の形
TS, HK, MT = "付けない・付けない", "判定不能・判定不能", "未達・未達"; G = "(イ)・G4"
for q, v in (("ten", 64), ("hyou", "0"*64)):
    case("壊", f"組の語：頭の {q} だけが違う → 判定不能（2 の①）", ippon(N60, f=hd(**{q: v})), {N60: "INVALID", G: HK}); case("壊", f"組の語：頭の {q} が無い → 判定不能（2 の①）", ippon(N60, f=hn(q)), {N60: "INVALID", G: HK})
for q, v in (("muL", .02), ("center", [.5, .51]), ("kn", False), ("start_sha256", "0"*64)): case("壊", f"組の語：頭の {q} が違う → 付けない（2 の②・4）", ippon(N60, f=hd(**{q: v})), {N60: "INVALID", G: TS})
case("壊", "組の語：ten と muL の両方が違う", ippon(N60, f=hd(ten=64, muL=.02))); case("壊", "組の語：頭の muL が無いだけ（欠け）", ippon(N60, f=hn("muL")), {N60: "INVALID"})
nsha = lambda f, v="0"*64: (lambda L: L[0]["head"]["sha256"].update({f: v}))
case("壊", "1 本だけ頭の nami980.py の SHA が違う（4）", ippon(N60, f=nsha("nami980.py")), {N60: "INVALID", G: TS})
case("壊", "1 本だけ頭の run980.py の SHA が違う（走りの間の違い）", ippon(N60, f=nsha("run980.py"))); case("壊", "1 本だけ頭の kn980.py の SHA が無い", ippon(N60, f=lambda L: L[0]["head"]["sha256"].pop("kn980.py") and None))
al = lambda f, ns=NA: {k: v for n in ns for k, v in ippon(n, f=f).items()}
case("壊", "14 本の全部で nami980.py の SHA が同じ違う値", al(nsha("nami980.py")), {n: "INVALID" for n in NA} | {G: TS}); case("正", "14 本の全部で run980.py の SHA が同じ別の値（Y で run980.py の字が替わった形）", al(nsha("run980.py")))
case("壊", "段 1 の 2 本だけ run980.py の SHA が違う", al(nsha("run980.py"), NA[:2])); case("壊", "半分の 7 本で run980.py の SHA が違う（同数）", al(nsha("run980.py"), NA[:7]))
case("壊", "設定の違う走りを使う単位が外、ほかは内：FAIL に数えず、語を付けない", {**ichi("1", (3.2*4e-5, 4e-5, 1e-5)), **ippon(N60, yon((3.2*4e-5, 4e-5, 1e-5))[60], f=hd(muL=.02))}, {N60: "INVALID", "1:1": "INVALID", G: TS})
case("壊", "設定の違う走りが在り、正しい走りだけの単位が外：未達", {**ippon(N60, f=hd(muL=.02)), **ichi("2", (3.2*4e-5, 4e-5, 1e-5))}, {"2:1": "FAIL 行 6", G: MT})
case("壊", "ten の違う走りが在り、正しい走りだけの単位が外：未達", {**ippon(N60, f=hd(ten=64)), **ichi("2", (3.2*4e-5, 4e-5, 1e-5))}, {"2:1": "FAIL 行 6", G: MT})
def yuka(d, F60): return {**ichi("1", d), **ippon(N60, yon(d)[60], F60, **shinu(59))}
case("正", "5：60 歩が 59 歩目で止まる。読める床で「内」、読めた分も入れると「間」", yuka((1.6e-4, 4e-5, 1e-5), 6e-6), {N60: "INVALID", "1:1": "INVALID", "1:2": "付けない", G: HK})
case("正", "5：読める床で「未達」、読めた分も入れると「間」", yuka((1.6e-4, 3e-5, 1e-5), 6e-6), {"1:2": "付けない", G: HK})
case("正", "5：同じ形で、ほかの位置が線 10t の外", {**yuka((1.6e-4, 3e-5, 1e-5), 6e-6), **ichi("2", (3.2*4e-5, 4e-5, 1e-5))}, {"1:2": "付けない", "2:1": "FAIL 行 6", G: MT})
case("正", "5：入れても語が替わらない（未達のまま）", yuka((1.6e-4, 2e-5, 1e-5), 2e-8), {"1:2": "FAIL 行 6", G: MT})
case("正", "5：60 歩が途中で切れた（NOT RUN）。読めた分を入れると「間」", {**ichi("1"), **ippon(N60, F=6e-5, **kire(20))}, {N60: "NOT RUN", "1:1": "NOT RUN", "1:2": "付けない"})
case("壊", "5：60 歩は設定が違い、床が大きい（6e-6）", {**ichi("1"), **ippon(N60, F=6e-6, f=hd(muL=.02))}, {"1:2": "付けない", G: TS})
case("壊", "5：60 歩は 1 歩の dual_s が NaN、ほかの歩の分で「間」", {**ichi("1"), **ippon(N60, F=6e-6, f=wo(("kn", "dual_s"), NAN))}, {"1:2": "付けない", G: HK})
case("壊", "NaN（stop.curve）：FAIL でなく INVALID → 判定不能（3）", ippon("W_l_48_1", f=wo(("stop", "curve"), NAN)), {"W_l_48_1": "INVALID", G: HK})
for q in ("umax_H", "u_rho", "E"): k1(f"壊れた行（done 在り）の中の {q} の NaN", lambda L, q=q: L[:30] + ['{"rec": {"k": 28, "%s": NaN, "ma\n' % q] + L[31:], "INVALID")
k1("lines の solve だけが式と違う（大きい）", lambda L: L[1]["lines"].update(solve=1.), "INVALID"); k1("bad_w > 0、done 無し", tsu(wo(("bad_w",), 1e-9), kiru), "NOT RUN", g20)
k1("状態の cells が 0 でない（歩 9）、done 無し", kiru, "INVALID", lambda i: (dict(cells=np.array([0, 1])) if i == 9 else True) if i <= 20 else None)
k1("頭の start_sha256 が無い", hn("start_sha256"), "INVALID"); k1("始めの曲線が頭の SHA と違う、途中で切れた", tsu(hd(start_sha256="0"*64), kiru), "INVALID", g20)
case("壊", "1 本だけ始めの状態が同じ位置のほかの 3 本と違う（頭の SHA は自分の状態と合う。a(0) の外れは線の内）", ippon(N60, a0(BASE[N60], 9e-4)))
