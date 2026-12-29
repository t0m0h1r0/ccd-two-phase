"""端から端まで（2 本の入口の命令をそのまま）、床の S0、段 1、b の直しの見込み、Infinity の欄の字の値。作った入力だけ"""
import os, sys, re, io, json, math, contextlib, collections
src = open("tsuki_wl.py").read(); exec(src[:src.index('exec(open("baai.py")')]); R1 = {}
print("## Infinity の欄：crest/step/r3o2.py の字をそのまま、相手の流れ 0 で")
L = open(KI + "/crest/step/r3o2.py").read(); ex = {"e_": re.search(r'o\["e_" \+ ph\] = (float\(.*?\)\)\)\));', L).group(1), "st_": re.search(r'o\["st_" \+ ph\] = (float\(.*?\)\)\)\));', L).group(1), "st11_": re.search(r'o\["st11_" \+ ph\] = (float\(.*?\)\)\)\));', L).group(1)}
for k, e in ex.items():
    q = dict(np=np, w=np.array([.4, .6]), u=np.array([.1, .2]), v=np.array([0., .3]), a1=np.zeros(2), b1=np.zeros(2))
    with np.errstate(all="ignore"): v = eval(e, q)
    print(f"  {k}L・{k}H：", json.dumps(v), "|", e)
def yobu(f, *a):
    b = io.StringIO()
    with contextlib.redirect_stdout(b):
        try: c = f(list(a))
        except SystemExit as e: c = str(e.code)[:110]
        except Exception as e: c = "倒れた " + type(e).__name__ + ": " + str(e)[:110]
    return c, b.getvalue()
DB = KI + "/design/checks/980_dai"; CR = KI + "/crest/step"; O = OKI + "/oa.json"
def both(root, s0, dan=2, notrun=()):
    a = yobu(A.main, root, "--dan", str(dan), "--hiraku", "--ki", KI, "--out", O, *(["--s0", s0] if s0 and dan == 2 else []), *(["--kime", "8170934305"] if notrun and dan == 2 else [])); oa = json.load(open(O)) if a[0] == 0 else None
    b = yobu(B.main, root, "--dai", DB, "--crest", CR, "--open", K.HYOU, *(["--s0", s0] if s0 else []), *(["--notrun", *notrun] if notrun else [])); ob = json.loads(b[1]) if b[0] == 0 else None
    os.path.exists(O) and os.remove(O); return a, b, oa, ob
def mijika(oa, ob): return ("a " + (f"{oa['kumi']}、(イ) {oa['i']}、" + str(dict(collections.Counter(q['fuda'] for q in oa['hashiri'].values()))) if oa else "出さない")) + "｜b " + ((f"(イ) {ob['group']['i']}、文 {'sentence' in ob['group']}、" + str(dict(collections.Counter(q['label'] for q in ob['runs'].values())))) if ob else "出さない")
print("## 端から端まで（入口の命令）")
for nm, r in (("実の記録の形、全部が線の内", ROOTJ), ("st_* を抜いた形、同じ", ROOTN)): a, b, oa, ob = both(r, S0D); print(f"  {nm}：{mijika(oa, ob)}　{a[0] if a[0] else ''}{b[0] if b[0] else ''}")
sa("a", oa["hashiri"]["W_l_48_1"]["a"], ob["runs"]["W_l_48_1"]["a"]); print("  偽の門だけが呼ばれた：", set(open(KI + "/tools/ops/calls.txt").read().split("\n")))
r1 = basho(); [os.symlink(f"{ROOTN}/{n}", f"{r1}/{n}") for n in NA[:2]]
a, b, oa, ob = both(r1, S0D, 1, D6); print("  段 1（2 本だけ）：", mijika(oa, ob)); a, b, oa, ob = both(r1, None, 1, D6); print("  段 1、S0 を渡さない：", mijika(oa, ob), a[0], b[0], b[1].strip()[:80]); a, b, oa, ob = both(r1, S0D, 2); print("  段 2 の 12 本が無く、番号も --notrun も無い：", a[0], b[0])
a, b, oa, ob = both(r1, S0D, 2, D6); print("  同、在り：", mijika(oa, ob))
print("## 床の S0（出すか・止まるか、最大）")
NAN = math.nan; S0s = [("正しい 48", "S0_l_48_1", {}), ("正しい 24", "S0_l_24_1", {}), ("途中で切れた（時刻 .375 の後）", "S0_l_48_1", dict(M=600)), ("途中で切れた（.375 の前）", "S0_l_48_1", dict(M=300)), ("u_rho の NaN（.375 の前）", "S0_l_48_1", dict(f=lambda L: L[9]["rec"].update(u_rho=NAN))), ("u_rho の NaN（.375 の後）", "S0_l_48_1", dict(f=lambda L: L[902]["rec"].update(u_rho=NAN))), ("頭の hyou が違う", "S0_l_48_1", dict(f=lambda L: L[0]["head"].update(hyou="0"*64))), ("頭の ten が 256", "S0_l_48_1", dict(f=lambda L: L[0]["head"].update(ten=256))), ("粘性が違う", "S0_l_48_1", dict(f=lambda L: L[0]["head"].update(muL=.02))), ("歩が 1 つ欠ける（.375 の前）", "S0_l_48_1", dict(f=lambda L: L[:50] + L[51:])), ("歩が 1 つ欠ける（.375 の後）", "S0_l_48_1", dict(f=lambda L: L[:900] + L[901:])), ("滴が重い側", "S0_l_48_1", dict(f=lambda L: L[0]["head"].update(drop="h")))]
for nm, n, kw in S0s:
    d = K.oku_s0(basho(), n, **kw); o = []
    for f in (A.yomu_s0, B.load_s0):
        try: o.append(f(d))
        except (SystemExit, Exception) as e: o.append("止まる：" + (str(e.code) if isinstance(e, SystemExit) else f"{type(e).__name__} {e}")[-60:])
    print(f"  {'同' if o[0] == o[1] or all(isinstance(x, str) for x in o) else '割'} {nm}：a {o[0]}｜b {o[1]}")
print("## b の直しの見込み（写しの中の値だけを、流している間だけ替えた。ファイルは替えていない）：RECORD_ONLY に st_*・st11_* の 4 つを足す")
B.RECORD_ONLY += ("st_L", "st_H", "st11_L", "st11_H"); q = {n: yomu(ROOTJ, n) for n in NA}; x, y, *_ = hon(q); print("  正しい 14 本、実の記録の形：割れ", {k: (x[k], y[k]) for k in x if x[k] != y[k]}, "note の数", len(q["W_l_48_1"][1]["note"]))
q = ippon("W_l_48_1_60", st=True, f=lambda L: L[:20] + [json.dumps(L[20])[:700]], g=lambda i: True if i <= 17 else None); print("  書きかけの行（前半に e_L の Infinity）で切れた：a", q["W_l_48_1_60"][0]["fuda"], "b", q["W_l_48_1_60"][1]["state"], q["W_l_48_1_60"][1]["why"])
print("## 読める走りだけの、Δ・F・両端の差"); SA.clear()
for F in (1e-8, 1e-6, 5e-6): hon({**ZEN, **ichi("1", F=F), **ichi("2", (2e-4, 5e-5, 1.2e-5), nami(2e-4, 5e-3), F), **ichi("3", (3e-4, 9e-5, 3e-5), nami(-1e-4, 2e-3), F)})
hon(ZEN, 1e-4); print("  ", {k: f"{v:.1e}" for k, v in SA.items()}, "割る数", A.WARU, "表の .80836 ε との割合の差", f"{A.WARU/(.80836*.02) - 1:.1e}", "線の数（a, b）", A.SEN_OMEGA == B.FREQ_MAX, A.SEN_GENSUI == B.DECAY_MAX, A.SEN_GENSUI - B.DECAY_MAX)
