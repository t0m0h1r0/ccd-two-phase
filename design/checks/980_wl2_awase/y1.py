"""始めの速度 y1・NOT RUN の渡し方・床の S0・端から端まで。kyuu.py の頭（作る側と比べる側）をそのまま使う。作った入力だけ"""
import io, re, contextlib, itertools, os, shutil
src = open("kyuu.py").read(); exec(src[:src.index('exec(open("baai4.py")')])
P1 = [f"W_l_48_1{s}" for s in ("_60", "_120", "_240", "")]; N60 = P1[0]; MADE = {}
def ippon(name, a=None, F=1e-8, st=True, f=None, g=None):
    r = basho(); K.oku(r, DAI, name, BASE[name] if a is None else a, dual(name, F), st, f, g); v = yomu(r, name); MADE[id(v)] = f"{r}/{name}"; return {name: v}
def mk(name, y=None, f=None, g=None, a=None, post=None):
    """1 本を作って 2 本で読む。y：s_000 の y1（"drop" は欄を抜く）。g(k)：歩ごとの状態。post(d)：作った後に手を入れる"""
    def gg(k):
        q = g(k) if g else True
        if k == 0 and y is not None and q is not None:
            q = {} if q is True else dict(q); q["y1"] = None if isinstance(y, str) else np.asarray(y)
        return q
    r = basho(); K.oku(r, DAI, name, BASE[name] if a is None else a, dual(name, 1e-8), True, f, gg); post and post(f"{r}/{name}"); v = yomu(r, name); MADE[id(v)] = f"{r}/{name}"; return v
def kiru(k, died=False): return lambda L: L[:k + 3] + [dict(died=k, why="x") if died else dict(paused=k, secs=1.)]
upto = lambda k: (lambda i: True if i <= k else None)
CASES = []
def koeta(oa, ob):
    a = {(x["a"], x["b"]) for x in oa["y1_tsui"] if not x["onaji"]}; b = {(x, y) for x, y, d in ob["group"]["y1_diff"] if not d <= B.Y1_WIDTH}; return a, b
def cs(kind, what, kw, want=None, show=False):
    Q = {**ZEN, **kw}; x, y, px, py, oa, ob = hon(Q); d = {k: (x[k], y[k]) for k in x if x[k] != y[k]}; ka, kb = koeta(oa, ob)
    if ka != kb: d["超えた対"] = (sorted(ka - kb), sorted(kb - ka))
    e = {k: (px[k], py[k]) for k in px if px[k] != py[k]}
    CASES.append((kind, what, bool(d)))
    print(f"{'割' if d else '同'} {len(CASES):3d} [{kind}] {what}  超えた対 a {len(ka)}・b {len(kb)}、(イ)・G4 {x['(イ)・G4']}｜{y['(イ)・G4']}" + "".join(f"\n      {k}：a {v[0]}／b {v[1]}" for k, v in d.items()) + (f"\n      読めた量だけの違い {e}" if e else ""))
    if d or show:
        for n in kw:
            if x[n] != y[n] or show: print(f"      訳 {n}：a {x[n]} {oa['hashiri'][n]['wake'][:2]}／b {y[n]} {ob['runs'][n]['why'][:2]}")
    if want is not None and (bool(ka) != want): print("      期待（超えるか）と違う：", want)
def yon4(vals, **kw): return {n: (mk(n, v, **kw.get(n, {})) if v is not None or n in kw else ZEN[n]) for n, v in zip(P1, vals)}
def one(v, base, i=0): vals = [base]*4; vals[i] = v; return yon4(vals)
Z = np.zeros(4); H = np.array([.5, -.3, .1, 0.]); F5 = np.array([5., -3., 1., 0.]); BIG = np.array([1000., -3., 1., 0.])
def add(v, d, j=3): w = v.copy(); w[j] += d; return w
print("## y1：バイト同じ・幅の内と外・ちょうど")
cs("y", "4 本とも同じ（0 でない）", yon4([F5]*4), want=False)
w = F5.copy(); w[0] = np.nextafter(5., 6.); cs("y", "1 本だけ 1 ulp 違う", one(w, F5), want=False)
cs("y", "max<1、差 .999e-10（内）", one(add(H, .999e-10), H), want=False); cs("y", "max<1、差 1.001e-10（外）", one(add(H, 1.001e-10), H), want=True)
cs("y", "ちょうど 1e-10（0 の成分）", one(add(Z, 1e-10), Z), want=False); cs("y", "1e-10 の次の数", one(add(Z, np.nextafter(1e-10, 1)), Z), want=True)
cs("y", "max 5、差 4.999e-10（内）", one(add(F5, 4.999e-10), F5), want=False); cs("y", "max 5、差 5.001e-10（外）", one(add(F5, 5.001e-10), F5), want=True)
cs("y", "max 1000、差 .999e-7（内）", one(add(BIG, .999e-7), BIG), want=False); cs("y", "max 1000、差 1.001e-7（外）", one(add(BIG, 1.001e-7), BIG), want=True)
cs("y", "3 本が基、2 本が ±.6e-10（基とは内、互いは外）", yon4([add(Z, .6e-10), add(Z, -.6e-10), None, None]), want=True)
for i in range(4): cs("y", f"外れる 1 本を替える（{P1[i]}）", one(add(F5, 1e-6), F5, i), want=True)
cs("y", "2 本ずつに割れる", yon4([add(F5, 1e-6)]*2 + [F5]*2), want=True)
print("## 分母の取り方で割れる境（a は対の大きい方、b は小さい方）")
M = 2.**20; bb = np.array([M, 0.]); d0 = 1e-10*M + .5e-14; aa = np.array([M + 1e-4, d0])
cs("分母", "max|y1| = 2^20 の対で、差が 2 つの分母の間（作り物。窓の幅は相対 1e-10）", one(aa, bb), show=False)
cs("分母", "同じ対で、差が窓の下", one(np.array([M + 1e-4, 1e-10*M - 1e-14]), bb)); cs("分母", "同じ対で、差が窓の上", one(np.array([M + 1e-4, 1e-10*(M + 1e-4) + 1e-14]), bb))
print("## NaN・無限・形・型・欄の欠け")
nan = add(Z, float("nan")); neg = add(Z, -float("nan")); inf = add(Z, float("inf"))
cs("形", "4 本とも同じ NaN", yon4([nan]*4), want=False); cs("形", "1 本だけ NaN", one(nan, Z), want=True); cs("形", "1 本だけ符号の違う NaN（3 本は NaN）", one(neg, nan), want=True)
cs("形", "4 本とも同じ無限", yon4([inf]*4), want=False); cs("形", "1 本だけ無限", one(inf, Z), want=True)
cs("形", "長さが違う（1 本が 5）", one(np.zeros(5), Z), want=True); cs("形", "形が違いバイトは同じ（2×2）", one(np.zeros((2, 2)), Z), want=True)
cs("形", "float32 で同じ値（1 本）", one(Z.astype(np.float32), Z)); cs("形", "整数の型（1 本）", one(Z.astype(int), Z)); cs("形", "長さ 0（1 本）", one(np.zeros(0), Z))
cs("欠", "done の走りに y1 が無い（格子 48）", {N60: mk(N60, "drop")}); cs("欠", "done の走りに y1 が無い（格子 24）", {"W_l_24_1": mk("W_l_24_1", "drop")})
cs("欠", "4 本とも y1 が無い", {n: mk(n, "drop") for n in P1}); cs("欠", "途中で切れた走りに y1 が無い", {N60: mk(N60, "drop", kiru(20), upto(20))}); cs("欠", "died の走りに y1 が無い", {N60: mk(N60, "drop", kiru(20, True), upto(20))})
def kowasu(d): os.remove(d + "/s_000.npz"); open(d + "/s_000.npz", "wb").write(b"x")
cs("欠", "s_000 が読めない（done）", {N60: mk(N60, post=kowasu)}); cs("欠", "s_000 が読めない（途中）", {N60: mk(N60, f=kiru(20), g=upto(20), post=kowasu)})
print("## 外れる y1 の走りの終わり方・記録の形（外れは 1e-6）")
O = add(Z, 1e-6); IN = add(Z, .5e-10)
def atamadake(d):
    L = open(d + "/log").readlines()[:2]; open(d + "/log", "w").write("".join(L))
def karalog(d): open(d + "/log", "w").close()
def logless(d): os.remove(d + "/log")
def kakikake(d):
    L = open(d + "/log").readlines(); open(d + "/log", "w").write(L[0][:200])
def atama2(L): return L[:2] + [L[0], L[1]] + L[2:]
TR = dict(f=kiru(20), g=upto(20)); DI = dict(f=kiru(20, True), g=upto(20)); S0only = upto(0)
kata = [("done", {}), ("途中で切れた（paused）", TR), ("途中で切れた（paused の行なし）", dict(f=lambda L: L[:23], g=upto(20))), ("died", DI),
        ("頭と lines と s_000 だけ（歩 0 の行の前で殺された）", dict(g=S0only, post=atamadake)), ("歩 0 の行の前で殺され、続けた（頭が 2 つ）", dict(f=atama2)),
        ("版が違う、done", dict(f=lambda L: L[0]["head"]["sha256"].update({"run980.py": "1"*64}))), ("版が違う、途中で切れた", dict(f=lambda L: L[0]["head"]["sha256"].update({"run980.py": "1"*64}) or kiru(20)(L), g=upto(20))),
        ("粘性の違い、途中で切れた", dict(f=lambda L: L[0]["head"].update(muL=.02) or kiru(20)(L), g=upto(20))), ("壊れた行（歩 5）、done", dict(f=lambda L: L[:7] + [json.dumps(L[7], default=float)[:300] + "\n"] + L[8:]))]
for tt, kw in kata: cs("終", "y1 が外の走りが " + tt, {N60: mk(N60, O, **kw)}, show=False)
for tt, kw in kata[1:5]: cs("終", "y1 が幅の内の走りが " + tt, {N60: mk(N60, IN, **kw)})
for tt, kw in [("log が空で s_000 が在る（書き手は書き得ない）", dict(g=S0only, post=karalog)), ("log が無く s_000 だけ在る（書き得ない）", dict(g=S0only, post=logless)), ("頭の行が書きかけで s_000 が在る（書き得ない）", dict(g=S0only, post=kakikake))]:
    cs("書不", "y1 が外の走りが " + tt, {N60: mk(N60, O, **kw)})
def nanimo(d):
    for f in os.listdir(d): os.remove(d + "/" + f)
NAI = mk(N60, g=lambda i: None, post=nanimo); KARA = mk(N60, g=lambda i: None, post=karalog)
cs("終", "始めていない走り（空の置き場）と、同じ位置の外れ", {N60: NAI, P1[1]: mk(P1[1], O)}); cs("終", "log が空・s_000 なし（始まってすぐ殺された）と、同じ位置の外れ", {N60: KARA, P1[1]: mk(P1[1], O)})
print("## ほかの札との並び")
def a0(a, off): b = np.array(a, float).copy(); b[0] += off; return b
FAIL2 = ichi("2", (4e-5*3.2, 4e-5, 1e-5)); FAIL2b = ichi("2", (4e-5*4, 3.2e-5, 1e-5))
OUT1 = {N60: mk(N60, O)}
cs("並", "y1 の外れ＋位置 2 に線 10t の外", {**FAIL2b, **OUT1}); cs("並", "y1 の外れ＋位置 2 に線 11 の外", {**ichi("2", b=nami(2e-3, 0)), **OUT1}); cs("並", "y1 の外れ＋同じ位置の単位が外", {**ichi("1", (4e-5*4, 3.2e-5, 1e-5)), **OUT1})
cs("並", "y1 の外れ＋別の位置の版の違い", {**OUT1, "W_l_48_2_60": mk("W_l_48_2_60", f=lambda L: L[0]["head"]["sha256"].update({"run980.py": "1"*64}))})
cs("並", "y1 の外れ＋別の位置の粘性の違い", {**OUT1, "W_l_48_2_60": mk("W_l_48_2_60", f=lambda L: L[0]["head"].update(muL=.02))})
cs("並", "y1 の外れ＋別の位置の ten の違い", {**OUT1, "W_l_48_2_60": mk("W_l_48_2_60", f=lambda L: L[0]["head"].update(ten=64))})
cs("並", "位置 1 と 2 の両方で y1 の外れ", {**OUT1, "W_l_48_2_60": mk("W_l_48_2_60", O)})
def c1ulp(name, **kw):
    s = K.joutai(DAI, name, BASE[name])[0]
    with np.load(f"{s}/s_000.npz") as z: c = z["c1"].copy()
    c[0] = complex(np.nextafter(c[0].real, 1), c[0].imag); h = hashlib.sha256(c.tobytes()).hexdigest()
    return mk(name, kw.get("y"), lambda L: L[0]["head"].update(start_sha256=h), lambda k: dict(c1=c) if k == 0 else True)
import hashlib
cs("並", "始めの曲線の SHA の違い＋y1 の外れ（同じ走り）", {N60: c1ulp(N60, y=O)}); cs("並", "始めの曲線の SHA の違いと y1 の外れ（別の位置）", {N60: c1ulp(N60), "W_l_48_2_60": mk("W_l_48_2_60", O)})
cs("並", "24 と 36 の y1 が互いに違う（対が無い）", {"W_l_24_1": mk("W_l_24_1", add(Z, 1.)), "W_l_36_1": mk("W_l_36_1", add(Z, 2.))}, want=False)
print("## でたらめな混ぜ（y1・版・始めの曲線・died・切れ・始めていない・線の外）")
pool = {}
for n in D6:
    pool[n] = [ZEN[n], mk(n, IN), mk(n, O), mk(n, f=lambda L: L[0]["head"]["sha256"].update({"kn980.py": "1"*64})), c1ulp(n), mk(n, **DI), mk(n, **TR), mk(n, g=lambda i: None, post=nanimo), mk(n, g=S0only, post=atamadake), mk(n, O, **TR), mk(n, a=a0(BASE[n], 2e-3)), mk(n, a=BASE[n] + 3e-4*U1)]
R_ = np.random.default_rng(9802); N = dict(kazu=0, ware=0, tsui=0); GO = collections.Counter(); ex = []
for i in range(1500):
    p = R_.choice([0., .02, .08]); Q = {**ZEN}
    for n in D6:
        if R_.random() < p*2: Q[n] = pool[n][R_.integers(1, 12)]
    x, y, px, py, oa, ob = hon(Q); d = {k: (x[k], y[k]) for k in x if x[k] != y[k]}; ka, kb = koeta(oa, ob); N["kazu"] += 1; N["ware"] += bool(d); N["tsui"] += ka != kb; GO[x["(イ)・G4"].split("・")[0]] += 1; d and len(ex) < 3 and ex.append(d)
print("でたらめ：", N, dict(GO), ex)
import collections
print("y1 の場合の数：", dict(collections.Counter((k, w) for k, _, w in CASES)))

print("## 床の S0")
def s0(n="S0_l_48_1", **kw): return K.oku_s0(basho(), n, **kw)
for tt, n, kw in [("正しい 48（done の行なし）", "S0_l_48_1", {}), ("正しい 24", "S0_l_24_1", {}), ("done", "S0_l_48_1", dict(f=lambda L: L + [dict(done=True)])), ("時刻 .375 の後で died", "S0_l_48_1", dict(f=lambda L: L[:1003] + [dict(died=1001, why="x")])),
    ("時刻 .375 の後で paused", "S0_l_48_1", dict(f=lambda L: L[:1003] + [dict(paused=1000)])), ("時刻 .375 の前で died", "S0_l_48_1", dict(f=lambda L: L[:303] + [dict(died=301, why="x")])), ("時刻 .375 の後で切れた", "S0_l_48_1", dict(M=1000)),
    ("24 が .375 の前で切れた", "S0_l_24_1", dict(M=100))]:
    d = s0(n, **kw); o = []
    for f in (A.yomu_s0, B.load_s0):
        try: o.append(f"使う {f(d)[1]:.3e}")
        except (SystemExit, Exception) as e: o.append("止まる")
    print(f"  {'同' if o[0] == o[1] else '割'} {tt}：a {o[0]}｜b {o[1]}")

print("## 端から端まで（2 本の入口の命令）")
S0D2 = s0(); DB = KI + "/design/checks/980_dai"; CR = KI + "/crest/step"; O_ = OKI + "/oa.json"
def yobu(f, *a):
    b = io.StringIO()
    with contextlib.redirect_stdout(b):
        try: c = f(list(a))
        except SystemExit as e: c = "止まる：" + str(e.code)[:90]
        except Exception as e: c = "倒れた " + type(e).__name__ + ": " + str(e)[:200]
    return c, b.getvalue()
def root(rep, nuku=()):
    r = basho()
    for n in NA:
        if n in nuku: continue
        os.symlink(MADE[id(rep[n])] if n in rep else f"{ROOTJ}/{n}", f"{r}/{n}")
    return r
def both(t, rep={}, nuku=(), kime=None, notrun=(), s0d=S0D2):
    r = root(rep, nuku); os.path.exists(O_) and os.remove(O_)
    a = yobu(W.main, r, "--hiraku", "--ki", KI, "--s0", s0d, "--out", O_, *(["--kime", kime] if kime else [])); oa = json.load(open(O_)) if a[0] == 0 else None
    b = yobu(B.main, r, "--dai", DB, "--crest", CR, "--open", K.HYOU, "--s0", s0d, *(["--notrun", *notrun] if notrun else [])); ob = json.loads(b[1]) if b[0] == 0 else None
    sa_ = "出さない（" + str(a[0]) + "）" if oa is None else f"kumi {oa['kumi'][:40]}、(イ) {oa['i'][:12]}、" + str(dict(collections.Counter(q['fuda'] for q in oa['hashiri'].values())))
    sb_ = "出さない（" + str(b[0]) + " " + b[1].strip()[:90] + "）" if ob is None else f"(イ) {ob['group']['i'][:12]}、文 {'sentence' in ob['group']}、" + str(dict(collections.Counter(q['label'] for q in ob['runs'].values())))
    print(f"  {t}\n    a：{sa_}\n    b：{sb_}")
both("壊れていない 14 本"); both("y1 の外れ 1 本", OUT1); both("y1 の外れと位置 2 の単位の外", {**FAIL2b, **OUT1}); both("y1 が全部 NaN（位置 1）", yon4([nan]*4)); both("y1 の長さ違い", one(np.zeros(5), Z))
m2 = ("W_l_48_3_60", "W_l_48_3")
both("2 本が無い、番号も --notrun も無い", nuku=m2); both("2 本が無い、番号と全部の名", nuku=m2, kime="1234567", notrun=m2); both("2 本が無い、番号は在り名は 1 本", nuku=m2, kime="1234567", notrun=m2[:1]); both("2 本が無い、5 桁の番号と全部の名", nuku=m2, kime="12345", notrun=m2)
both("全部済み、番号と、済んだ走りの名を渡す", kime="1234567", notrun=m2)
TRO = {N60: mk(N60, O, **TR)}
both("y1 の外の走りが途中で切れた、番号も --notrun も無い", TRO); both("同、番号と名を渡す", TRO, kime="1234567", notrun=(N60,))
TRI = {N60: mk(N60, IN, **TR)}; both("y1 が内の走りが途中で切れた、渡さない", TRI)
for tt, rep in (("y1 の外れ 1 本", OUT1), ("壊れていない", {})):
    r = root(rep)
    for name, f, args in (("a", W.main, [r, "--s0", S0D2]), ("b", B.main, [r, "--dai", DB, "--crest", CR])):
        c = yobu(f, *args); hit = [l.strip()[:150] for l in c[1].splitlines() if re.search(r"\d\.\d+e[-+]\d+", l)]
        print(f"  開かない呼び方（{tt}）{name}：符号 {c[0]}、指数の形の数の在る行 {len(hit)}" + (f"　例：{hit[0]}" if hit else ""))
r = root(OUT1); os.path.exists(O_) and os.remove(O_); a = yobu(W.main, r, "--hiraku", "--ki", KI, "--s0", S0D2, "--out", O_); print("  a の画面の、始めの状態の行：", [l[:120] for l in a[1].splitlines() if "始めの状態の SHA" in l and "必ず並べる" in l][:2])
print("偽の門だけ：", sorted(set(open(KI + "/tools/ops/calls.txt").read().split("\n")))); print(f"CPU {time.process_time() - T0:.0f} 秒")
