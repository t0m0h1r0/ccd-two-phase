"""8190287283 の 5 つ（子・丑・寅・呼び方・有限でない数）と切れ端を、段 2 の 2 本で。kyuu.py の頭をそのまま使う。作った入力だけ"""
import io, re, contextlib, itertools, os, hashlib
src = open("kyuu.py").read(); exec(src[:src.index('exec(open("baai4.py")')])
NAN, INF = float("nan"), float("inf")
def mk(name, f=None, g=None, y=None, post=None):
    def gg(k):
        q = g(k) if g else True
        if k == 0 and y is not None and q is not None: q = {} if q is True else dict(q); q["y1"] = y
        return q
    r = basho(); K.oku(r, DAI, name, BASE[name], dual(name, 1e-8), True, f, gg); post and post(f"{r}/{name}"); return f"{r}/{name}", yomu(r, name)
T = collections.Counter(); WARE = collections.defaultdict(list)
def case(kind, what, made, extra=None, want=None):
    """made：{名: (置き場, (a, b))}。札・単位・語の割れと、開く条件（名指しが要る NOT RUN）の割れ"""
    x, y, *_ = hon({**ZEN, **{n: v for n, (d, v) in made.items()}}); d = {k: (x[k], y[k]) for k in x if x[k] != y[k]}
    T[kind, "数"] += 1; T[kind, "札の割れ"] += bool(d)
    if d: WARE[kind, "札 " + json.dumps(d, ensure_ascii=False)].append(what)
    for n, (p, v) in made.items():
        an = A.hashiri(os.path.dirname(p), n, False)["fuda"] == "NOT RUN"; bn = v[1]["state"] == "NOTRUN"
        if an != bn: T[kind, "開く条件の割れ"] += 1; WARE[kind, f"名指しが要る：a {an}・b {bn}"].append(what)
        if want and (x[n] != want or y[n] != want): T[kind, "期待と違う"] += 1; WARE[kind, f"期待 {want}：a {x[n]}・b {y[n]}"].append(what)
    return x, y
def report():
    for k in dict.fromkeys(k for k, _ in T): print(f"{k}：{T[k, '数']} 場合、札の割れ {T[k, '札の割れ']}、開く条件の割れ {T[k, '開く条件の割れ']}、期待と違う {T[k, '期待と違う']}")
    for (kind, d), v in WARE.items(): print(f"  [{kind}] {d}　{len(v)} 場合　例：{v[:3]}")
def gyou_(v):
    def f(L, k):
        r = L[k + 2]["rec"]
        for q, val in v.items():
            if "." in q: a, b = q.split("."); r[a] = dict(r[a], **{b: val})
            else: r[q] = val
        if v.get("area") == "1e999": L[k + 2] = json.dumps(L[k + 2], default=float).replace('"area": "1e999"', '"area": 1e999') + "\n"
        return L
    return f
def katachi(name, v, k, u):
    M = STEP(name)
    def f(L):
        L = gyou_(v)(L, k); h = L[:k + 3]; res = [dict(resumed=k)]; nx = lambda a, b: [L[i + 2] for i in range(a, min(b, M) + 1)]
        if u == "切れ": return h
        if u == "paused": return h + [dict(paused=k, secs=1.)]
        if u == "resumed で終わる": return h + res
        if u == "続けて 5 歩で切れ": return h + res + nx(k + 1, k + 5)
        if u == "2 度続けて切れ": return h + res + nx(k + 1, k + 3) + [dict(resumed=min(k + 3, M))] + nx(k + 4, k + 6)
        if u == "続けて次の行が書きかけ": return h + res + ['{"rec": {"k": %d, "ce' % (k + 1)]
        if u == "続けて done": return h + res + L[k + 3:]
        return h + [dict(died=k, why="x")]
    end = {"続けて 5 歩で切れ": k + 5, "2 度続けて切れ": k + 6, "続けて done": M}.get(u, k)
    return f, (lambda i: True if i <= min(end, M) else None)
ATAI = [("bad_w 1e-9", dict(bad_w=1e-9)), ("bad_w 1.0", dict(bad_w=1.)), ("bad_w NaN", dict(bad_w=NAN)), ("area NaN", dict(area=NAN)), ("area inf", dict(area=INF)), ("area -inf", dict(area=-INF)), ("area 1e999", dict(area="1e999")), ("bad_w と area", dict(bad_w=1e-9, area=NAN))]
USHIRO = ["切れ", "paused", "resumed で終わる", "続けて 5 歩で切れ", "2 度続けて切れ", "続けて次の行が書きかけ", "続けて done", "died"]
N3 = ("W_l_24_1", "W_l_36_1", "W_l_48_1_60")
for name in N3:
    M = STEP(name)
    for (t, v), k, u in itertools.product(ATAI, (1, 20, M), USHIRO):
        if k == M and u not in ("切れ", "paused", "resumed で終わる", "died"): continue
        f, g = katachi(name, v, k, u); case("丑", f"{name}・{t}・歩 {k}・{u}", {name: mk(name, f, g)}, want="INVALID")
RAN = ("E", "kin_U", "umax_L", "umax_H", "u_rho", "kn.drop")
for name in ("W_l_24_1", "W_l_48_1_60"):
    for q, val, k, u in itertools.product(RAN, (NAN, INF), (20, STEP(name)), ("切れ", "paused", "resumed で終わる", "続けて 5 歩で切れ", "続けて done", "died")):
        if k == STEP(name) and u.startswith("続けて"): continue
        kind = "有限・done か died 在り" if u in ("続けて done", "died") else "有限・done も died も無い"
        f, g = katachi(name, {q: val}, k, u); case(kind, f"{name}・{q}={val}・歩 {k}・{u}", {name: mk(name, f, g)})
for name in ("W_l_24_1", "W_l_48_1_60"):
    for q in ("dumax_L", "dG", "surf_U"):
        for u in ("切れ", "続けて done"):
            f, g = katachi(name, {q: NAN}, 20, u); case("一覧の外の欄（当てない形）", f"{name}・{q}・{u}", {name: mk(name, f, g)})
def kake(v, k, key):
    def f(L):
        L = gyou_(v)(L, k); s = L[k + 2] if isinstance(L[k + 2], str) else json.dumps(L[k + 2], default=float); i = s.index(f'"{key}": '); j = s.find(",", i)
        return L[:k + 2] + [s[:j + 2]]
    return f
for name in N3:
    for q, val in itertools.product(("area", "bad_w", "kn.dual_s", "stop.theta", "E_step.visc") + RAN + ("dG",), (NAN, INF)):
        f = kake({q: val}, 20, q.split(".")[-1]); case("切れ端 " + q, f"{name}・{q}={val}", {name: mk(name, f, lambda i: True if i <= 20 else None)})
    f = kake(dict(bad_w=1e-9), 20, "bad_w"); case("切れ端 bad_w 有限", f"{name}・bad_w=1e-9", {name: mk(name, f, lambda i: True if i <= 20 else None)})
# ---- 子 ----
N60, N120 = "W_l_48_1_60", "W_l_48_1_120"; OUT = np.array([0., 0., 0., 1e-6])
def karalog(d): open(d + "/log", "w").close()
def kuuhaku(d): open(d + "/log", "w").write("\n \n")
def c1ulp(name):
    s = K.joutai(DAI, name, BASE[name])[0]
    with np.load(f"{s}/s_000.npz") as z: c = z["c1"].copy()
    c[0] = complex(np.nextafter(c[0].real, 1), c[0].imag); h = hashlib.sha256(c.tobytes()).hexdigest()
    return mk(name, lambda L: L[0]["head"].update(start_sha256=h), lambda k: dict(c1=c) if k == 0 else True)
EMPTY = {"log が空・s_000 なし": mk(N60, g=lambda i: None, post=karalog), "log が空行だけ・s_000 なし": mk(N60, g=lambda i: None, post=kuuhaku), "log が空・状態のファイルあり（歩 0）": mk(N60, g=lambda i: True if i == 0 else None, post=karalog)}
DIFF = {"y1 の外れ": mk(N120, y=OUT), "始めの曲線の違い": c1ulp(N120), "版の違い": mk(N120, lambda L: L[0]["head"]["sha256"].update({"run980.py": "1"*64})), "違いなし": mk(N120)}
for (e, ev), (t, dv) in itertools.product(EMPTY.items(), DIFF.items()):
    case("子", f"{e}＋同じ位置に{t}", {N60: ev, N120: dv}, want=None)
other = "W_l_48_2_120"
for (e, ev), (t, dv) in itertools.product(EMPTY.items(), (("y1 の外れ", mk(other, y=OUT)), ("始めの曲線の違い", c1ulp(other)))):
    case("子（別の位置の違い）", f"{e}＋位置 2 に{t}", {N60: ev, other: dv})
report()
print("## 入口の命令を端から端まで（寅・呼び方。門は偽物）")
DB = KI + "/design/checks/980_dai"; CR = KI + "/crest/step"; O_ = OKI + "/oa.json"; S0D2 = K.oku_s0(basho())
def yobu(f, *a):
    b = io.StringIO()
    with contextlib.redirect_stdout(b):
        try: c = f(list(a))
        except SystemExit as e: c = "止まる"
        except Exception as e: c = "倒れた " + type(e).__name__ + ": " + str(e)[:150]
    return c, b.getvalue()
def both(t, made, kime=None, notrun=()):
    r = basho()
    for n in NA: os.symlink(made[n][0] if n in made else f"{ROOTJ}/{n}", f"{r}/{n}")
    os.path.exists(O_) and os.remove(O_)
    a = yobu(W.main, r, "--hiraku", "--ki", KI, "--s0", S0D2, "--out", O_, *(["--kime", kime] if kime else [])); oa = json.load(open(O_)) if a[0] == 0 else None
    b = yobu(B.main, r, "--dai", DB, "--crest", CR, "--open", K.HYOU, "--s0", S0D2, *(["--notrun", *notrun] if notrun else [])); ob = json.loads(b[1]) if b[0] == 0 else None
    f = lambda o, c, key, sub: f"出さない（{c}）" if o is None else str(dict(collections.Counter(q[sub] for q in o[key].values())))
    print(f"  {'同' if (oa is None) == (ob is None) else '割'} {t}：a {f(oa, a[0], 'hashiri', 'fuda')}｜b {f(ob, b[0], 'runs', 'label')}")
def tr(name, y=None, f=None, k=20, **kw):
    ff, g = katachi(name, {}, k, "切れ")
    return mk(name, (lambda L: ff(f(L) or L)) if f else ff, g, y=y, **kw)
def s0_c(name):
    s = K.joutai(DAI, name, BASE[name])[0]
    with np.load(f"{s}/s_000.npz") as z: c = z["c1"].copy()
    c[0] = complex(np.nextafter(c[0].real, 1), c[0].imag); h = hashlib.sha256(c.tobytes()).hexdigest()
    ff, g = katachi(name, {}, 20, "切れ"); return mk(name, lambda L: (L[0]["head"].update(start_sha256=h), ff(L))[1], lambda k: dict(c1=c) if k == 0 else g(k))
TORA = [("y1 の外の走りが途中で切れた", {N60: tr(N60, OUT)}), ("始めの曲線の違う走りが途中で切れた", {N60: s0_c(N60)}), ("版の違う走りが途中で切れた", {N60: tr(N60, f=lambda L: L[0]["head"]["sha256"].update({"run980.py": "1"*64}))}),
        ("違いの無い走りが途中で切れた", {N60: tr(N60)}), ("log が空の走りと y1 の外れ", {N60: EMPTY["log が空・s_000 なし"], N120: DIFF["y1 の外れ"]})]
for t, m in TORA:
    both(t + "、番号も名も渡さない", m); both(t + "、番号と名", m, kime="1234567", notrun=(N60,))
f, g = katachi(N60, dict(bad_w=1e-9), 20, "切れ"); both("丑の走り（bad_w で切れた）、番号も名も渡さない", {N60: mk(N60, f, g)})
f, g = katachi(N60, dict(E=NAN), 20, "切れ"); both("最後の行の E が NaN で切れた、番号も名も渡さない", {N60: mk(N60, f, g)})
both("切れ端の area が NaN、番号も名も渡さない", {N60: mk(N60, kake(dict(area=NAN), 20, "area"), lambda i: True if i <= 20 else None)})
for t, m in (("y1 の外れ", {N60: mk(N60, y=OUT)}), ("y1 の外の走りが途中で切れた", {N60: tr(N60, OUT)}), ("y1 の外れと log が空", {N60: EMPTY["log が空・s_000 なし"], N120: DIFF["y1 の外れ"]}), ("壊れていない", {})):
    r = basho()
    for n in NA: os.symlink(m[n][0] if n in m else f"{ROOTJ}/{n}", f"{r}/{n}")
    for who, fn, args in (("a", W.main, [r, "--s0", S0D2]), ("b", B.main, [r, "--dai", DB, "--crest", CR])):
        c = yobu(fn, *args); hit = [l.strip()[:120] for l in c[1].splitlines() if re.search(r"\d(\.\d+)?e[-+]\d+(?![0-9a-f])", l)]
        print(f"  開かない呼び方（{t}）{who}：符号 {c[0]}、指数の形の数の在る行 {len(hit)}" + (f"　例：{hit[0]}" if hit else ""))
print("偽の門だけ：", sorted(set(open(KI + "/tools/ops/calls.txt").read().split("\n")))); print(f"CPU {time.process_time() - T0:.0f} 秒")
