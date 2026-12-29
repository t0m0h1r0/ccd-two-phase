"""丑の形（8190287283）：bad_w・area の外れた歩の行を、走り・値・行の位置・後ろの形を替えて作る。作った入力だけ。tsuki4_wl.py の頭をそのまま使う"""
import io, contextlib, itertools
src = open("tsuki4_wl.py").read(); exec(src[:src.index('exec(open("baai4.py")')])
NAN, INF = float("nan"), float("inf"); BASE.setdefault("W_l_24_1", None)
ATAI = [("bad_w 1e-9", dict(bad_w=1e-9)), ("bad_w 1.0", dict(bad_w=1.)), ("bad_w NaN", dict(bad_w=NAN)), ("area NaN", dict(area=NAN)), ("area inf", dict(area=INF)), ("area -inf", dict(area=-INF)), ("area 1e999", dict(area="1e999")), ("bad_w と area の両方", dict(bad_w=1e-9, area=NAN))]
USHIRO = ["切れ", "paused", "resumed で終わる", "続けて 5 歩で切れ", "2 度続けて切れ", "続けて次の行が書きかけ", "続けて done", "died"]
def gyou_(v):
    def f(L, k):
        L[k + 2]["rec"].update(v)
        if v.get("area") == "1e999": s = json.dumps(L[k + 2], default=float); assert '"area": "1e999"' in s; L[k + 2] = s.replace('"area": "1e999"', '"area": 1e999') + "\n"
        return L
    return f
def katachi(name, v, k, u, v2=None, k2=None):
    M = STEP(name); last = {"i": k}
    def f(L):
        L = gyou_(v)(L, k)
        if v2: L = gyou_(v2)(L, k2)
        h = L[:k + 3]; res = [dict(resumed=k)]; nx = lambda a, b: L[a + 2:min(b, M) + 3 - 1 + 0] if False else [L[i + 2] for i in range(a, min(b, M) + 1)]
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
def one(name, f, g):
    r = basho(); K.oku(r, DAI, name, BASE[name], dual(name, 1e-8), True, f, g); v = yomu(r, name); return r, v
def yomu1(Q):
    """段 1：2 本の札と、始めの状態の扱い"""
    oa = A.hantei({n: Q[n][0] for n in NA[:2]}, 1, None, ANSA); ob = B.judge(B.cross({n: copy.deepcopy(Q[n][1]) for n in NA[:2]}), ANSB, None, 1)
    y = {"判定不能（行 2）": "行 2", "判定不能（行 5）": "行 5", "FAIL（行 4）": "FAIL 行 4", "線の内": "内", "記録（線は単位で）": "記録"}
    xa = {n: (q["fuda"] if q["fuda"] != "読める" else "行 2" if q["gyou2"] else "行 5" if q.get("atehame") == "収束しない" else "記録") for n, q in oa["hashiri"].items()}
    xb = {n: y.get(w["label"], w["label"]) for n, w in ob["runs"].items()}; return xa, xb
def kuraberu(name, v):
    if name in NA[:2]: return yomu1({**ZEN, name: v})
    x, y, *_ = hon({**ZEN, name: v}); return x, y
def kitai(u): return None if u in ("続けて done", "died") else "INVALID"
T = collections.Counter(); WARE = collections.defaultdict(list)
def case(kind, name, what, f, g, want="INVALID"):
    r, v = one(name, f, g); x, y = kuraberu(name, v); d = {k: (x[k], y[k]) for k in x if x[k] != y[k]}
    T[kind, "数"] += 1; T[kind, "割れ"] += bool(d)
    if d: WARE[kind, json.dumps(d, ensure_ascii=False)].append(f"{name} {what}")
    if want and (x[name] != want or y[name] != want): T[kind, "期待と違う"] += 1; WARE[kind, f"期待 {want}：a {x[name]}・b {y[name]}"].append(f"{name} {what}")
    return r
for name in ("W_l_24_1", "W_l_36_1", "W_l_48_1_60"):
    M = STEP(name)
    for (t, v), k, u in itertools.product(ATAI, (1, 20, 30, M), USHIRO):
        if k == M and u not in ("切れ", "paused", "resumed で終わる", "died"): continue
        f, g = katachi(name, v, k, u); case("丑", name, f"{t}・歩 {k}・{u}", f, g, "INVALID")
for (t, v), u in itertools.product(ATAI, ("切れ", "続けて 5 歩で切れ")):
    f, g = katachi("W_l_48_1", v, 200, u); case("丑", "W_l_48_1", f"{t}・歩 200・{u}", f, g)
for name in ("W_l_24_1", "W_l_36_1", "W_l_48_1_60"):
    for u in ("切れ", "続けて 5 歩で切れ"):
        f, g = katachi(name, dict(bad_w=1e-9), 10, u, dict(area=NAN), 30 if u == "切れ" else 12); g2 = lambda i: True if i <= 30 else None
        f2, _ = katachi(name, dict(bad_w=1e-9), 30, u, dict(area=NAN), 10); case("丑・2 行", name, f"area の行が先・bad_w が歩 30・{u}", f2, lambda i: True if i <= 35 else None)
for name in ("W_l_24_1", "W_l_36_1", "W_l_48_1_60"):
    for q, val in (("kin_U", NAN), ("dG", NAN), ("u_rho", NAN), ("bad_w", 0.), ("area", math.pi*K.R**2)):
        for u in ("切れ", "続けて 5 歩で切れ"):
            f, g = katachi(name, {q: val}, 20, u); case("当てない形", name, f"{q}={val}・{u}", f, g, "NOT RUN")
def kake(v, k, kiru_at):
    def f(L):
        L = gyou_(v)(L, k); s = L[k + 2] if isinstance(L[k + 2], str) else json.dumps(L[k + 2], default=float); i = s.index(f'"{kiru_at}": '); j = s.index(",", i)
        return L[:k + 2] + [s[:j + 3]]
    return f
for name in ("W_l_24_1", "W_l_36_1", "W_l_48_1_60"):
    for t, v, at in (("area NaN", dict(area=NAN), "area"), ("area inf", dict(area=INF), "area"), ("bad_w 1e-9", dict(bad_w=1e-9), "bad_w"), ("bad_w NaN", dict(bad_w=NAN), "bad_w")):
        case("書きかけの歩の行", name, f"{t} の欄の後で切れた", kake(v, 20, at), lambda i: True if i <= 20 else None, None)
for k in sorted({k for k, _ in T}): print(f"{k}：{T[k, '数']} 場合、札の割れ {T[k, '割れ']}、期待と違う {T[k, '期待と違う']}")
for (kind, d), v in WARE.items(): print(f"  [{kind}] {d}　{len(v)} 場合　例：{v[:3]}")
print("## 段 1 の入口の命令を端から端まで（--dan 1、門は偽物）")
DB = KI + "/design/checks/980_dai"; CR = KI + "/crest/step"; O_ = OKI + "/oa.json"
def yobu(f, *a):
    b = io.StringIO()
    with contextlib.redirect_stdout(b):
        try: c = f(list(a))
        except SystemExit as e: c = "止まる：" + str(e.code)[:90]
        except Exception as e: c = "倒れた " + type(e).__name__ + ": " + str(e)[:150]
    return c, b.getvalue()
NE = collections.Counter()
for name in NA[:2]:
    for (t, v), u in itertools.product(ATAI, ("切れ", "続けて 5 歩で切れ")):
        f, g = katachi(name, v, 20, u); r, _ = one(name, f, g); o = NA[1] if name == NA[0] else NA[0]; os.symlink(f"{ROOTJ}/{o}", f"{r}/{o}")
        os.path.exists(O_) and os.remove(O_)
        a = yobu(A.main, r, "--dan", "1", "--hiraku", "--ki", KI, "--out", O_); oa = json.load(open(O_)) if a[0] == 0 else None
        b = yobu(B.main, r, "--dai", DB, "--crest", CR, "--dan", "1", "--open", K.HYOU); ob = json.loads(b[1]) if b[0] == 0 else None
        ok = oa is not None and ob is not None and oa["hashiri"][name]["fuda"] == ob["runs"][name]["label"] == "INVALID" and oa["hashiri"][o]["fuda"] == "読める" and ob["runs"][o]["label"] not in ("INVALID", "NOT RUN")
        NE["数"] += 1; NE["一致"] += ok
        if not ok: print("  違う：", name, t, u, a[0], b[0])
print("  ", dict(NE), "偽の門だけ：", sorted(set(open(KI + "/tools/ops/calls.txt").read().split("\n")))); print(f"CPU {time.process_time() - T0:.0f} 秒")
