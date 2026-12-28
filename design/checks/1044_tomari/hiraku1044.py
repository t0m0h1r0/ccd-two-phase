"""#1044：止まった走り 1 本と、比べる 2 本の記録から、許した欄だけを取り出して並べる（ICHIRAN.md の 1〜3 節）。
python -I hiraku1044.py 段 2 の OUT --tree 走りの木 [--r0-fuse]
  --r0-fuse：Θ の反復の列の 0 回目（写す前の隙間）を伏せる。その時、④の線は「決まらない」。
出すのは ALLOW に名の在る欄だけ。行を丸ごと出す道は無い。例外の時は、型の名・ファイルの種類・行の番号だけを出す。開くファイルは FILES の 3 種類だけ（gamen.txt・gate.jsonl・bn.json・*.npz は開かない）。
比べる 2 本は、止まった歩の番号まで読んだら、その先の行を読まない。"""
import sys, os, re, json, math, hashlib
A, B, C = "MA_h_36_2", "MA_h_36_1", "MA_l_36_2"; RUNS = (A, B, C)
FILES = dict(env="dan2/{}.run980.env.json", log="dan2/{}/log", deguchi="deguchi.jsonl")
HEAD = "name kind drop pos hyou ten kn N Nc M r rL rH muL muH theta NTH WT WL SGM R center T tau force load CQ DEEP start_sha256 sha256".split()
LINES = "curve solve theta map".split(); STOP = "curve solve theta map curve_it theta_it".split(); REC = "its map_its".split(); DEG = "kekka steps commit log_sha256".split()
ALLOW = dict(env=["script", "values", "case"], head=HEAD, lines=LINES + ["CQ"], rec=["k"] + ["stop." + q for q in STOP] + REC, died=["died", "why（型に合う時の 項目・値・線・格子）"], resumed=["resumed"], deguchi=["name"] + DEG + ["wake（同じ型）"])
WHY = re.compile(r"(RuntimeError|NotReached): stop line not reached: (curve|solve|theta|map) ([0-9.]+e[-+]\d+|inf|nan) > ([0-9.]+e[-+]\d+) \(N = (\d+)\)")
WORD = re.compile(r"[-+\w.]{1,64}"); LV, LT = {"name", "pos", "center", "start_sha256"}, {"name", "drop", "r", "rL", "rH", "WL"}      # 組の作りから、違うはずの欄（B と、C と）
BAD = "（型が違う：中身は出さない）"; NAI = "（欄が無い）"
class Dame(Exception): pass
def clean(v):
    """数・真偽・短い名・それらの並びか辞書だけを通す"""
    if v is None or isinstance(v, (bool, int, float)): return v
    if isinstance(v, str): return v if WORD.fullmatch(v) else BAD
    if isinstance(v, list): return [clean(q) for q in v]
    if isinstance(v, dict): return {clean(k): clean(q) for k, q in v.items()}
    return BAD
def num(v): return isinstance(v, (int, float)) and not isinstance(v, bool)
def nums(v): return v if num(v) else [nums(q) for q in v] if isinstance(v, list) else BAD
def why(s):
    m = WHY.search(s) if isinstance(s, str) else None
    return dict(kata=m[1], koumoku=m[2], atai=float(m[3]), sen=float(m[4]), N=int(m[5])) if m else "（型に合わない：中身は出さない）"
def rows(path, kind):
    with open(path) as f:
        for i, l in enumerate(f, 1):
            try: q = json.loads(l)
            except ValueError: raise Dame(f"{kind} の {i} 行めが JSON でない") from None
            if not isinstance(q, dict): raise Dame(f"{kind} の {i} 行めが辞書でない")
            yield q
def log(path, until):
    """許した欄だけの写し。until 歩まで（None は止まった行まで）"""
    o = dict(head=None, lines=None, rec={}, died=None, resumed=[])
    for q in rows(path, "log"):
        if "head" in q: o["head"] = {k: clean(q["head"].get(k, NAI)) for k in HEAD}
        elif "lines" in q: o["lines"] = {**{k: nums(q["lines"].get(k)) for k in LINES}, "CQ": nums(q.get("CQ"))}
        elif "resumed" in q: o["resumed"].append(nums(q["resumed"]))
        elif "died" in q: o["died"] = dict(ho=nums(q["died"]), **{"why": why(q.get("why"))})
        elif "rec" in q:
            r = q["rec"]; s = r.get("stop") or {}; o["rec"][nums(r["k"])] = {**{k: nums(s.get(k)) for k in STOP}, **{k: nums(r.get(k)) for k in REC}} if s else {}
            if until is not None and r["k"] >= until: break
    return o
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f: [h.update(b) for b in iter(lambda: f.read(1 << 20), b"")]
    return h.hexdigest()
def chigai(a, b): return {k for k in {*a, *b} if a.get(k) != b.get(k)}
def g(v): return "%.2e" % v if num(v) else str(v) if not isinstance(v, list) else "[" + ", ".join(map(g, v)) + "]"
def dougu(E, L, D, tree):
    """①：外れの一覧（空なら、記録に在る欄では外れ無し）"""
    o = []; h = {n: L[n]["head"] for n in RUNS}
    for n, want in ((B, LV), (C, LT)):
        d = chigai(h[A], h[n]); print(f"head の違い {A}・{n}：{sorted(d)}（作りから違うはず：{sorted(want)}）"); o += [f"head.{k}（{n} と）" for k in sorted(d ^ want)]
        for w in ("values", "case"): d = chigai(E[A][w], E[n][w]); want2 = {"RHO"} if n == C else set(); print(f"env.{w} の違い {A}・{n}：{sorted(d)}（はず：{sorted(want2)}）"); o += [f"env.{w}.{k}（{n} と）" for k in sorted(d ^ want2)]
        if L[n]["lines"] != L[A]["lines"]: o.append(f"lines（{n} と）")
    q = h[A]; u = q["CQ"]*q["tau"]/q["N"]**4; w = dict(curve=min(1e-13*q["R"], u), solve=u, theta=u/(2*math.sqrt(2*math.pi*q["R"])), map=min(8.9e-16, u)); bad = [k for k in w if not abs(L[A]["lines"][k]/w[k] - 1) < 1e-9]; print("lines：" + " ".join(f"{k}={g(L[A]['lines'][k])}" for k in LINES) + ("　式と同じ" if not bad else f"　式と違う：{bad}")); o += [f"lines.{k}（式と）" for k in bad]
    dirs = [os.path.join(tree, d) for d in ("design/checks/980_dai", "crest/step/setups/stop_tau_h4", "crest/step")]; bad = []
    for f, s in sorted(q["sha256"].items()): p = [d + "/" + f for d in dirs if os.path.exists(d + "/" + f)]; (len(p) == 1 and sha(p[0]) == s) or bad.append(f)
    print(f"台本の SHA-256：{len(q['sha256'])} 個、木と違う物 {bad}"); o += [f"台本 {f}" for f in bad]
    for n in RUNS: print(f"途中からの続き {n}：{L[n]['resumed']}"); o += [f"途中からの続き（{n}）"] if L[n]["resumed"] else []
    c = {D[n].get("commit") for n in (B, C)}; print(f"木の commit（{B}・{C} の出口の記録）：{sorted(map(str, c))}。{A} の行には、作りから無い"); o += ["commit"] if len(c) != 1 else []
    return o
def wake(L, o, fuse):
    """①〜⑤：線は ICHIRAN.md 3 節。隣の歩からの推しで、止まった歩の列そのものは記録に無い"""
    if o: return "① 外れが在る（止まった訳かは、別の試験）：" + "・".join(o)      # 一番先。止まった行や列の形を見る前
    d = L[A]["died"]
    if not d or not isinstance(d["why"], dict) or not all(math.isfinite(d["why"][k]) for k in ("atai", "sen")): return "⑤ 分けられない（止まった行が無いか、型に合わないか、有限でない）"
    if d["why"]["koumoku"] != "theta": return "⑤ 分けられない（止まった項目が theta でない：この線は theta の物）"
    v, t = d["why"]["atai"], d["why"]["sen"]; Q = [a for k, r in L[A]["rec"].items() if r for a in r["theta_it"]]; R = Q + [a for n in (B, C) for r in L[n]["rec"].values() if r for a in r["theta_it"]]
    if not Q: return "⑤ 分けられない（止まる前に終えた歩が無い）"
    if any(not isinstance(a, list) or not all(map(num, a)) for a in R): return "⑤ 分けられない（列の型が違う）"
    r0, m = [a[0] for a in Q], min(a[-1] for a in R); first = lambda a: next((i for i, x in enumerate(a) if x <= v), 99); n2 = max(map(first, R)); mae = max((r for r in L[A]["rec"]), default=0); last = L[A]["rec"][mae]["theta_it"]
    s4 = "決まらない" if fuse else "在る" if v >= max(r0) else "否" if v <= min(r0)/10 else "決まらない"
    s2 = "在る" if any(len(a) - 1 >= 4 and all(y <= x/2 for x, y in zip(a, a[1:])) for a in last) else "否" if n2 <= 2 else "決まらない"
    s3 = "否" if m <= v/10 else "決まらない"
    print(f"止まった値 ÷ 線 = {v/t:.2f}。② {s2}（v の高さを過ぎるまでの回数の最大 {n2}）／③ の「丸めの底」 {s3}（同じ格子の終わりの値の最小 ÷ v = {m/v:.2e}）／④ {s4}")
    if s4 == "在る": return "④"
    if s2 == "在る" and s4 == "否": return "②"
    if (s2, s3, s4) == ("否",)*3: return "⑤ ほか（①は記録に在る欄では否、②③④は隣の歩からの推しで否。残るのは、丸めより上の底に張り付いたか、1 度下がってから増えたか。どちらかと、その訳は分けられない）"
    return "⑤ 分けられない"
def main(out, tree, fuse=False):
    p = lambda k, n="": os.path.join(out, FILES[k].format(n)); E = {}
    for n in RUNS: q = json.load(open(p("env", n))); E[n] = {k: clean(q.get(k, NAI)) for k in ALLOW["env"]}
    L = {A: log(p("log", A), None)}; d = L[A]["died"]; last = d["ho"] if d and num(d["ho"]) else max(L[A]["rec"]); L.update({n: log(p("log", n), last) for n in (B, C)}); D = {n: {} for n in RUNS}
    for q in rows(p("deguchi"), "deguchi.jsonl"):
        if q.get("name") in RUNS: D[q["name"]] = {k: clean(q[k]) for k in DEG if k in q}; D[q["name"]].update(wake=why(q["wake"])) if q.get("wake") else None
    print("== 1. 入力・設定・版"); [print(f"head.{k}：" + "｜".join(str(L[n]["head"][k]) for n in RUNS)) for k in HEAD if k != "sha256"]; [print(f"台本 {f}：{s}") for f, s in sorted(L[A]["head"]["sha256"].items())]
    [print(f"env.values.{k}：" + "｜".join(str(E[n]["values"].get(k)) for n in RUNS)) for k in sorted(E[A]["values"])]; o = dougu(E, L, D, tree)
    for n in RUNS: s = D[n].get("log_sha256"); print(f"出口の記録 {n}：{ {k: v for k, v in D[n].items()} }" + ("" if not s else "　log は、書かれた時のまま" if sha(p("log", n)) == s else "　log が、書かれた時と違う"))
    print("①の外れ：" + ("無し（記録に在る欄では）" if not o else "・".join(o)))
    print("== 2. 止まった行"); print(f"歩 {d['ho']}：{d['why']}" if d else "無い"); t = L[A]["lines"]["theta"]
    print("== 3. 同じ歩の反復（÷線 は、終わりの値）")
    for k in range(1, last + 1):
        for n in RUNS:
            r = L[n]["rec"].get(k)
            if not r: print(f"歩 {k} {n}：記録が無い"); continue
            th = [[x if i or not fuse else "伏せ" for i, x in enumerate(a)] for a in r["theta_it"]] if isinstance(r["theta_it"], list) else BAD
            print(f"歩 {k} {n}：theta（L（滴の中）、H（外）の順） {g(th)}（回数 {[len(a) - 1 for a in th] if th != BAD else th}、÷線 {r['theta']/t:.3f}）｜curve {g(r['curve'])}（列 {g(r['curve_it'])}、its {r['its']}）｜solve {g(r['solve'])}｜map {g(r['map'])}（回数 {r['map_its']}）")
    print("== 4. 分け"); print("語：" + wake(L, o, fuse)); return 0
if __name__ == "__main__":
    try: a = sys.argv[1:]; f = "--r0-fuse" in a; a = [q for q in a if q != "--r0-fuse"]; assert len(a) == 3 and a[1] == "--tree"; sys.exit(main(a[0], a[2], f))
    except Dame as e: print(f"止めた：{e}"); sys.exit(3)
    except Exception as e: print(f"止めた：{type(e).__name__}（中身は出さない）"); sys.exit(3)
