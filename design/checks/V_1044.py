"""#1044 の独立の確かめ。ICHIRAN.md（6d549163）1 節の欄だけを取り出し、①の比べと②③④を別に出して、N の数と合わせる。
使い方： python -I V_1044.py <段 2 の OUT> <走りの木>
比べる 2 本の log は、止まった歩の番号の行で読むのをやめる（log 全体の SHA-256 は取らない）。行は丸ごと出さない。例外の時は型の名だけ。"""
import hashlib, json, math, os, re, sys

A, B, C = "MA_h_36_2", "MA_h_36_1", "MA_l_36_2"
RUNS = (A, B, C)
HEAD = ("name kind drop pos hyou ten kn N Nc M r rL rH muL muH theta NTH WT WL SGM R center T tau force load CQ DEEP "
        "start_sha256 sha256").split()
STOP = "curve solve theta map curve_it theta_it".split()
PAT = re.compile(r"(?:RuntimeError|NotReached): stop line not reached: (curve|solve|theta|map) ([0-9.]+e[-+]\d+|inf|nan)"
                 r" > ([0-9.]+e[-+]\d+) \(N = (\d+)\)")
# kekka.md 2 節の表（歩, 走り）→（滴の中 前, 後, 滴の外 前, 後, 大きい方÷線）
NTAB = {
    (1, A): (6.74e-07, 1.00e-12, 5.45e-07, 6.64e-13, .310), (1, B): (5.18e-07, 2.40e-12, 5.47e-07, 6.12e-13, .742),
    (1, C): (5.93e-07, 6.67e-13, 8.86e-07, 1.91e-12, .591), (2, A): (7.25e-07, 1.80e-12, 5.17e-07, 7.68e-13, .557),
    (2, B): (6.89e-07, 1.94e-12, 5.20e-07, 4.97e-13, .599), (2, C): (5.61e-07, 5.66e-13, 9.54e-07, 1.94e-12, .598),
    (3, B): (5.69e-07, 6.42e-13, 4.58e-07, 4.45e-13, .198), (3, C): (5.35e-07, 4.82e-13, 5.34e-07, 8.68e-13, .268)}


def records(path):
    with open(path) as f:
        for line in f:
            yield json.loads(line)


def read_log(path, until):
    out = {"head": None, "lines": None, "CQ": None, "rec": {}, "died": None, "why": None, "resumed": 0}
    for q in records(path):
        if "head" in q:
            out["head"] = {k: q["head"].get(k) for k in HEAD}
        elif "lines" in q:
            out["lines"] = {k: q["lines"].get(k) for k in ("curve", "solve", "theta", "map")}
            out["CQ"] = q.get("CQ")
        elif "resumed" in q:
            out["resumed"] += 1
        elif "died" in q:
            out["died"] = q["died"]
            m = PAT.search(str(q.get("why")))
            out["why"] = (m[1], float(m[2]), float(m[3]), int(m[4])) if m else None
        elif "rec" in q:
            r = q["rec"]
            s = r.get("stop") or {}
            if s:
                d = {k: s.get(k) for k in STOP}
                d["its"], d["map_its"] = r.get("its"), r.get("map_its")
                out["rec"][r["k"]] = d
            if until is not None and r["k"] >= until:
                break
    return out


def diff(a, b):
    return sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k))


def main(out, tree):
    env = {}
    for n in RUNS:
        with open(os.path.join(out, "dan2", n + ".run980.env.json")) as f:
            q = json.load(f)
        env[n] = {k: q[k] for k in ("values", "case")}
    log = {A: read_log(os.path.join(out, "dan2", A, "log"), None)}
    stop_k = log[A]["died"]
    for n in (B, C):
        log[n] = read_log(os.path.join(out, "dan2", n, "log"), stop_k)
    exits = {}
    for q in records(os.path.join(out, "deguchi.jsonl")):
        if q.get("name") in RUNS:
            exits[q["name"]] = {k: q.get(k) for k in ("kekka", "steps", "commit", "wake")}

    print("== ① 比べ")
    bad = []
    h = {n: log[n]["head"] for n in RUNS}
    for n, head_want, env_want in ((B, ["center", "name", "pos", "start_sha256"], []),
                                   (C, ["WL", "drop", "name", "r", "rH", "rL"], ["RHO"])):
        dh = diff(h[A], h[n])
        dv = diff(env[A]["values"], env[n]["values"])
        dc = diff(env[A]["case"], env[n]["case"])
        print(f"{A}/{n}: head {dh} values {dv} case {dc}")
        if dh != head_want:
            bad.append("head " + n)
        if dv != env_want or dc != env_want:
            bad.append("env " + n)
    same = all(log[n]["lines"] == log[A]["lines"] for n in RUNS)
    p = h[A]
    base = log[A]["CQ"] * p["tau"] / p["N"] ** 4
    formula = {"curve": min(1e-13 * p["R"], base), "solve": base,
               "theta": base / (2 * math.sqrt(2 * math.pi * p["R"])), "map": min(8.9e-16, base)}
    rel = {k: abs(log[A]["lines"][k] / v - 1) for k, v in formula.items()}
    print(f"lines: 3 本で同じ {same}、式との相対差の最大 {max(rel.values()):.1e}、theta の線 {log[A]['lines']['theta']:.3e}")
    if not same or max(rel.values()) > 1e-9:
        bad.append("lines")
    dirs = ("design/checks/980_dai", "crest/step/setups/stop_tau_h4", "crest/step")
    miss = []
    for name, want in p["sha256"].items():
        hits = [os.path.join(tree, d, name) for d in dirs if os.path.isfile(os.path.join(tree, d, name))]
        ok = len(hits) == 1
        if ok:
            with open(hits[0], "rb") as f:
                ok = hashlib.sha256(f.read()).hexdigest() == want
        if not ok:
            miss.append(name)
    sha_same = all(h[n]["sha256"] == p["sha256"] for n in RUNS)
    print(f"台本の SHA-256: {len(p['sha256'])} 個、3 本で同じ {sha_same}、木と違う物 {miss}")
    if miss or not sha_same:
        bad.append("sha256")
    print("続きの行の数（比べる 2 本は止まった歩まで）:", [log[n]["resumed"] for n in RUNS])
    if any(log[n]["resumed"] for n in RUNS):
        bad.append("resumed")
    commits = [exits[n]["commit"] for n in (B, C)]
    print("済み 2 本の commit:", [str(c)[:8] for c in commits], "kekka/steps:",
          [(exits[n]["kekka"], exits[n]["steps"]) for n in (B, C)], "止まった本の kekka:", exits[A]["kekka"])
    if commits[0] != commits[1] or commits[0] is None:
        bad.append("commit")
    print("①の外れ:", bad or "無し（この台本が見た欄では）")

    kind, v, line, n_ = log[A]["why"]
    w = exits[A]["wake"]
    m = PAT.search(str(w))
    print(f"== 止まった行: 歩 {stop_k}、項目 {kind}、値 {v:.2e}、線 {line:.2e}、N {n_}、値÷線 {v / line:.2f}、"
          f"出口の記録と同じ {bool(m) and (m[1], float(m[2]), float(m[3]), int(m[4])) == log[A]['why']}")
    print("終えた歩:", {n: sorted(log[n]["rec"]) for n in RUNS})

    print("== 列（表と突き合わせ）")
    mism = []
    cols = {}
    for n in RUNS:
        for k, r in sorted(log[n]["rec"].items()):
            t = r["theta_it"]
            cols[(k, n)] = t
            vals = (t[0][0], t[0][-1], t[1][0], t[1][-1])
            ratio = r["theta"] / log[A]["lines"]["theta"]
            got = tuple(f"{x:.2e}" for x in vals) + (f"{ratio:.3f}",)
            want = NTAB.get((k, n))
            exp = None if want is None else tuple(f"{x:.2e}" for x in want[:4]) + (f"{want[4]:.3f}",)
            if got != exp or len(t) != 2 or r["theta"] != max(t[0][-1], t[1][-1]):
                mism.append((k, n))
            rest = all(r[q] <= log[n]["lines"][q] or (q == "map" and r[q] < 8.9e-16) for q in ("curve", "solve", "map"))
            print(f"歩 {k} {n}: {got} 回数 {[len(a) - 1 for a in t]} ほかの 3 項が線の内 {rest} "
                  f"its {r['its']} map_its {r['map_its']}")
    print("表との違い:", mism or "無し", "／表の行数", len(NTAB), "／読んだ歩の数", len(cols), "／列の数", sum(len(t) for t in cols.values()))

    print("== ②③④")
    stopped = [a for (k, n), t in cols.items() if n == A for a in t]
    everything = [a for t in cols.values() for a in t]
    last = cols[(max(k for k, n in cols if n == A), A)]
    halving = [len(a) - 1 >= 4 and all(y <= x / 2 for x, y in zip(a, a[1:])) for a in last]
    reach = [next((i for i, x in enumerate(a) if x <= v), None) for a in everything]
    two = all(i is not None and i <= 2 for i in reach)
    s2 = "在る" if any(halving) else "否" if two else "決まらない"
    low = min(a[-1] for a in everything)
    s3 = "否" if low <= v / 10 else "決まらない"
    r0 = [a[0] for a in stopped]
    s4 = "在る" if v >= max(r0) else "否" if v <= min(r0) / 10 else "決まらない"
    print(f"② {s2}（v 以下に着く回数の最大 {max(reach)}）")
    print(f"③ {s3}（終わりの値の最小 {low:.2e} ÷ v = {low / v:.4f}）")
    print(f"④ {s4}（止まった本の r0 の最小 {min(r0):.2e}・最大 {max(r0):.2e}、min r0 ÷ v = {min(r0) / v:.0f}）")
    if bad:
        word = "①"
    elif kind != "theta" or not stopped:
        word = "⑤ 分けられない"
    elif s4 == "在る":
        word = "④"
    elif s2 == "在る" and s4 == "否":
        word = "②"
    elif (s2, s3, s4) == ("否", "否", "否"):
        word = "⑤ ほか"
    else:
        word = "⑤ 分けられない"
    print("語:", word)


if __name__ == "__main__":
    try:
        main(sys.argv[1], sys.argv[2])
    except Exception as e:
        print("止めた:", type(e).__name__)
        sys.exit(3)
