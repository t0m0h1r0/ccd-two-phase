"""#1310: count the dropped short intervals / curve pieces / length-side items of the #980 runs from the saved curves only (no step is re-run).
The counters are those of #1293: design/checks/1293_sute/kazoe980.py is executed up to its "# ---- output" line (same code objects watched, same records). Paper: README.md.
kazoe_jotai.py OUT taisho TREE                      : controls (synthetic curves only, no run directory is opened); OUT/taisho.json; exit 1 if one fails
kazoe_jotai.py OUT kazoe TREE STATES [n] --hashiri  : STATES = directory of one run (its last part is the run name); reads s_%03d.npz (c1, cells) and st_%03d.npz (cm) only; OUT/sute.json: per step, key, judged/reference only the number of drops and the longest drop (fixed rows, home summed into its step).
    --nagashinaoshi : for the comparison only, on the outputs of the rerun of #1293 (never on an original run): OUT/jotai.jsonl with all fields of #1293
    n = only for the run that was cut (MA_l_24_1): the last step whose state was confirmed equal to the original run; counts steps 0..n, no energy call, head done = false. n is given by the run, not chosen (README.md 3.2)
kazoe_jotai.py OUT awase J1 K1 J2 K2 n --hashiri     : J = jotai.jsonl, K = kazoe.jsonl of #1293, of S0_l_24_1 (all steps) and MA_l_24_1 (steps 0..n); OUT/awase.md with the word of README.md (standard library only). G7 is not compared
taisho and kazoe are started through TREE/crest/step/envgate.py (README.md section 5). Without --hashiri no run directory and no record of a run is opened."""
import sys, os, json, hashlib, tempfile

HERE = os.path.dirname(os.path.abspath(__file__)); KAZOE = os.path.join(HERE, "..", "1293_sute", "kazoe980.py"); KAZOE = os.path.normpath(KAZOE)
MARK_END = "# ---- output"
RUNS = ("S0_l_24_1", "MA_l_24_1", "P0_l_24_1")          # the 3 runs of #1293. Other runs (grids 36, 48) need a separate permission (#1310, "しない事")
FULL, CUT = "S0_l_24_1", "MA_l_24_1"                    # compared: FULL on all counted steps, CUT on steps 0..n only (#1293 8281393312). P0 (G7) has no partner
ITER = "`c1` の Newton、解の直し・停止の線の足し、中点写像、Theta の合わせ"   # places that occur only inside the iterations (README.md 1), always named with a count
G7_NOTE = "S と M4 の途中までで照らした数え方を、照らさずに G7 へ当てた"
INTS = ("calls", "evaluated", "dropped", "crossed", "snapped", "snap_nonzero", "snap_inside", "invariant_broken")   # the line: all equal
MAXS = ("longest_dropped", "snap_max")                   # shown beside, not part of the line
ORIGINS = ("mondai", "first", "home", "pm", "pts", "p1", "energy")
KEYS = ("p", "cp", "cq", "cross", "pieces")               # keys of the counted lines (the fixed rows of sute.json)

# ---------------- comparison (standard library only) ----------------
def read_jsonl(path):
    head, drops = None, []
    for l in open(path):
        q = json.loads(l)
        if "head" in q: head = q["head"]
        if "drop" in q: drops.append(q["drop"])
    return head, drops

def origins(drops):
    """origin of each record. Records of kazoe_jotai.py carry it in the function name o_<origin>; records of kazoe980.py in the file and function of the caller."""
    step_lines = sorted({int(d["site"].split(":")[2]) for d in drops if d["site"].startswith("step_with_kn:step:") and d["key"] != "p"})
    out = []
    for d in drops:
        f, fun, line = d["site"].split(":", 2)
        if f == "kazoe_jotai.py" and fun.startswith("o_"): o = fun[2:]
        elif f == "mondai980.py": o = "mondai"
        elif f == "kn980.py" and fun == "energy": o = "energy"
        elif f == "run980.py" and fun == "first": o = "first"
        elif f == "run980.py" and fun == "shift": o = "home"
        elif f == "step_with_kn" and fun == "step":
            if d["key"] == "p": o = "pts"
            elif len(step_lines) == 2: o = "pm" if int(line) == step_lines[0] else "p1"
            else: o = "other"
        else: o = "other"
        out.append(o)
    return out

def upto(drops, n):
    """the records of a cut run that are compared: steps 0..n, without home booked to step n (it is built after step n, before step n+1; the rebuilt side does not count it)"""
    return [d for d, o in zip(drops, origins(drops)) if d["step"] <= n and not (d["step"] == n and o == "home")]

def need_states(states, n):
    """s_000..s_n and st_001..st_n exist"""
    miss = [f for f in [f"s_{i:03d}.npz" for i in range(n + 1)] + [f"st_{i:03d}.npz" for i in range(1, n + 1)] if not os.path.isfile(os.path.join(states, f))]
    assert not miss, ("states are missing up to the last step to be counted", n, miss[:4], len(miss))

def table(drops):
    t = {}
    for d, o in zip(drops, origins(drops)):
        r = t.setdefault((d["step"], d["key"], d["via"], o), dict({k: 0 for k in INTS}, **{k: 0.0 for k in MAXS}))
        for k in INTS: r[k] += d[k]
        for k in MAXS: r[k] = max(r[k], d[k])
    return t

def judged(key, via, origin): return not (origin in ("mondai", "energy") or (key == "cross" and via == "cell_points"))

def compare(a, b):
    """per group (key, via, origin): (number of steps in the union, number of steps that differ in an integer field or exist on one side only, first such step, steps with a drop in b, maxima differ)"""
    ta, tb = table(a), table(b); g = {}
    for k in sorted(set(ta) | set(tb)):
        r = g.setdefault(k[1:], [0, 0, None, 0, 0]); r[0] += 1
        x, y = ta.get(k), tb.get(k)
        if x is None or y is None or any(x[n] != y[n] for n in INTS):
            r[1] += 1; r[2] = k[0] if r[2] is None else r[2]
        if y and (y["dropped"] or y["snap_nonzero"]): r[3] += 1
        if x and y and any(x[n] != y[n] for n in MAXS): r[4] += 1
    return g

def word(per_run):
    """README.md 3.3. per_run = results of compare(), one per run"""
    groups = sorted(set().union(*per_run))
    if any(o == "other" for *_, o in groups): return "語なし（道具の故障：呼び出しの所を分けられない）", [], []
    good = [q for q in groups if all(g.get(q, [0, 0])[1] == 0 for g in per_run)]
    bad = [q for q in groups if q not in good]
    if not bad: return "出せる（一致）", good, bad
    return ("一部だけ" if any(judged(*q) for q in good) else "出せない"), good, bad

def awase(out, files):
    assert len(files) == 5, "J1 K1 J2 K2 n"
    n = int(files[4]); assert n >= 1
    per, lines, names, span = [], [], [], {}
    for j, k in zip(files[:4:2], files[1:4:2]):
        hj, dj = read_jsonl(j); hk, dk = read_jsonl(k)
        assert hj and hk and hj["N"] == hk["N"] and hj["kazoe_sha256"] == hk["kazoe_sha256"], ("not the same run or counter: no word", j, k)
        if hj["run"] == CUT:      # the cut run: never treated as complete
            assert not hj["done"] and not hk["done"] and hj["upto"] == hj["last_step"] == n and hk["last_step"] >= n, ("not the cut run up to step n: no word", j, k)
            dj, dk = upto(dj, n), upto(dk, n); span[CUT] = f"{CUT} は歩 1〜{n}（歩 0 の用意も照らす。切れた走りで、完走していない）"
        else:
            assert hj["done"] and hk["done"] and hj["last_step"] == hk["last_step"] and hj.get("upto") is None, ("a side is not complete: no word", j, k)
            span[hj["run"]] = f"{hj['run']} は数えた歩の全部（歩 0〜{hj['last_step']}）"
        names.append(hj["run"]); per.append(compare(dj, dk))
        lines += ["", f"## {span[hj['run']]}","| 行の鍵 | 呼び元 | 出どころ | 判定か参考か | 照らした歩の数 | 違う歩の数 | 最初の違う歩 | #1293 で捨てが在る歩の数 | 最大の値が違う歩の数 |", "|" + " --- |"*9]
        for q, r in per[-1].items(): lines.append(f"| {q[0]} | {q[1] or '直'} | {q[2]} | {'判定' if judged(*q) else '参考'} | {r[0]} | {r[1]} | {'-' if r[2] is None else r[2]} | {r[3]} | {r[4]} |")
    assert sorted(names) == sorted((FULL, CUT)), ("FULL and CUT, each once", names)
    w, good, bad = word(per); zero = not any(r[3] for g in per for r in g.values())
    scope = f"照らした範囲：{span[FULL]}、{span[CUT]}。G7 は照らしていない。"
    top = [f"# 状態からの数えと #1293 の照らし（#1310）", "", f"語：{w}（{scope}）", f"反復の途中にだけ在る捨て（数えられない所）：{ITER}。", f"G7 を数える時に添える字：{G7_NOTE}。"]
    if bad: top.append("一致しない呼び出し（鍵・呼び元・出どころ）：" + "、".join(f"{a}・{b or '直'}・{c}" for a, b, c in bad))
    if zero: top.append("照らした #1293 の 2 本の捨ては、照らした歩の全部で 0。捨ての数の一致は 0 どうしだけで、中身の在る一致は調べた数ほかの欄である。")
    os.makedirs(out, exist_ok=True); open(out + "/awase.md", "w", encoding="utf-8").write("\n".join(top + lines) + "\n")
    print("語：", w, "／", scope, "／一致しない呼び出しの数", len(bad)); return 0

def shibori(drops, last):
    """what leaves a count of an original run (#1310, 8281397709 (2)): [step, key, judged, dropped, longest_dropped], the same rows whatever the states are; the caller (home included) is not named"""
    t = {(s, k, j): [0, 0.0] for s in range(last + 1) for k in KEYS for j in (True, False)}
    for d, o in zip(drops, origins(drops)):
        r = t[d["step"], d["key"], judged(d["key"], d["via"], o)]; r[0] += int(d["dropped"]); r[1] = max(r[1], float(d["longest_dropped"]))
    return [[s, k, j, *v] for (s, k, j), v in t.items()]

# ---------------- rebuilding the calls (needs the run environment) ----------------
NS = {}
def load(out, tree):
    """execute kazoe980.py up to its output part, in NS"""
    src = open(KAZOE, encoding="utf-8").read(); assert src.count(MARK_END) == 1
    argv, sys.argv = sys.argv, [KAZOE, out, "wrap", tree, "0"]
    NS.update(__file__=KAZOE, __name__="kazoe980_prefix")
    exec(compile(src.split(MARK_END)[0], KAZOE, "exec"), NS)
    sys.argv = argv

def space(c):
    """the watched calls of one RM.space(c), without assembling the space: cell_points (Space.__init__), then _curve_quad. The name is skipped by site()."""
    R, RM = NS["R"], NS["RM"]
    class Stub: pass
    s = Stub(); s.cv = R.Curve(c, RM.N); s.c = c; s.N = RM.N; s.nq_curve = NQ; s.evalv = lambda *a: None
    R.cell_points(s.cv, 8, 6, 55, RM.NGC); R.Space._curve_quad(s)

def points(c, *ng): NS["G"].points(c, [(0, 0)], *ng)                      # the name is skipped by site()
NQ = 28          # Space.__init__ default nq_curve; control "space" checks it against the real space
def o_mondai(c): points(c, 12)                           # mondai980.py make (M kinds)
def o_first(c, field):                                   # run980.py first
    space(c)
    if field: points(c)
def o_home(c): space(c)                                  # run980.py home -> shift
def o_pm(c): space(c)                                    # r3r_d.py step: RM.space(c~m)
def o_pts(c): points(c, NS["T3"].NGQ)                      # r3r_d.py step: G.points(c0)
def o_p1(c): space(c)                                    # r3r_d.py step: RM.space(c1)
def o_energy(c): points(c, NS["T3"].NGQ)                   # kn980.py energy

def homing(c_prev, cells_prev, cells_now, N):
    """run980.home rebuilt from the saved curve and cells: (curve of the space that home built, or None; curve c0 of the step)"""
    import numpy as np
    m = c_prev.mean(); k = np.round((np.array([m.real, m.imag]) - .5)*N).astype(int); d = np.asarray(cells_now) - np.asarray(cells_prev)
    if np.abs(k).max() < N//8:
        assert not d.any(), "the cells moved although home does not act"; return None, c_prev
    moved = c_prev - complex(*k)/N
    assert not d.any() or (d == k).all(), "cells moved by something else than home's vector"      # no values: they would tell where the drop is
    return moved, (moved if d.any() else c_prev)          # shift() returned None: the space was built, the state stayed

def dump(path, head):
    with open(path + ".tmp", "w") as f:
        f.write(json.dumps(dict(head=head)) + "\n")
        for o in NS["DROP"].values(): f.write(json.dumps(dict(drop=o)) + "\n")
    os.replace(path + ".tmp", path)

def kazoe(out, tree, states, n=None, full=False):
    import numpy as np
    states = os.path.realpath(states); name = os.path.basename(states); out = os.path.realpath(out); target = os.path.join(out, "jotai.jsonl" if full else "sute.json")
    assert name in RUNS, ("only the 3 runs of #1293", name)
    assert not (out + "/").startswith(states + "/") and not os.path.lexists(target), "OUT is inside STATES, or already counted"
    load(out, tree); RM = NS["RM"]; N = RM.N; kind = name.split("_")[0]
    M = int(os.environ["M"]); assert N == int(name.split("_")[2]) and NS["D"].N == N
    def s(i):
        with np.load(f"{states}/s_{i:03d}.npz", allow_pickle=False) as q: return q["c1"].copy(), q["cells"].copy()
    def cm(i):
        with np.load(f"{states}/st_{i:03d}.npz", allow_pickle=False) as q: return q["cm"].copy()
    assert n is None or (name == CUT and 1 <= n < M), ("n is only for the cut run, 1 <= n < M", name, n)
    last = M if n is None else n
    need_states(states, last)                              # without n: the run is complete
    os.makedirs(out, exist_ok=True)
    c, cells = s(0); NS["STEP"] = 0
    if kind[0] == "M": o_mondai(c)
    o_first(c, kind[0] in "MPW")
    for k in range(1, last + 1):
        c1, cells1 = s(k); NS["STEP"] = k - 1             # home runs before the counter of step k is set
        if kind != "W": built, c0 = homing(c, cells, cells1, N)
        else: built, c0 = None, c
        if built is not None: o_home(built)
        NS["STEP"] = k; o_pm(cm(k)); o_pts(c0); o_p1(c1)
        c, cells = c1, cells1
    if n is None: o_energy(c)                             # a cut run has no closing energy call
    head = dict(done=n is None, upto=n, run=name, last_step=last, N=N, kazoe_sha256=sha(KAZOE), jotai_sha256=sha(os.path.abspath(__file__)), numpy=np.__version__, python=sys.version.split()[0], threads=os.environ.get("OMP_NUM_THREADS"))
    if full: dump(target, head)
    else:
        with open(target, "x") as f: json.dump(dict(head=head, columns=["step", "key", "judged", "dropped", "longest_dropped"], rows=shibori(list(NS["DROP"].values()), last)), f)
    print("counted", name, "steps", M if n is None else f"1..{n} (the run is not complete)"); return 0

def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()

# ---------------- controls ----------------
def taisho(out, tree):
    import numpy as np
    load(out, tree); RM, D, DROP = NS["RM"], NS["D"], NS["DROP"]; cut = NS["cut"]; N, NC = RM.N, RM.NC; res = []
    ok = lambda name, good, info=None: res.append(dict(control=name, ok=bool(good), info=info))
    def recs(fun, *a):
        DROP.clear(); fun(*a); return [dict(o) for o in DROP.values()]
    strip = lambda rs: sorted((json.dumps({k: v for k, v in o.items() if k != "site"}, sort_keys=True) for o in rs))
    c0 = np.asarray(RM.make_c(NC, (.31, .17), N))
    # a curve whose largest x-extremum is 5e-16 beyond a grid line (as in the controls of #1293): shallow crossings are dropped
    c1 = .5473 + .5119j + (c0 - (.5473 + .5119j))*np.exp(.3j); best = None
    for j in range(len(c1)):
        q = cut.seg_poly(c1, j).real
        for r in np.roots(np.polyder(q[::-1])):
            if abs(r.imag) < 1e-7 and 0 < r.real < 1:
                v = float(np.polyval(q[::-1], r.real)); best = v if best is None or v > best else best
    c2 = c1 + (np.ceil(best*N)/N - best + 5e-16)
    for nm, c in (("plain", c0), ("beyond", c2)):
        a = recs(RM.space, c); b = recs(space, c); keys = {o["key"] for o in b}
        ok(f"space {nm}: short form = the real space", strip(a) == strip(b) and keys == {"cp", "cq", "cross", "pieces"} and all(o["evaluated"] > 0 for o in b), dict(real=len(a), short=len(b)))
        if nm == "beyond": ok("space beyond: a drop is seen", sum(o["dropped"] for o in b if o["key"] == "cross") >= 1)
    ok("points: counted", all(o["evaluated"] > 0 for o in recs(o_pts, c0)))
    n = N//8; z = np.zeros(2, int); far = c0 - c0.mean() + complex(.5 + n/N, .5); near = c0 - c0.mean() + complex(.5, .5); mv = np.array([n, 0])
    b, c = homing(near, z, z, N); ok("home: not far", b is None and c is near)
    b, c = homing(far, z, mv, N); ok("home: shifted", b is not None and c is b and np.array_equal(b, far - complex(*mv)/N))
    b, c = homing(far, z, z, N); ok("home: built and not taken", b is not None and c is far)
    try: homing(far, z, mv + 1, N); ok("home: wrong cells refused", False)
    except AssertionError: ok("home: wrong cells refused", True)
    # comparison: made records
    def rec(step, site, key="cq", via="", **kw): return dict(step=step, site=site, key=key, via=via, **{k: 0 for k in INTS}, **{k: 0.0 for k in MAXS}) | dict(calls=1, evaluated=5) | kw
    K = [rec(1, "step_with_kn:step:3"), rec(1, "step_with_kn:step:9"), rec(1, "step_with_kn:step:3", "p")]
    J = [rec(1, "kazoe_jotai.py:o_pm:1"), rec(1, "kazoe_jotai.py:o_p1:2"), rec(1, "kazoe_jotai.py:o_pts:3", "p")]
    w = lambda j, k: word([compare(j, k)]*3)[0]
    ok("compare: equal", w(J, K) == "出せる（一致）")
    ok("compare: one drop more", w([dict(J[0], dropped=1)] + J[1:], K) == "一部だけ")
    ok("compare: one record missing", w(J[1:], K) == "一部だけ")
    ok("compare: origins swapped", w([dict(J[0], evaluated=6), J[1], J[2]], [K[0], dict(K[1], evaluated=6), K[2]]) == "一部だけ")
    ok("compare: nothing equal", w([dict(o, evaluated=6) for o in J], K) == "出せない")
    ok("compare: unknown caller", w(J, K + [rec(1, "x.py:f:1")]).startswith("語なし"))
    # cut run: only steps 0..n are compared, and a missing state up to n stops (made records and empty files in a new directory under OUT)
    wn = lambda j, k: w(upto(j, 1), upto(k, 1))
    after = K + [rec(2, "step_with_kn:step:3")]
    ok("cut: records after n are not compared", wn(J, after) == "出せる（一致）" and w(J, after) != "出せる（一致）")
    ok("cut: a difference at step n is seen", wn([dict(J[0], dropped=1)] + J[1:], K) == "一部だけ")
    ok("cut: home booked to step n is not compared", wn(J, K + [rec(1, "run980.py:shift:1")]) == "出せる（一致）")
    ok("cut: home before step n is compared", wn(J, K + [rec(0, "run980.py:shift:1")]) == "一部だけ")
    os.makedirs(out, exist_ok=True); fake = tempfile.mkdtemp(prefix="nise_", dir=out)
    for f in ("s_000", "s_001", "s_002", "st_001", "st_002"): open(f"{fake}/{f}.npz", "w").close()
    def stops():
        try: need_states(fake, 2); return False
        except AssertionError: return True
    ok("cut: states up to n accepted", not stops())
    for f in ("s_002", "st_002"):
        os.rename(f"{fake}/{f}.npz", f"{fake}/{f}.nuki"); ok(f"cut: missing {f} at n stops", stops()); os.rename(f"{fake}/{f}.nuki", f"{fake}/{f}.npz")
    # restricted output of an original run: fixed rows, nothing but the two counts
    moto = shibori(J, 1); yoso = shibori([dict(o, evaluated=99, calls=7, snapped=3) for o in J] + [rec(0, "kazoe_jotai.py:o_home:1")], 1)
    ok("restricted: evaluated counts and a call of home do not show", moto == yoso and len(moto) == 2*len(KEYS)*2 and all(len(r) == 5 for r in moto))
    q = shibori(J + [rec(0, "kazoe_jotai.py:o_home:1", dropped=2, longest_dropped=3e-16)], 1)
    ok("restricted: a drop of home is summed into its step", [r for r in q if r[3]] == [[0, "cq", True, 2, 3e-16]] and "home" not in json.dumps(q))
    for r in res: print(json.dumps(r, default=int))
    good = len(res) == 23 and all(r["ok"] for r in res); print("controls:", sum(r["ok"] for r in res), "of", len(res), "passed")
    os.makedirs(out, exist_ok=True); json.dump(dict(kazoe_sha256=sha(KAZOE), jotai_sha256=sha(os.path.abspath(__file__)), controls=res), open(out + "/taisho.json", "w"), indent=1, default=int)
    return 0 if good else 1

def main(a):
    flag = "--hashiri" in a; full = "--nagashinaoshi" in a; a = [q for q in a if q not in ("--hashiri", "--nagashinaoshi")]
    out, mode = a[0], a[1]
    if mode in ("kazoe", "awase") and not flag: print("NOT STARTED: run directories are opened only with --hashiri", file=sys.stderr); return 2
    if mode == "taisho": return taisho(os.path.abspath(out), os.path.abspath(a[2]))
    if mode == "kazoe":
        try: return kazoe(out, os.path.abspath(a[2]), a[3], int(a[4]) if len(a) > 4 else None, full)
        except BaseException as e:                 # the text of an exception may carry values of the states
            if full: raise
            print("stopped:", type(e).__name__, file=sys.stderr); return 3
    if mode == "awase": return awase(os.path.abspath(out), a[2:])
    raise SystemExit("MODE is taisho, kazoe or awase")

if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
