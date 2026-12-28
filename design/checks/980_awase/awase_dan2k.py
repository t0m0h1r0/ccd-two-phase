"""段 2 の読みの台本 a・b の突き合わせ 11 回目（全部）：決め 1〜46（KETTEI_dan2.md、880f4b48）。作った入力と偽の門だけ。実の走りの物は読まない。
python -I awase_dan2k.py <moto の置き場> <空の置き場（無いこと）>
前の回までの場合の全部と、cells の型の場合。足しは新しい物から流し、425 秒で残りを打ち切る。古い main の場合（2 回目の分）は 500 秒まで。"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True
import io, json, math, copy, hashlib, shutil, subprocess, importlib.util, contextlib, collections, itertools, time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(HERE + "/../../..")
VA, VB = "664aafc2d2b8aff00d6c15e224b674ecff8b3009", "0ff6a9fc5115e22499bf56314fca8eedc9c80a6e"
T0, LIMIT, LIMIT_N = time.time(), 500, 425
FAKE = '''"""偽の門（突き合わせ専用）。git を呼ばない。allow.txt に在る組だけを許す"""
import os
NISE = True
HERE = os.path.dirname(os.path.abspath(__file__))
def require_open(table_version, group, repo=None):
    with open(os.path.join(HERE, "calls.txt"), "a") as f: f.write("FAKE %s %s\\n" % (table_version, group))
    with open(os.path.join(HERE, "allow.txt")) as f: ok = f.read().split()
    if group not in ok: raise SystemExit("FAKE-GATE: not permitted " + group)
    return "0" * 40
'''
GS1, GS2, GM = "980-S-dan1", "980-S-dan2", "980-M4abc-dan2"
R1, R2, R4, R5, R6, NASHI = (1, "判定不能"), (2, "未達"), (4, "未達"), (5, "未達"), (6, "条件付き"), (None, None)


def load(path, name):
    s = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


def put(f, s):
    with open(f, "w") as h:
        h.write(s)


def main(moto, oki):
    moto, oki = os.path.abspath(moto), os.path.abspath(oki)
    os.makedirs(oki)
    tree = oki + "/tree"
    ops, da, db = tree + "/tools/ops", tree + "/design/checks/980_yomi_a", tree + "/design/checks/980_yomi_b"
    for d in (ops, da, db):
        os.makedirs(d)
    for rev, sub, names in ((VA, "980_yomi_a", ("yomi_a.py", "yomi_a2.py", "tameshi_a2.py", "tameshi_a3.py")), (VB, "980_yomi_b", ("yomi_b.py", "yomi_b_dan2.py"))):
        for n in names:
            data = subprocess.run(["git", "-C", REPO, "show", f"{rev}:design/checks/{sub}/{n}"], capture_output=True, check=True).stdout
            with open(f"{tree}/design/checks/{sub}/{n}", "wb") as f:
                f.write(data)
    put(ops + "/open_gate.py", FAKE)
    put(ops + "/allow.txt", "")
    os.environ["PATH"] = "/nai"
    try:
        subprocess.run(["git", "--version"])
        raise SystemExit("git が呼べる：止める")
    except OSError:
        print("git は呼べない：True")
    kotei, table = moto + "/kotei980.json", moto + "/980_LINES.md"

    A = load(da + "/yomi_a2.py", "yomi_a2_awase")
    B = load(db + "/yomi_b_dan2.py", "yomi_b2_awase")
    Y, A1 = B.Y, A.A1

    A.gate()
    f = Y.mon()
    calls = open(ops + "/calls.txt").read().split("\n")
    ok = f.__code__.co_filename == ops + "/open_gate.py" and f.__globals__.get("NISE") is True and Y.ROOT == tree
    ok = ok and len([c for c in calls if c.startswith("FAKE ")]) == 2 and A.gate()[0] == {}
    print("偽の門が使われる（a・b とも、同じ木の物）：", ok)
    if not ok:
        raise SystemExit("偽の門が使われていない：止める")
    hs, ks = A1.sha_file(table), A1.sha_file(kotei)
    kz = json.load(open(kotei, encoding="utf-8"))
    print("表の SHA-256 が固定の値：", hs == A.HYOU_SHA == kz["hyou"]["SM"]["v"])

    # ---- 覚え（中身が同じなら同じ値）
    memo, keyd = {}, {}
    cq0, bn0, npz0 = A1.curve_quantities, A1.bn_value, Y.npz

    def cq(d, C, areas):
        k = ("cq", keyd.get(d, d), C["M"], C["R"], A1.N, tuple(areas))
        if k not in memo:
            memo[k] = cq0(d, C, areas)
        return memo[k]

    def bna(c, g):
        k = ("bnA", c.tobytes(), g)
        if k not in memo:
            memo[k] = bn0(c, g)
        return memo[k]

    def npz(f, *na):
        if not os.path.isfile(f):
            return npz0(f, *na)
        d, base = os.path.split(f)
        k = ("npz", keyd.get(d, d), base, na)
        if k not in memo:
            memo[k] = npz0(f, *na)
        return memo[k]
    A1.curve_quantities, A1.bn_value, Y.npz = cq, bna, npz
    for name in ("atsuryoku", "katachi", "menseki", "BN"):
        def pure(fn=getattr(Y, name), name=name):
            def g(*a):
                k = (name,) + tuple(v.tobytes() if hasattr(v, "tobytes") else v for v in a)
                if k not in memo:
                    memo[k] = fn(*a)
                return memo[k]
            return g
        setattr(Y, name, pure())

    # ---- 作り
    TA = load(da + "/tameshi_a2.py", "tameshi_a2_awase")
    np = TA.np
    MK = TA.Make(A, kotei, table)
    uniq = itertools.count()

    def gate_log(d, ks_):
        put(d + "/gate.jsonl", "".join('{"k": %d}\n' % k for k in ks_))
        with open(d + "/deguchi.json") as h:
            j = json.load(h)
        j["gate_sha256"] = A1.sha_file(d + "/gate.jsonl")
        put(d + "/deguchi.json", json.dumps(j))

    def write(root, name, sp):
        sp = dict(sp)
        more0, start = sp["more"], sp.get("start")

        def more(d):
            gate_log(d, [1] + list(range(10, sp["M"] + 1, 10)))
            if more0:
                more0(d)
        sp["more"] = more
        d = f"{root}/{name}"
        keyd[d] = (name, tuple((k, v.tobytes()) for k, v in sorted(sp["curves"].items())), tuple((k, v.tobytes()) for k, v in sorted(sp["mids"].items())),
                   sp["cells_from"], None if start is None else start.tobytes(), next(uniq) if more0 else None)
        keep = MK.start[name]
        if start is not None:
            MK.start[name] = (start, keep[1])
        try:
            MK.write(root, name, sp)
        finally:
            MK.start[name] = keep

    dan1, dan2 = oki + "/dan1", oki + "/dan2"
    os.makedirs(dan1)
    os.makedirs(dan2)
    base = {}
    for n in A.NAMES["M4"] + A.NAMES["S"] + A.DAN1:
        base[n] = MK.base(n)
        write(dan1 if "_24_" in n else dan2, n, base[n])
    for d in "lh":
        shutil.copytree(f"{dan1}/S0_{d}_24_1", f"{dan1}/S1_{d}_24_1", copy_function=os.link)     # 読んではいけない物
    assert sorted(A.NAMES["S"]) == sorted(B.S_NA) and sorted(A.NAMES["M4"]) == sorted(B.M_NA) and sorted(A.DAN1) == sorted(B.AITE)

    def a_read(n, root):
        return (A.read_dan1 if "_24_" in n else A.read_run)(f"{root}/{n}", n, ks)

    def b_aite(n, root):
        return B.Aite(root, n, hs, kz, ks)

    def b_one(n, root, aite):
        """yomi_b_dan2.main の、走り 1 本の所の写し"""
        q = B.Hashiri2(root, n, hs, kz, ks)
        if q.complete:
            B.ateru(q, aite)
        B.go(q, aite)
        if q.kata == "S2":
            for x in (aite[f"S0_{n.split(chr(95))[1]}_24_1"], aite[n.replace("_36_", "_24_")]):
                for aru, na in ((x.u_nan, "u_rho"), (x.head_nan, "head")):
                    if aru:
                        q.chui.append(f"dan1 の相手 {x.name} の {na} に有限でない数（NaN・inf）が在る")
        dame = q.kata == "S2" and not (aite[f"S0_{n.split('_')[1]}_24_1"].complete and aite[n.replace("_36_", "_24_")].complete)
        if q.complete and dame:
            q.chui.append("dan1 の相手が欠けて、線 6 と床が出ない")
            if q.word != "未達":
                q.complete, q.row, q.word = False, 1, "判定不能"
                q.wake.append("線 6 の入力（dan1）が欠けた")
        q.deta = q.complete and not dame
        return q

    areads = {n: a_read(n, dan1 if "_24_" in n else dan2) for n in base}
    aite0 = {n: b_aite(n, dan1) for n in B.AITE}
    ab = {n: A.judge_run(n, areads)[0] for n in A.NAMES["M4"] + A.NAMES["S"]}
    bb = {n: b_one(n, dan2, aite0 if n.startswith("S") else {}) for n in B.S_NA + B.M_NA}

    def a_norm(x):
        m = x.get("mado") or {}
        return dict(complete=x["complete"], row=x["row"], word=x["word"], lines={k: (v["pass"], v["worst"]) for k, v in x["lines"].items()},
                    F=x["F"], ident=x["ident_dn_max"], p_RA=x["p_RA_max"], p_R=x["p_nominalR_max"], slope=m.get("katamuki_24_36"), note=x["note"])

    def b_norm(q):
        return dict(complete=q.deta, row=q.row, word=q.word, lines={k: (v["pass"], v["worst"]) for k, v in q.lines.items()},
                    F=q.F if q.kata == "S2" else None, ident=q.ident, p_RA=q.pA, p_R=q.pR, slope=q.slope, note="・".join(q.wake + q.chui) + (q.fail or ""))

    def same_num(u, v, tol):
        return u is None and v is None if u is None or v is None else math.isclose(u, v, rel_tol=1e-6, abs_tol=tol)

    def run_diff(x, y):
        """(語の違い, 線の違い, 数の違い, 欄 complete の違い)"""
        go_ = [k for k in ("row", "word") if x[k] != y[k]]
        ln = [f"線{k}" for k in x["lines"] if x["lines"][k][0] != y["lines"][k][0]]
        nu = [f"線{k}.worst" for k in x["lines"] if x["lines"][k][0] == y["lines"][k][0] and not same_num(x["lines"][k][1], y["lines"][k][1], 1e-15)]
        nu += [k for k in ("F", "ident", "p_RA", "p_R", "slope") if not same_num(x[k], y[k], 1e-16 if k in ("F", "slope") else 1e-13)]
        return go_, ln, nu, x["complete"] != y["complete"]

    def sheets(aa, ba, aite):
        r = {}
        for sheet, bk in (("S", "S"), ("M4", "MA")):
            x = A.sheet_word(sheet, {n: aa[n] for n in A.NAMES[sheet]})
            y = B.kami_no_go(bk, [ba[n] for n in B.KAMI[bk][1]], list(aite.values()) if bk == "S" else [])
            w = [aa[n]["word"] for n in A.NAMES[sheet]]
            want = "未達" if "未達" in w else "判定不能" if "判定不能" in w else None
            r[sheet] = (x["word"], y["word"], want)
        return r

    results = []

    def compare(label, names, aa, ba, aite, want, notes):
        rec = dict(case=label, runs={}, sheets=sheets(aa, ba, aite), ketsu=want)
        for n in names:
            x, y = a_norm(aa[n]), b_norm(ba[n])
            w = want.get(n)
            rec["runs"][n] = dict(diff=run_diff(x, y), a=[x["row"], x["word"]], b=[y["row"], y["word"]],
                                  al=[k + ("" if v[0] else "外") for k, v in x["lines"].items() if v[0] is not None], bl=[k + ("" if v[0] else "外") for k, v in y["lines"].items() if v[0] is not None],
                                  complete=[x["complete"], y["complete"]], nums={k: [x[k], y[k]] for k in ("F", "slope")},
                                  akime=w is None or (x["row"], x["word"]) == w, bkime=w is None or (y["row"], y["word"]) == w,
                                  anote=x["note"][:140], bnote=y["note"][:200], notes=[all(t in x["note"] for t in notes[0]), all(t in y["note"] for t in notes[1])] if notes else [True, True])
        results.append(rec)

    compare("zenbu", A.NAMES["M4"] + A.NAMES["S"], ab, bb, aite0, {**{n: R6 for n in A.NAMES["M4"]}, **{n: NASHI for n in A.NAMES["S"]}}, None)

    # ---- 場合
    V, E0, GA, LEN, R = TA.V, TA.E0, TA.GAMMA, TA.LEN, TA.R
    kk = (2 * E0 - 0.001 / 720 + 2 * GA * LEN + 0.001 / 720) * (1000 + 2 * 1200) * 2.0 ** -53
    p = TA.put
    a, c, b, b3 = "MA_h_36_2", "MC_l_36_1", "S2_l_36_2", "S3_h_36_1"
    e, z = "S2_l_24_2", "S0_l_24_1"
    e36, US = 0.5 * MK.bn[b], math.sqrt(GA / R) / 1000
    g = lambda M, N: math.sqrt(1e-24 * M / 0.01) * 2e-18
    Fof = lambda u: 180 * (3e-16 + g(720, 36)) + 10 * u
    edge = (e36 / 100 - Fof(0)) / 10

    cut = lambda *tail: (lambda s: s.update(rows=lambda q: q[:300] + list(tail)))
    rows = lambda f: (lambda s: s.update(rows=f))
    head = lambda **k: (lambda s: s["head"].update(k))

    def both(*f):
        """替え方を重ねる。rows と more は、前の物の後に当てる"""
        def go(s):
            for h in f:
                r0, m0 = s["rows"], s["more"]
                h(s)
                r1, m1 = s["rows"], s["more"]
                if r0 and r1 is not r0:
                    s["rows"] = lambda q, r0=r0, r1=r1: r1(r0(q))
                if m0 and m1 is not m0:
                    s["more"] = lambda d, m0=m0, m1=m1: (m0(d), m1(d))
        return go

    def rec(k, f):
        def go(q):
            f(next(x["rec"] for x in q if isinstance(x, dict) and x.get("rec", {}).get("k") == k))
            return q
        return rows(go)

    def headrow(f):
        def go(q):
            f(q[0]["head"])
            return q
        return rows(go)
    more = lambda f: (lambda s: s.update(more=f))
    rm = lambda *f: more(lambda d: [os.remove(f"{d}/{v}") for v in f])
    seam = lambda x: (lambda s: (p(s["phi"], 9, 0.0), p(s["seam"], 9, x)))
    seam4 = lambda f: (lambda s: (p(s["phi"], 9, 0.0), p(s["seam"], 9, -f * V / 1000), p(s["phi"], 19, f * V / 1000), p(s["seam"], 19, f * V / 1000)))
    slope = lambda q: (lambda s: s.update(u=[e36 * 1.5 ** q] * 321))
    flat = lambda u, n: (lambda s: s.update(u=[u] * n))
    out7 = lambda s: p(s["spd"], 1, 1.01 * US)
    DIED = dict(died=298, why="RuntimeError: stop line not reached")
    died = cut(DIED)
    torn = cut('{"died": 298, "wh')
    lost = more(lambda d: shutil.rmtree(d))
    nan_log = rec(7, lambda q: q["E_step"].update(after=float("nan")))

    def npz_edit(f, fn):
        def go(d):
            with np.load(f"{d}/{f}") as h:
                q = {i: np.array(h[i]) for i in h.files}
            fn(q)
            os.remove(f"{d}/{f}")                                   # hard link の相手は替えない
            np.savez(f"{d}/{f}", **q)
        return more(go)
    nan_npz = lambda f, key: npz_edit(f, lambda q: q.update({key: q[key] * np.nan}))

    def deg(fn):
        def go(d):
            with open(d + "/deguchi.json") as h:
                j = json.load(h)
            fn(j)
            put(d + "/deguchi.json", json.dumps(j))
        return more(go)
    sha_bad = deg(lambda j: j.update(log_sha256="0"))

    c3, z3 = MK.start[b3]
    sc = lambda f: z3 + (c3 - z3) * f
    t = 2 * np.pi * np.arange(24) / 24
    t = t + 0.02 * np.sin(2 * t + 0.7)
    hump = MK.coef(z3 + R * (1 + 3e-5 * np.cos(2 * t)) * np.exp(1j * t))
    hump = z3 + (hump - z3) * math.sqrt(A1.Curve(c3).A / A1.Curve(hump).A)

    def mawasu(n):
        c_, z_ = MK.start[n]
        return lambda s: s.update(start=z_ + (c_ - z_) * np.exp(1e-6j))
    za = MK.start[a][1]
    ta = 2 * np.pi * np.arange(24) / 24
    qa = R / math.sqrt(1 + (0.05 ** 2 + 0.03 ** 2) / 2)
    kaku = MK.coef(za + qa * (1 + 0.05 * np.cos(2 * (ta - 0.3)) + 0.03 * np.cos(3 * (ta - 1.1))) * np.exp(1j * ta))   # 角度で等間隔（弧長でない）

    CASES = []

    def case(label, edits, want, look=None, notes=None):
        if not isinstance(want, dict):
            want = {n: want for n in (look or [n for n in edits if "_36_" in n])}
        CASES.append((label, edits, want, look or [n for n in edits if "_36_" in n], notes))

    NAN = (["NaN"], ["有限でない"])
    # 線と語（前の場合）
    case("E に 2V/1000", {a: lambda s: p(s["seam"], 9, 2 * V / 1000)}, R5)
    case("K_n/2", {a: seam(kk / 2)}, R6)
    case("1.01 K_n", {a: seam(1.01 * kk)}, R5)
    case("d_n=Phi_n/2", {a: lambda s: p(s["d"], 9, 0.0005 / 720)}, R5)
    case("線3 1.01", {c: seam(-1.01 * V / 100)}, R5)
    case("線3 0.99", {c: seam(-0.99 * V / 100)}, R6)
    case("線4 1.01", {a: seam4(1.01)}, R5)
    case("線4 0.99", {a: seam4(0.99)}, R6)
    case("L0 の継ぎ目", {a: lambda s: p(s["L0"], 10, LEN + 5e-5)}, R5)
    case("行3 散逸", {a: lambda s: (s.update(phi=[1e-9] * 720), p(s["seam"], 9, V / 100))}, (3, "判定不能"))

    def still(s):
        f = s["phi"][0] / GA
        s["L0"][:] = [LEN - n * f for n in range(720)]
        s["L1"][:] = [LEN - (n + 1) * f for n in range(720)]
    case("行3 E の幅", {a: still}, (3, "判定不能"))
    case("行4", {a: lambda s: (s.update(n_pts=10 ** 9), p(s["seam"], 9, V / 500))}, (4, "判定不能"))
    # 決め 2
    case("決め2 M4 done が無い", {a: cut()}, R1)
    case("決め2 M4 paused で終わる", {a: cut(dict(paused=298))}, R1)
    case("決め2 M4 NOT RUN（置き場なし）", {a: lost}, R1)
    case("決め2 S done が無い", {b3: cut()}, R1)
    case("決め2 S NOT RUN", {b3: lost}, R1)
    case("決め2 M4 done と歩の不足", {a: cut(dict(done=True, E_next=[0.0, 0.0]))}, R1)
    case("決め2 M4 歩の欠け", {a: rows(lambda q: q[:50] + q[51:])}, R1)
    case("決め2 M4 欄の欠け", {a: rec(7, lambda q: q["kn"].pop("dA"))}, R1)
    case("決め2 M4 E_next が無い", {a: rows(lambda q: q[:-1] + [dict(done=True)])}, R1)
    case("決め2 M4 読めない行", {a: rows(lambda q: q[:5] + ["{x"] + q[5:])}, R1)
    case("決め2 欠けと線の外の 2 本（M4）", {a: cut(), c: seam(-1.01 * V / 100)}, {a: R1, c: R5})
    case("決め2 欠けと線の外の 2 本（S）", {b3: cut(), b: out7}, {b3: R1, b: R4})
    # 決め 3・4
    case("決め3 M4 died", {c: died}, R2)
    case("決め3 M4 died ほかの訳", {a: cut(dict(died=298, why="points outside, phase area, or a number that is not finite"))}, R2)
    case("決め3 died と頭の違い", {a: both(died, head(muL=0.02))}, R2, notes=(["頭"], ["頭"]))
    case("決め3 died と hyou の違い", {a: both(died, head(hyou="0" * 64))}, R2)
    case("決め3 died と欄の欠け", {a: rows(lambda q: (q[5]["rec"]["kn"].pop("dA"), q[:300] + [DIED])[1])}, R2)
    case("決め3 died と head の行が読めない", {a: rows(lambda q: ["{x"] + q[1:300] + [DIED])}, R2)
    case("決め3 died と head の行が無い", {a: rows(lambda q: q[1:300] + [DIED])}, R2)
    case("決め3 S died と頭の違い", {b3: both(died, head(muL=0.02))}, R1)
    case("決め4 M4 書きかけの died", {a: torn}, R2)
    case("決め4 書きかけの died と頭の違い", {a: both(torn, head(muL=0.02))}, R2)
    case("決め4 字下げした書きかけの died", {a: cut('  {"died": 298, "wh')}, R2)
    case("決め4 S の書きかけの died", {b3: torn}, R1)
    # 決め 5
    case("決め5 M4 NaN（died なし、欠けなし）", {a: nan_log}, R2)
    case("決め5 NaN と欄の欠け", {a: rec(7, lambda q: (q["E_step"].update(after=float("nan")), q["kn"].pop("work_e")))}, R1, notes=NAN)
    case("決め5 NaN と歩の欠け", {a: both(nan_log, rows(lambda q: q[:50] + q[51:]))}, R1, notes=NAN)
    case("決め5 NaN と done なし", {a: both(cut(), nan_log)}, R1)
    case("決め5 NaN と頭の違い", {a: both(nan_log, head(muL=0.02))}, {}, [a], notes=NAN)
    case("決め11 log の NaN と状態のファイルの欠け", {a: both(nan_log, rm("st_500.npz"))}, R2, notes=NAN)
    case("決め11 log の NaN と deguchi の欠け", {a: both(nan_log, rm("deguchi.json"))}, R2, notes=NAN)
    case("決め11 log の NaN と gate.jsonl の欠け", {a: both(nan_log, rm("gate.jsonl"))}, R2, notes=NAN)
    case("決め11 log の NaN と記録の area の違い", {a: both(nan_log, rec(9, lambda q: q.update(area=q["area"] * (1 + 1e-6))))}, R2)
    case("決め11 log の NaN と cells の違い", {a: both(nan_log, rec(9, lambda q: q.update(cells=[1, 0])))}, R2)
    case("決め11 log の NaN と work≠0", {a: both(nan_log, rec(9, lambda q: q.update(work=1e-9)))}, R2)
    # 決め 6
    case("決め6 状態の s の y1 に NaN", {a: nan_npz("s_400.npz", "y1")}, R2)
    case("決め6 状態の s の c1 に NaN", {a: nan_npz("s_400.npz", "c1")}, R2)
    case("決め6 状態の st の cm に NaN", {c: nan_npz("st_400.npz", "cm")}, R2)
    case("決め6 始めの状態 s_000 の c1 に NaN", {a: nan_npz("s_000.npz", "c1")}, R2)
    case("決め6 始めの状態 s_000 の y1 に NaN", {a: nan_npz("s_000.npz", "y1")}, R2)
    case("決め6 状態の NaN と別の状態の欠け", {a: both(nan_npz("s_400.npz", "y1"), rm("s_401.npz"))}, R1, notes=NAN)
    case("決め6 状態の NaN と deguchi の欠け", {a: both(nan_npz("s_400.npz", "y1"), rm("deguchi.json"))}, R1, notes=NAN)
    case("決め6 状態の NaN と欄の欠け", {a: both(nan_npz("s_400.npz", "y1"), rec(7, lambda q: q["kn"].pop("work_e")))}, R1, notes=NAN)
    case("決め6 使わない欄だけの NaN", {a: rec(7, lambda q: q.update(e_H=float("nan")))}, R6)
    case("決め6 S の状態の NaN", {b3: nan_npz("st_400.npz", "ym")}, R1)
    case("決め6 S の log の NaN", {b3: rec(3, lambda q: q.update(u_rho=float("nan")))}, R1)
    # 決め 7
    case("決め7 24 が 1e-11 以下と線7 の外", {e: flat(1e-11, 321), b: out7}, R4, [b])
    case("決め7 24 が 1e-11 以下と線8 の外", {e: flat(1e-11, 321), b: lambda s: s["curves"].update({100: MK.start[b][1] + (MK.start[b][0] - MK.start[b][1]) * (1 + 5e-12)})}, R4, [b])
    case("決め7 24 が 1e-11 ちょうど", {e: flat(1e-11, 321)}, (2, "判定不能"), [b])
    case("決め7 24 が .25 まで 1e-11、後で大", {e: both(flat(1e-11, 321), lambda s: p(s["u"], 200, e36 * 1.5 ** 4))}, (6, "未達"), [b])
    case("決め7 傾き 1.7 と線7 の外", {e: slope(1.7), b: out7}, R4, [b])
    case("決め7 読めないと線7 の外", {z: flat(edge * 1.001, 321), b: out7}, R4, [b])
    # 窓と傾き
    case("傾き 1.9", {e: slope(1.9)}, NASHI, [b])
    case("傾き 1.8+1e-9", {e: slope(1.8 + 1e-9)}, NASHI, [b])
    case("傾き 1.8-1e-9", {e: slope(1.8 - 1e-9)}, (6, "未達"), [b])
    case("傾き 1.7", {e: slope(1.7)}, (6, "未達"), [b])
    case("24 の 81 歩め", {e: both(slope(1.7), lambda s: p(s["u"], 81, e36 * 1.5 ** 4))}, (6, "未達"), [b])
    case("24 の 80 歩め", {e: both(slope(1.7), lambda s: p(s["u"], 80, e36 * 1.5 ** 4))}, NASHI, [b])
    case("36 が 1e-11 ちょうど", {b: flat(1e-11, 721)}, NASHI)
    case("100F が少し上", {z: flat(edge * 1.001, 321)}, (5, "判定不能"), [b])
    case("100F が少し下", {z: flat(edge * 0.999, 321)}, NASHI, [b])
    case("読めないと傾き 1.7", {z: flat(edge * 1.001, 321), e: slope(1.7)}, (5, "判定不能"), [b])
    case("S0 の .25 より後", {z: lambda s: p(s["u"], 81, 1e-9)}, NASHI, [b])
    case("e_n が大きい", {b: lambda s: s.update(dual=1e-11)}, (5, "判定不能"))
    case("36 の 181 歩め", {b: lambda s: p(s["u"], 181, 1.03 * MK.bn[b])}, R4)
    case("線7 u 1.03", {b3: lambda s: p(s["u"], 720, 1.03 * MK.bn[b3])}, R4)
    case("線7 u 1.01", {b3: lambda s: p(s["u"], 720, 1.01 * MK.bn[b3])}, NASHI)
    case("線7 速さ 1.01", {b3: lambda s: p(s["spd"], 1, 1.01 * US)}, R4)
    case("線7 速さ 0.99", {b3: lambda s: p(s["spd"], 1, 0.99 * US)}, NASHI)
    case("線8 面積", {b3: lambda s: s["curves"].update({100: sc(1 + 5e-12)})}, R4)
    case("線8 形", {b3: lambda s: s["curves"].update({100: hump})}, R4)
    case("線8 名目の R", {b3: lambda s: s["curves"].update({k: sc(1 + min(k, 4) * 0.6e-6) for k in range(1, 721)})}, R4)
    case("線8 R_A", {b3: lambda s: s["curves"].update({99: sc(1 + 1.5e-6), 100: sc(1 - 1.5e-6)})}, R4)
    case("cells が替わる", {b3: lambda s: s.update(cells_from=100)}, NASHI)
    # 決め 8・9 と足し
    for q_, nm in ((z, "S0"), (e, "24 の S2")):
        for lab, ed in (("欠け（done なし）", cut()), ("置き場なし", lost), ("died", cut(DIED)), ("書きかけの died", cut('{"died": 1, "wh')), ("u_rho の欄", rec(3, lambda q: q.pop("u_rho"))),
                        ("歩の欠け", rows(lambda q: q[:50] + q[51:])), ("NaN", rec(3, lambda q: q.update(u_rho=float("nan")))), (".25 より後の NaN", rec(200, lambda q: q.update(u_rho=float("nan")))),
                        ("頭の違い", head(muL=0.02)), ("deguchi なし", rm("deguchi.json")), ("log の SHA 違い", sha_bad)):
            case(f"決め8 {nm}：{lab}", {q_: ed}, R1, [b])
        case(f"決め9足し {nm} が欠けと線7 の外", {q_: cut(), b: out7}, R4, [b], (["窓も当てられない"], ["dan1"]))
        case(f"決め9足し {nm} の SHA 違いと線7 の外", {q_: sha_bad, b: out7}, R4, [b])
        case(f"相手 {nm} の状態と gate.jsonl が無い（開かない物）", {q_: more(lambda d: [os.remove(f"{d}/{v}") for v in os.listdir(d) if v not in ("log", "deguchi.json")])}, NASHI, [b])
        # 決めに字の無い、相手の側の照らし（期待は置かず、両方を比べるだけ）
        for lab, ed in (("deguchi の name 違い", deg(lambda j: j.update(name="x"))), ("deguchi の steps 違い", deg(lambda j: j.update(steps=1))), ("lines の行が無い", rows(lambda q: [q[0]] + q[2:])),
                        ("head の start_sha256 が無い", headrow(lambda h: h.pop("start_sha256"))), ("umax_H の欄", rec(3, lambda q: q.pop("umax_H"))), ("読めない行", rows(lambda q: q[:5] + ["{x"] + q[5:]))):
            case(f"字の無い所 {nm}：{lab}", {q_: ed}, R1 if lab.split()[0] in ("deguchi", "lines", "head") else {}, [b])
    case("決め8 傾き 1.7 と S0 の欠け", {z: cut(), e: slope(1.7)}, R1, [b])
    case("決め8 S0 の欠けと 36 が 1e-11", {z: cut(), b: flat(1e-11, 721)}, R1, [b])
    case("決め8 S0 の欠けと 24 が 1e-11 以下", {z: cut(), e: flat(1e-11, 321)}, R1, [b])
    case("決め8 S0 の欠けは S3 に及ばない", {z: cut()}, {b: R1, b3: NASHI}, [b, b3])
    # 決め 10（M4 の a と、S の b・b3）
    for x, nm in ((a, "M4"), (b3, "S3")):
        for k, v in dict(load=True, DEEP=1, CQ=0.02, kazu=dict(file="x"), start_sha256="0" * 64, NTH=1, T=2.0, ten=128, force=True, U=[0.1, 0.0]).items():
            case(f"決め10 {nm} 頭の {k}", {x: head(**{k: v})}, R1)
        for k in ("load", "DEEP", "CQ", "kazu", "start_sha256", "NTH"):
            case(f"決め10 {nm} 頭の {k} が無い", {x: headrow(lambda h, k=k: h.pop(k))}, R1)
        case(f"決め10 {nm} work≠0", {x: rec(7, lambda q: q.update(work=1e-9))}, R1)
        case(f"決め10 {nm} 記録の area（歩 0）", {x: rec(0, lambda q: q.update(area=q["area"] * (1 + 2e-9)))}, R1)
        case(f"決め10 {nm} 記録の area（歩 9）", {x: rec(9, lambda q: q.update(area=q["area"] * (1 + 2e-9)))}, R1)
        case(f"決め10 {nm} log の cells が状態と違う", {x: rec(7, lambda q: q.update(cells=[1, 0]))}, R1)
        case(f"決め10 {nm} log の cells の欄が無い", {x: rec(7, lambda q: q.pop("cells"))}, R1)
        case(f"決め10 {nm} 状態の cells が始めから 0 でない", {x: npz_edit("s_000.npz", lambda q: q.update(cells=np.array([1, 0])))}, R1)
        case(f"決め10 {nm} 始めの曲線が表の形でない", {x: mawasu(x)}, R1)
    case("決め10 M4 始めの節点が弧長で等間隔でない", {a: lambda s: s.update(start=kaku)}, R1)
    # 決めに字の無い、本の走りの照らし（期待は置かず、両方を比べるだけ）
    case("決め17 M4 gate.jsonl の歩が欠ける（SHA は合う）", {a: more(lambda d: gate_log(d, [1]))}, R1, [a])
    case("決め13 M4 deguchi に log_sha256 の欄が無い", {a: deg(lambda j: j.pop("log_sha256"))}, R1, [a])
    case("決め13 M4 deguchi の name 違い", {a: deg(lambda j: j.update(name="x"))}, R1, [a])
    case("決め13 M4 deguchi の steps 違い", {a: deg(lambda j: j.update(steps=1))}, R1, [a])
    case("決め13 M4 lines の行が無い", {a: rows(lambda q: [q[0]] + q[2:])}, R1, [a])
    case("字の無い所 done の行の後に行", {a: rows(lambda q: q + [dict(paused=1)])}, {}, [a])
    case("字の無い所 M4 の bn は要らない・st の ym が無い", {a: npz_edit("st_400.npz", lambda q: q.pop("ym"))}, {}, [a])
    case("決め13 S の bn.json の name 違い", {b3: more(lambda d: put(d + "/bn.json", json.dumps(dict(json.load(open(d + "/bn.json")), name="x"))))}, R1, [b3])
    case("決め10 S の bn.json の B_N 違い", {b3: lambda s: s.update(bn=1 + 1e-9)}, R1)
    case("決め10 S3 の粘性の入れ替え", {b3: head(muL=1e-4, muH=0.01)}, R1)
    case("決め10 MC が 64 点", {c: head(ten=64)}, R1)

    # ---- np.load の覚え（hard link の物は同じ中身）
    load0, npc = np.load, {}

    class Z(dict):
        files = property(lambda s: list(s))

        def __enter__(s):
            return s

        def __exit__(s, *a):
            return False

    RAW = set()                                        # 9 回目：差し替えたファイルは、本物の np.load をそのまま通す

    def load1(f, *a, **k):
        if os.fspath(f) in RAW:
            return load0(f, *a, **k)
        t = os.stat(f)
        key = (t.st_dev, t.st_ino, t.st_mtime_ns, t.st_size)
        if key not in npc:
            with load0(f, *a, **k) as h:
                q = Z((i, np.array(h[i])) for i in h.files)
            for v in q.values():
                v.setflags(write=False)
            npc[key] = q
        return npc[key]
    np.load = load1

    skipped = []

    def run_case(tag, label, names_edited, roots_fn, want, look, notes):
        root = f"{oki}/{tag}"
        os.makedirs(root)
        ar, ai, aa, ba = dict(areads), dict(aite0), dict(ab), dict(bb)
        try:
            roots_fn(root)
            def gawa(w, f_, *g):
                try:
                    return f_(*g)
                except BaseException as ex:
                    raise RuntimeError(f"{w} が落ちた {type(ex).__name__}: {str(ex)[:160]}")
            for n in names_edited:
                ar[n] = gawa("a", a_read, n, root)
                if "_24_" in n:
                    ai[n] = gawa("b", b_aite, n, root)
            again = sorted(set(look) | {n for n in names_edited if "_36_" in n})
            for n in again:
                aa[n] = gawa("a", A.judge_run, n, ar)[0]
                ba[n] = gawa("b", b_one, n, root if n in names_edited else dan2, ai if n.startswith("S") else {})
            compare(label, again, aa, ba, ai, want, notes)
            if "start" in label:
                for n, v in results[-1]["runs"].items():
                    x, y = a_norm(aa[n])["note"], b_norm(ba[n])["note"]
                    v["st"] = ["start_sha256" in x or "始めと違う" in x, "start_sha256" in y or "始めの曲線" in y]
            if "決め39" in label:
                W39 = dict(sha=("始めと違う", "start_sha256"), area=("area", "area"), cells=("cells", "cells"), scells=("cells", "cells"), cells0=("cells", "cells"), katachi=("表の", "表の形"))
                for n, v in results[-1]["runs"].items():
                    x, y = a_norm(aa[n])["note"], b_norm(ba[n])["note"]
                    v["nd"] = {k: [W39[k][0] in x, W39[k][1] in y] for k in label[label.index("[") + 1:label.index("]")].split(",")}
            if ("決め40" in label or "決め42" in label):
                for n, v in results[-1]["runs"].items():
                    x, y = a_norm(aa[n])["note"], b_norm(ba[n])["note"]
                    v["ks"] = ["長さ・形" in x, "形が違う" in y or "点の数" in y]
            if label.startswith(("9 ", "10 ", "11 ")):
                fn = label[label.index("[") + 1:label.index("]")]
                for n, v in results[-1]["runs"].items():
                    x, y = a_norm(aa[n])["note"], b_norm(ba[n])["note"]
                    v["nt"] = [fn[:-4] in x, fn[:-4] in y]
                    v["notes"] = [str(x)[:220], str(y)[:220]]
            if "dsurf" in label:
                print("1a", label, [(n, a_norm(aa[n])["lines"]["1a"], b_norm(ba[n])["lines"]["1a"]) for n in again])
            if "NaN" in label and "使わない" not in label:            # 決め 14：note に書いたか
                for n, v in results[-1]["runs"].items():
                    v["nan"] = ["NaN" in a_norm(aa[n])["note"], "有限でない" in b_norm(ba[n])["note"]]
        except Exception as ex:                                      # 落ちた形も書く
            results.append(dict(case=label, runs={}, sheets={}, ochita=f"{type(ex).__name__}: {str(ex)[:200]}"))
        shutil.rmtree(root, ignore_errors=True)

    # ---- 3 回目の足し：元の走りを hard link で写し、log・gate.jsonl・deguchi.json・状態を替える
    NEW = []

    def src(n):
        return f"{dan1 if '_24_' in n else dan2}/{n}"

    def lines_of(n):
        with open(src(n) + "/log", encoding="utf-8") as h:
            return [json.loads(x) for x in h.read().splitlines()]

    def fresh(f, s):
        os.remove(f)                                   # hard link の相手は替えない
        put(f, s)

    def link(label, n, want, log=(), gate=None, files=None, look=None):
        NEW.append((label, n, want, log, gate, files, look or n))

    def make_link(n, log, gate, files):
        def go(root):
            d = f"{root}/{n}"
            shutil.copytree(src(n), d, copy_function=os.link)
            keyd[d] = keyd[src(n)] if files is None else ("kaeta", next(uniq))     # 状態を替える場合は、覚えた値を使わない
            sha = {}
            if log:
                q = lines_of(n)
                for f_ in log:
                    q = f_(q)
                os.remove(d + "/log")
                with open(d + "/log", "wb") as h:
                    h.write(b"".join((x if isinstance(x, bytes) else (x if isinstance(x, str) else json.dumps(x)).encode()) + b"\n" for x in q))
                sha["log_sha256"] = A1.sha_file(d + "/log")
            if gate:
                with open(d + "/gate.jsonl") as h:
                    g_ = gate(h.read().splitlines())
                fresh(d + "/gate.jsonl", "".join(x + "\n" for x in g_))
                sha["gate_sha256"] = A1.sha_file(d + "/gate.jsonl")
            if sha:
                with open(d + "/deguchi.json") as h:
                    j = json.load(h)
                j.update(sha)
                fresh(d + "/deguchi.json", json.dumps(j))
            if files:
                files(d)
        return go

    def RL(k, f):
        """記録 k の行に f を当てる"""
        def go(q):
            f(next(x["rec"] for x in q if x.get("rec", {}).get("k") == k))
            return q
        return go

    def HL(f):
        def go(q):
            f(q[0]["head"])
            return q
        return go

    def setk(path, v):
        def f(r):
            for k in path[:-1]:
                r = r[k]
            r[path[-1]] = v
        return f

    def popk(path):
        def f(r):
            for k in path[:-1]:
                r = r[k]
            r.pop(path[-1])
        return f

    def fdeg(fn):
        def go(d):
            with open(d + "/deguchi.json") as h:
                j = json.load(h)
            fn(j)
            fresh(d + "/deguchi.json", json.dumps(j))
        return go

    def fnpz(f, fn):
        def go(d):
            with load0(f"{d}/{f}") as h:
                q = {i: np.array(h[i]) for i in h.files}
            fn(q)
            os.remove(f"{d}/{f}")
            np.savez(f"{d}/{f}", **q)
        return go

    def frm(f):
        return lambda d: os.remove(f"{d}/{f}")

    def fbn(d):
        with open(d + "/bn.json") as h:
            j = json.load(h)
        j["name"] = "x"
        fresh(d + "/bn.json", json.dumps(j))

    nan = float("nan")
    base_lines = lines_of(a)
    r7 = next(x["rec"] for x in base_lines if x.get("rec", {}).get("k") == 7)
    r0 = next(x["rec"] for x in base_lines if x.get("rec", {}).get("k") == 0)
    paths = []
    for k, v in r7.items():
        if k == "k":
            continue
        paths.append((k,))
        if isinstance(v, dict):
            paths += [(k, kk_) for kk_ in v]
    used = {("area",), ("u_rho",), ("umax_L",), ("umax_H",), ("E",), ("E_step",), ("E_step", "before"), ("E_step", "after"), ("E_step", "visc"), ("work",), ("dsurf",), ("stop",), ("stop", "theta"), ("stop", "map"), ("cells",), ("kn",)}
    paths = [p_ for p_ in paths if p_ in used or p_[0] == "kn"]
    other = [p_ for p_ in (("u_rho",), ("E_step", "after")) ]
    for path in paths:
        nm = ".".join(path)
        link(f"欄の欠け M4 歩7 {nm}", a, R1, log=[RL(7, popk(path))])
        nk, np_ = (8, ("u_rho",))
        link(f"欄の欠けと別の歩の log の NaN M4 {nm}", a, R1, log=[RL(7, popk(path)), RL(nk, setk(np_, nan))])
        if len(path) == 2 or path in (("area",), ("u_rho",), ("umax_L",), ("umax_H",), ("E",), ("work",), ("dsurf",)):
            link(f"欄の NaN M4 歩7 {nm}", a, {} if path in (("E",), ("dsurf",)) else R2, log=[RL(7, setk(path, nan))])
            link(f"欄の欠け S3 歩7 {nm}", b3, R1, log=[RL(7, popk(path))])
    link("欄の NaN M4 歩7 cells", a, R2, log=[RL(7, setk(("cells",), [nan, 0]))])
    link("欄の NaN S3 歩7 cells", b3, R1, log=[RL(7, setk(("cells",), [nan, 0]))])
    for k in r0:
        if k not in ("k", "cells") and k in ("area", "u_rho", "umax_L", "umax_H", "E"):
            link(f"欄の欠け M4 歩0 {k}", a, R1, log=[RL(0, popk((k,)))])
    link("欄の型 M4 E_step.after が null", a, R1, log=[RL(7, setk(("E_step", "after"), None))])
    link("欄の型 M4 area が文字", a, R1, log=[RL(7, setk(("area",), "x"))])
    link("欄の型 M4 work が true", a, R1, log=[RL(7, setk(("work",), True))])
    link("欄の型 M4 cells の長さ 1", a, {}, log=[RL(7, setk(("cells",), [0]))])
    link("欄の型と別の歩の log の NaN M4 cells の長さ 1", a, {}, log=[RL(7, setk(("cells",), [0])), RL(8, setk(("u_rho",), nan))])
    link("欄の型と別の歩の log の NaN M4 work が null", a, R1, log=[RL(7, setk(("work",), None)), RL(8, setk(("u_rho",), nan))])
    enx = lambda v: (lambda q: q[:-1] + [dict(q[-1], E_next=v)])
    link("欄の欠け M4 E_next が空", a, R1, log=[enx([])])
    link("欄の NaN M4 E_next", a, R2, log=[enx([nan, 0.0])])
    link("欄の欠け E_next と log の NaN M4", a, R1, log=[enx([]), RL(8, setk(("u_rho",), nan))])

    head_keys = sorted(base_lines[0]["head"])
    for k in head_keys:
        link(f"頭の欄の欠け M4 {k}", a, R1, log=[HL(lambda h, k=k: h.pop(k))])
        link(f"頭の欄の欠けと log の NaN M4 {k}", a, R1, log=[HL(lambda h, k=k: h.pop(k)), RL(8, setk(("u_rho",), nan))])

    lognan = RL(8, setk(("u_rho",), nan))
    for k, v in (("muL", nan), ("SGM", nan), ("CQ", nan), ("tau", nan)):
        link(f"頭の欄の NaN M4 {k}", a, {}, log=[HL(setk((k,), v))])
    link("頭の欄の NaN S3 muL", b3, R1, log=[HL(setk(("muL",), nan))])
    link("log の NaN と head の違い（muH）", a, {}, log=[lognan, HL(setk(("muH",), 0.02))])
    link("log の NaN と head の違い（hyou）", a, {}, log=[lognan, HL(setk(("hyou",), "0" * 64))])
    link("log の NaN と head の違い（load が true）", a, {}, log=[lognan, HL(setk(("load",), True))])
    link("log の NaN と head の name 違い", a, {}, log=[lognan, HL(setk(("name",), "x"))])

    # 歩の記録と行の形
    g_short = lambda g_: g_[:-1]
    g_extra = lambda g_: g_[:1] + ['{"k": 5}'] + g_[1:]
    g_dup = lambda g_: g_ + [g_[-1]]
    g_rev = lambda g_: g_[::-1]
    g_bad = lambda g_: g_ + ["{x"]
    for n, w, nm in ((a, "M4", "M4"), (b3, "S3", "S3"), (b, "S2", "S2")):
        link(f"決め17 {nm} gate.jsonl の最後の歩が欠ける", n, R1, gate=g_short)
        for lab, g_ in (("余りの歩 5", g_extra), ("重なった歩", g_dup), ("並びが逆", g_rev), ("読めない行", g_bad)):
            if nm != "S2":
                link(f"gate の形 {nm} gate.jsonl の{lab}", n, {}, gate=g_)
    dupstep = lambda q: q[:10] + [q[9]] + q[10:]
    torn_mid = lambda q: q[:5] + ["{x"] + q[5:]
    after_done = lambda q: q + [dict(paused=1)]
    done2 = lambda q: q + [q[-1]]
    nolines = lambda q: [x for x in q if "lines" not in x]
    extra_k = lambda q: q[:-1] + [dict(rec=dict(q[-2]["rec"], k=721))] + q[-1:]
    for lab, f_, w in (("重なった歩の行", dupstep, {}), ("余りの歩 721", extra_k, {}), ("読めない行", torn_mid, R1), ("done の後の行", after_done, {}), ("done が 2 行", done2, {}), ("lines の行が無い", nolines, R2),
                       ("歩の行の欠け", lambda q: q[:50] + q[51:], R1), ("done が無い", lambda q: q[:-1], R1)):
        link(f"log の形と log の NaN M4 {lab}", a, w, log=[lognan, f_])
    for lab, f_ in (("重なった歩の行", dupstep), ("余りの歩 721", extra_k), ("done の後の行", after_done), ("done が 2 行", done2)):
        link(f"log の形 M4 {lab}", a, {}, log=[f_])

    # 決め 11・13 の当てる先
    link("決め11 log の NaN と gate の最後の歩の欠け", a, R2, log=[lognan], gate=g_short)
    link("決め11 log の NaN と gate の余りの歩", a, R2, log=[lognan], gate=g_extra)
    for lab, f_ in (("deguchi の name 違い", fdeg(lambda j: j.update(name="x"))), ("deguchi の steps 違い", fdeg(lambda j: j.update(steps=1))), ("deguchi の log_sha256 の欄の欠け", fdeg(lambda j: j.pop("log_sha256"))),
                    ("deguchi の log_sha256 違い", fdeg(lambda j: j.update(log_sha256="0"))), ("deguchi の gate_sha256 の欄の欠け", fdeg(lambda j: j.pop("gate_sha256"))), ("s の状態の欠け", frm("s_300.npz")),
                    ("状態の欄 cm の欠け", fnpz("st_300.npz", lambda q: q.pop("cm"))), ("状態の cells 違い", fnpz("s_300.npz", lambda q: q.update(cells=np.array([1, 0])))),
                    ("始めの状態の曲線の違い", fnpz("s_000.npz", lambda q: q.update(c1=q["c1"] * (1 + 1e-6)))), ("状態の NaN", fnpz("s_300.npz", lambda q: q.update(y1=q["y1"] * nan)))):
        link(f"決め11 log の NaN と {lab}", a, R2, log=[lognan], files=f_)
    link("決め13 M4 deguchi の gate_sha256 の欄の欠け", a, {}, files=fdeg(lambda j: j.pop("gate_sha256")))

    # 状態の NaN と cells の NaN
    link("状態の cells の NaN M4 s_400", a, R2, files=fnpz("s_400.npz", lambda q: q.update(cells=np.array([nan, 0.0]))))
    link("状態の cells の NaN M4 s_000", a, R2, files=fnpz("s_000.npz", lambda q: q.update(cells=np.array([nan, 0.0]))))
    link("状態の cells の NaN S3 s_400", b3, R1, files=fnpz("s_400.npz", lambda q: q.update(cells=np.array([nan, 0.0]))))

    # S：決め 13・16・19 と行 4 の complete
    US = math.sqrt(GA / R) / 1000
    spd7 = RL(1, setk(("umax_L",), 1.01 * US))
    for n, nm in ((b3, "S3"), (b, "S2")):
        link(f"決め16 {nm} log の NaN", n, R1, log=[lognan])
        link(f"決め16 {nm} log の NaN と線7 の外", n, R1, log=[lognan, spd7])
        link(f"行4 {nm} 線7 の外だけ（complete）", n, R4, log=[spd7])
        for lab, kw in (("gate の歩の欠け", dict(gate=g_short)), ("lines の行が無い", dict(log=[nolines])), ("deguchi の name 違い", dict(files=fdeg(lambda j: j.update(name="x")))),
                        ("deguchi の steps 違い", dict(files=fdeg(lambda j: j.update(steps=1)))), ("deguchi の log_sha256 の欄の欠け", dict(files=fdeg(lambda j: j.pop("log_sha256")))),
                        ("bn.json の name 違い", dict(files=fbn)), ("状態の欠け", dict(files=frm("s_300.npz"))), ("状態の NaN", dict(files=fnpz("s_300.npz", lambda q: q.update(y1=q["y1"] * nan))))):
            kw = dict(kw)
            kw["log"] = [spd7] + list(kw.get("log", []))
            link(f"決め19 {nm} 自分の{lab}と線7 の外", n, R1, **kw)
        link(f"決め13 {nm} lines の行が無い", n, R1, log=[nolines])
        link(f"決め13 {nm} deguchi の name 違い", n, R1, files=fdeg(lambda j: j.update(name="x")))

    # 使わない欄、dsurf の値
    link("使わない欄の NaN M4 e_H", a, R6, log=[RL(7, setk(("e_H",), nan))])
    link("dsurf の値が g(L1-L0) と違う M4", a, {}, log=[RL(10, setk(("dsurf",), 1e-4))])

    # ---- 4 回目の足し（決め 20〜33 の形と、直し手が字に無く当てた所）
    n3 = len(NEW)
    UTF = b"\xff\xfe"
    ab_ = dict(done_nashi=("done が無い", lambda q: q[:-1]), done_false=("done が false だけ", lambda q: q[:-1] + [dict(q[-1], done=False)]),
               done2=("done が 2 行", done2), ato=("done の後の行", after_done), kasanari=("歩の行の重なり", dupstep), amari=("余りの歩 721", extra_k),
               irekae=("歩の行の入れ替え", lambda q: q[:12] + [q[13], q[12]] + q[14:]), yomenu_ato=("done の後の読めない行", lambda q: q + ["{x"]),
               yomenu_mae=("done の前の読めない行", torn_mid), utf_mae=("done の前の UTF-8 でない行", lambda q: q[:5] + [UTF] + q[5:]), utf_ato=("done の後の UTF-8 でない行", lambda q: q + [UTF]),
               amari_kake=("欄の欠けた余りの歩の行", lambda q: q[:-1] + [dict(rec=dict(k=721))] + q[-1:]))
    stn = fnpz("s_300.npz", lambda q: q.update(y1=q["y1"] * nan))
    wnan = RL(8, setk(("E_step", "after"), nan))          # 書き手が done まで書き得る形の NaN
    for key, (lab, f_) in ab_.items():
        link(f"4 M4 {lab}", a, R1, log=[f_])
        link(f"4 S3 {lab}", b3, R1, log=[f_])
        link(f"4 S2 {lab}", b, R1, log=[f_])
        link(f"4 S2 {lab}と線7 の外", b, R1, log=[spd7, f_])
        link(f"4 M4 log の NaN と{lab}", a, R1 if key in ("done_nashi", "yomenu_mae", "utf_mae", "amari_kake") else R2, log=[wnan, f_])
        link(f"4 M4 状態の NaN と{lab}", a, R1, log=[f_], files=stn)
    for lab, kw in (("gate の余りの歩", dict(gate=g_extra)), ("gate の並びが逆", dict(gate=g_rev)), ("gate_sha256 の欄の欠け", dict(files=(stn, fdeg(lambda j: j.pop("gate_sha256"))))),
                    ("head の muH の違い", dict(log=[HL(setk(("muH",), 0.02))])), ("head の hyou の違い", dict(log=[HL(setk(("hyou",), "0" * 64))]))):
        fs = kw.pop("files", (stn,))
        link(f"4 決め33 M4 状態の NaN と{lab}", a, R1, files=lambda d, fs=fs: [f_(d) for f_ in fs], **kw)
    link("4 M4 状態の NaN だけ", a, R2, files=stn)
    link("4 M4 書き得る形の log の NaN（E_step.after）", a, R2, log=[wnan])
    link("4 M4 書き得る形の log の NaN と deguchi なし", a, R2, log=[wnan], files=frm("deguchi.json"))
    resumed = lambda q: q[:300] + [dict(paused=298, secs=1.0, E_next=[0.002, 0.0]), dict(resumed=298)] + q[300:]
    link("4 M4 paused と resumed の行（書き手の形）", a, R6, log=[resumed])
    link("4 S3 paused と resumed の行（書き手の形）", b3, NASHI, log=[resumed])
    link("4 S2 paused と resumed の行（書き手の形）", b, NASHI, log=[resumed])
    link("4 M4 paused と resumed と log の NaN", a, R2, log=[wnan, resumed])
    link("4 M4 E_next の長さ 1", a, R6, log=[enx([0.002])])
    link("4 S3 E_next の長さ 1", b3, NASHI, log=[enx([0.002])])
    link("4 M4 E_next の長さ 1 と log の NaN", a, R2, log=[wnan, enx([0.002])])
    for lab, v, w in (("文字", ["a", 0], R1), ("null", [None, 0], R1), ("true", [True, 0], R1), ("3 つ", [0, 0, 0], R1)):
        link(f"4 M4 cells の要素 {lab}", a, w, log=[RL(7, setk(("cells",), v))])
        link(f"4 S3 cells の要素 {lab}", b3, w, log=[RL(7, setk(("cells",), v))])
        link(f"4 M4 cells の要素 {lab}と log の NaN", a, R2 if lab == "3 つ" else R1, log=[wnan, RL(7, setk(("cells",), v))])
    ch, uh = base_lines[0]["head"]["center"], base_lines[0]["head"]["U"]
    for key, v0 in (("center", ch), ("U", uh)):
        for lab, v, w in (("要素が null", [None, v0[1]], R1), ("要素が文字", [v0[0], "x"], R1), ("長さ 1", v0[:1], R1), ("長さ 3", v0 + [0.0], R1), ("並びでない", 0.5, R1)):
            link(f"4 M4 head の {key} の{lab}", a, w, log=[HL(setk((key,), v))])
            link(f"4 S3 head の {key} の{lab}", b3, w, log=[HL(setk((key,), v))])
            link(f"4 M4 head の {key} の{lab}と log の NaN", a, R2 if lab == "長さ 3" else R1, log=[wnan, HL(setk((key,), v))])
    for k in ("rL", "rH", "muL", "muH", "SGM", "R", "N", "T", "M", "tau", "Nc", "ten", "NTH", "CQ", "DEEP"):
        link(f"4 M4 head の {k} が null", a, R1, log=[HL(setk((k,), None))])
    for k, v in (("muL", "0.01"), ("N", "36")):
        link(f"4 M4 head の {k} が文字", a, R1, log=[HL(setk((k,), v))])
        link(f"4 M4 head の {k} が文字と log の NaN", a, R1, log=[wnan, HL(setk((k,), v))])
    link("4 S3 head の muL が null", b3, R1, log=[HL(setk(("muL",), None))])
    link("4 M4 head の sha256 が dict でない", a, R1, log=[HL(setk(("sha256",), "x"))])
    link("4 M4 head の sha256 に kotei980.json が無い", a, R1, log=[HL(setk(("sha256",), {}))])
    link("4 M4 head の start_sha256 が短い", a, R1, log=[HL(setk(("start_sha256",), "ab"))])
    # 線 1a と dsurf
    for lab, k, v, w in (("大きい正", 10, 1e-4, R5), ("大きい負", 10, -1e-4, R6), ("ごく小さい正", 10, 1e-19, {}), ("最後の歩の大きい正", 720, 1e-4, R5)):
        link(f"4 M4 dsurf の{lab}", a, w, log=[RL(k, setk(("dsurf",), v))])
    # 段 1 の相手（look は S2 の格子 36 の走り）
    zl = lines_of(z)
    for n, nm in ((z, "S0"), (e, "S2 の格子 24")):
        for k in sorted(lines_of(n)[0]["head"]):
            link(f"4 相手 {nm} の head の {k} の欠け", n, R1, log=[HL(lambda h, k=k: h.pop(k))], look=b)
        for lab, f_ in (("muL が null", setk(("muL",), None)), ("N が文字", setk(("N",), "24")), ("muL の違い", setk(("muL",), 0.02)), ("muL が NaN", setk(("muL",), nan)),
                        ("center の長さ 1", lambda h: h.update(center=h["center"][:1])), ("center の要素が null", lambda h: h.update(center=[None, h["center"][1]])),
                        ("U の長さ 1", lambda h: h.update(U=h["U"][:1])), ("U の要素が文字", lambda h: h.update(U=[0.0, "x"])), ("center の長さ 3", lambda h: h.update(center=h["center"] + [0.0])),
                        ("sha256 に kotei980.json が無い", setk(("sha256",), {})), ("start_sha256 が短い", setk(("start_sha256",), "ab"))):
            link(f"4 相手 {nm} の head の {lab}", n, R1, log=[HL(f_)], look=b)
        for key, (lab, f_) in ab_.items():
            link(f"4 相手 {nm} の{lab}", n, R1 if key == "done_nashi" else {}, log=[f_], look=b)
        link(f"4 相手 {nm} の paused と resumed の行", n, {}, log=[lambda q: q[:100] + [dict(paused=98, secs=1.0, E_next=[0.002, 0.0]), dict(resumed=98)] + q[100:]], look=b)
        link(f"4 相手 {nm} の deguchi の gate_sha256 の欄の欠け", n, NASHI, files=fdeg(lambda j: j.pop("gate_sha256", None)), look=b)
        link(f"4 相手 {nm} の deguchi の gate_sha256 の違い", n, NASHI, files=fdeg(lambda j: j.update(gate_sha256="0")), look=b)
        link(f"4 相手 {nm} の E と dsurf の欄の欠け", n, {}, log=[RL(7, lambda r: (r.pop("E", None), r.pop("dsurf", None)))], look=b)
    print(f"4 回目の足し {len(NEW) - n3}")
    # 3 回目までの場合の期待を、決め 20〜33 に直す
    UPD = {"欄の NaN M4 歩7 E": R2, "欄の NaN M4 歩7 dsurf": R2, "欄の型 M4 cells の長さ 1": R1, "欄の型と別の歩の log の NaN M4 cells の長さ 1": R1, "決め13 M4 deguchi の gate_sha256 の欄の欠け": R1,
           "dsurf の値が g(L1-L0) と違う M4": R5}
    for k in ("muL", "SGM", "CQ", "tau"):
        UPD[f"頭の欄の NaN M4 {k}"] = R2
    for k in ("muH", "hyou", "load が true"):
        UPD[f"log の NaN と head の違い（{k}）"] = R2
    UPD["log の NaN と head の name 違い"] = R2
    for k in ("余りの歩 5", "重なった歩", "並びが逆", "読めない行"):
        UPD[f"gate の形 M4 gate.jsonl の{k}"] = R1
        UPD[f"gate の形 S3 gate.jsonl の{k}"] = R1
    for k in ("重なった歩の行", "余りの歩 721", "done の後の行", "done が 2 行"):
        UPD[f"log の形と log の NaN M4 {k}"] = R2
        UPD[f"log の形 M4 {k}"] = R1
    NEW[:] = [(x[0], x[1], UPD.get(x[0], x[2])) + x[3:] for x in NEW]
    CASES[:] = [(l, ed, ({"MA_h_36_2": R2} if l == "決め5 NaN と頭の違い" else {"MA_h_36_2": R1} if l == "字の無い所 done の行の後に行" else w), lk, nt) for l, ed, w, lk, nt in CASES]

    # ---- 5 回目の足し（決め 34〜37 と、直し手が字に無く当てた所）
    n4 = len(NEW)
    c3row = RL(7, setk(("cells",), [0, 0, 0]))
    tod = lambda q: q[:300] + [DIED]
    for n, nm, w in ((a, "M4", R1), (b3, "S3", R1), (b, "S2", R1)):
        link(f"5 決め34 {nm} cells が 3 つ", n, w, log=[c3row])
        link(f"5 決め34 {nm} cells が 3 つと log の NaN", n, w, log=[wnan, c3row])
        link(f"5 決め34 {nm} cells が 4 つ", n, w, log=[RL(7, setk(("cells",), [0, 0, 0, 0]))])
    link("5 決め34 S2 cells が 3 つと線7 の外", b, R1, log=[spd7, c3row])
    link("5 M4 died と cells が 3 つ", a, {}, log=[c3row, tod])
    link("5 M4 died と cells が 3 つと log の NaN", a, {}, log=[wnan, c3row, tod])
    link("5 M4 書きかけの died と cells が 3 つ", a, {}, log=[c3row, lambda q: q[:300] + ['{"died": 298, "wh']])
    link("5 S3 died と cells が 3 つ", b3, R1, log=[c3row, tod])
    for key in ("center", "U"):
        for vl, v in (("数", 0.5), ("null", None), ("字", "x"), ("組", {"0": 0.0})):
            for n, nm in ((a, "M4"), (b3, "S3"), (b, "S2")):
                link(f"5 決め35 {nm} head の {key} が{vl}", n, R1, log=[HL(setk((key,), v))])
                link(f"5 決め35 {nm} head の {key} が{vl}と log の NaN", n, R1, log=[wnan, HL(setk((key,), v))])
            for n, nm in ((z, "S0"), (e, "S2 の格子 24")):
                link(f"5 決め35 相手 {nm} の head の {key} が{vl}", n, R1, log=[HL(setk((key,), v))], look=b)
        link(f"5 M4 died と head の {key} が数", a, {}, log=[HL(setk((key,), 0.5)), tod])
    katachi_s = (("16 進でない 64 字", "g" * 64), ("1 字だけ 16 進でない", "0" * 63 + "z"), ("63 字", "0" * 63), ("65 字", "0" * 65), ("数", 1), ("null", None), ("組", {}), ("空の字", ""), ("前に空白の 64 字", " " + "0" * 63), ("末に改行の 65 字", "0" * 64 + "\n"), ("全角の数字 64 字", "０" * 64))
    for vl, v in katachi_s:
        for n, nm in ((a, "M4"), (b3, "S3"), (b, "S2")):
            link(f"5 {nm} 自分の start が{vl}", n, R1, log=[HL(setk(("start_sha256",), v))])
            link(f"5 {nm} 自分の start が{vl}と log の NaN", n, R2 if nm == "M4" else R1, log=[wnan, HL(setk(("start_sha256",), v))])
        link(f"5 S2 自分の start が{vl}と線7 の外", b, R1, log=[spd7, HL(setk(("start_sha256",), v))])
        link(f"5 M4 died と start が{vl}", a, R2, log=[HL(setk(("start_sha256",), v)), tod])
        for n, nm in ((z, "S0"), (e, "S2 の格子 24")):
            link(f"5 決め36 相手 {nm} の start が{vl}", n, R1, log=[HL(setk(("start_sha256",), v))], look=b)
            case(f"5 相手 {nm} の start が{vl}と線7 の外", {n: head(start_sha256=v), b: out7}, R4, [b])
            case(f"5 相手 {nm} の start が{vl}と線8 の外", {n: head(start_sha256=v), b: lambda s: s["curves"].update({100: MK.start[b][1] + (MK.start[b][0] - MK.start[b][1]) * (1 + 5e-12)})}, R4, [b])
    # 大文字の 16 進（値は合う）と、値だけの違い
    up = HL(lambda h: h.update(start_sha256=h["start_sha256"].upper()))
    def mix(h):
        v = h["start_sha256"]
        i = next(i for i, ch in enumerate(v) if ch.isalpha())
        h["start_sha256"] = v[:i] + v[i].upper() + v[i + 1:]
    for n, nm in ((a, "M4"), (b3, "S3"), (b, "S2")):
        for vl, f_ in (("大文字で値は同じ", up), ("1 字だけ大文字で値は同じ", HL(mix))):
            link(f"5 {nm} 自分の start が{vl}", n, {}, log=[f_])
            link(f"5 {nm} 自分の start が{vl}と log の NaN", n, {}, log=[wnan, f_])
        link(f"5 {nm} 自分の start の値の違い", n, R1, log=[HL(setk(("start_sha256",), "0" * 64))])
        link(f"5 {nm} 自分の start の値の違い（大文字）", n, R1, log=[HL(setk(("start_sha256",), "A" * 64))])
        link(f"5 {nm} 自分の start の値の違いと log の NaN", n, R2 if nm == "M4" else R1, log=[wnan, HL(setk(("start_sha256",), "0" * 64))])
    link("5 S2 自分の start が大文字で値は同じと線7 の外", b, {}, log=[spd7, up])
    link("5 M4 自分の start が大文字で値は同じと状態の NaN", a, {}, log=[up], files=stn)
    link("5 M4 始めの状態の NaN と start が大文字", a, R2, log=[up], files=fnpz("s_000.npz", lambda q: q.update(c1=q["c1"] * nan)))
    for n, nm in ((z, "S0"), (e, "S2 の格子 24")):
        for vl, v in (("大文字の 16 進", "A" * 64), ("違う値の 16 進", "0" * 64)):
            link(f"5 相手 {nm} の start が{vl}", n, NASHI, log=[HL(setk(("start_sha256",), v))], look=b)
    # 決め 37：相手の head の非有限
    for n, nm in ((z, "S0"), (e, "S2 の格子 24")):
        for vl, f_ in (("muL が inf", setk(("muL",), float("inf"))), ("CQ が NaN", setk(("CQ",), nan)), ("center の要素が NaN", lambda h: h.update(center=[nan, h["center"][1]]))):
            link(f"5 決め37 相手 {nm} の head の {vl}（NaN の類）", n, R1, log=[HL(f_)], look=b)
        case(f"5 決め37 相手 {nm} の head の muL が NaN と走りの done なし", {n: head(muL=float("nan")), b: cut()}, R1, [b])
        case(f"5 決め37 相手 {nm} の head の muL が NaN と線7 の外", {n: head(muL=float("nan")), b: out7}, R4, [b])
    print(f"5 回目の足し {len(NEW) - n4}")
    for k in ("4 M4 cells の要素 3 つと log の NaN",):
        NEW[:] = [(x[0], x[1], R1 if x[0] == k else x[2]) + x[3:] for x in NEW]
    e1 = lambda q: q[:-1] + [dict(q[-1], E_next=q[-1]["E_next"][:1])]          # 4 回目の E_next の長さ 1 は値が違っていたので、値は同じにする
    NEW[:] = [x[:3] + (([wnan, e1] if "NaN" in x[0] else [e1]),) + x[4:] if "E_next の長さ 1" in x[0] else x for x in NEW]

    # ---- 6 回目の足し（決め 38：16 進の大文字・小文字は区別しない）
    n5 = len(NEW)

    def hf(kind):
        """start_sha256 を替える：大文字・混じり、値は合う／1 字違い"""
        def f(h):
            v = h["start_sha256"]
            if "違い" in kind:
                v = ("0" if v[0] != "0" else "1") + v[1:]
            if kind.startswith("全部大文字"):
                v = v.upper()
            elif kind.startswith("半分大文字"):
                v = v[:32].upper() + v[32:]
            else:                                   # 1 字だけ大文字
                i = [i for i, ch in enumerate(v) if ch.isalpha()][-1]
                v = v[:i] + v[i].upper() + v[i + 1:]
            h["start_sha256"] = v
        return HL(f)
    OK_ = {"M4": R6, "S3": NASHI, "S2": NASHI}
    for base_ in ("全部大文字", "半分大文字", "1 字大文字"):
        for tail in ("で値は合う", "で値は違い"):
            k = base_ + tail
            ng = "違い" in tail
            for n, nm in ((a, "M4"), (b3, "S3"), (b, "S2")):
                link(f"6 {nm} 自分の start が{k}", n, R1 if ng else OK_[nm], log=[hf(k)])
                link(f"6 {nm} 自分の start が{k}と log の NaN", n, R2 if nm == "M4" else R1, log=[wnan, hf(k)])
            link(f"6 S2 自分の start が{k}と線7 の外", b, R1 if ng else R4, log=[spd7, hf(k)])
            link(f"6 M4 自分の start が{k}と died", a, R2, log=[hf(k), tod])
            link(f"6 M4 自分の start が{k}と状態の NaN", a, R1 if ng else R2, log=[hf(k)], files=stn)
            link(f"6 M4 始めの状態の NaN と start が{k}", a, R2, log=[hf(k)], files=fnpz("s_000.npz", lambda q: q.update(c1=q["c1"] * nan)))
            for n, nm in ((z, "S0"), (e, "S2 の格子 24")):
                link(f"6 相手 {nm} の start が{k}", n, NASHI, log=[hf(k)], look=b)
                case(f"6 相手 {nm} の start が{k}と線7 の外", {n: (lambda s, k=k: s["head"].update(start_sha256=("A" if "大文字" in k else "a") * 64)), b: out7}, R4, [b])
    print(f"6 回目の足し {len(NEW) - n5}")
    UPD6 = {}
    for vl in ("大文字で値は同じ", "1 字だけ大文字で値は同じ"):
        for nm, n_ in (("M4", "MA"), ("S3", "S3"), ("S2", "S2")):
            UPD6[f"5 {nm} 自分の start が{vl}"] = OK_[nm]
            UPD6[f"5 {nm} 自分の start が{vl}と log の NaN"] = R2 if nm == "M4" else R1
    UPD6["5 S2 自分の start が大文字で値は同じと線7 の外"] = R4
    UPD6["5 M4 自分の start が大文字で値は同じと状態の NaN"] = R2
    assert set(UPD6) <= {x[0] for x in NEW}, set(UPD6) - {x[0] for x in NEW}
    NEW[:] = [(x[0], x[1], UPD6.get(x[0], x[2])) + x[3:] for x in NEW]

    # ---- 7 回目の足し（決め 39：M4 の状態の NaN と、状態と記録の照らしの違い）
    n6 = len(NEW)

    def fall(*fs):
        return lambda d: [f_(d) for f_ in fs if f_]
    with load0(src(a) + "/s_000.npz") as h:
        c00 = np.array(h["c1"])
    za_ = MK.start[a][1]
    c01 = za_ + (c00 - za_) * np.exp(1e-6j)          # 点を回した曲線（面積は同じ、表の形から外れる）
    sha01 = hashlib.sha256(c01.tobytes()).hexdigest()
    D39 = dict(
        sha=("start_sha256 の値の違い", [HL(setk(("start_sha256",), "0" * 64))], None),
        area=("記録の area の違い", [RL(9, lambda q: q.update(area=q["area"] * (1 + 1e-6)))], None),
        cells=("log の cells の違い", [RL(9, setk(("cells",), [1, 0]))], None),
        scells=("状態の cells の違い", [], fnpz("s_300.npz", lambda q: q.update(cells=np.array([1, 0])))),
        cells0=("始めの cells が 0 でない", [], fnpz("s_000.npz", lambda q: q.update(cells=np.array([1, 0])))),
        katachi=("始めの曲線の形の違い", [HL(setk(("start_sha256",), sha01))], fnpz("s_000.npz", lambda q: q.update(c1=c01))))
    combos = {k: (v[0], v[1], v[2], [k]) for k, v in D39.items()}
    keys = ["sha", "area", "cells"]
    combos["mittsu"] = ("sha・area・cells の 3 つ", [f_ for k in keys for f_ in D39[k][1]], None, keys)
    combos["yottsu"] = ("形・area・cells の 3 つ", D39["katachi"][1] + D39["area"][1] + D39["cells"][1], D39["katachi"][2], ["katachi", "area", "cells"])
    hokano = (("head の muH の違い", [HL(setk(("muH",), 0.02))], None, None), ("gate の余りの歩", [], g_extra, None), ("done が 2 行", [done2], None, None),
              ("deguchi の gate_sha256 の欄の欠け", [], None, fdeg(lambda j: j.pop("gate_sha256"))), ("deguchi の name 違い", [], None, fdeg(lambda j: j.update(name="x"))),
              ("lines の行が無い", [nolines], None, None), ("状態のファイルの欠け", [], None, frm("s_301.npz")), ("work≠0", [RL(9, setk(("work",), 1e-9))], None, None),
              ("kn.sg の違い", [RL(9, setk(("kn", "sg"), 0.11))], None, None))
    for key, (lab, lg, fl, kinds_) in combos.items():
        tag = "[" + ",".join(kinds_) + "]"
        link(f"7 決め39 M4 状態の NaN と{lab}{tag}", a, R2, log=lg, files=fall(stn, fl))
        link(f"7 M4 状態が有限で{lab}", a, R1, log=lg, files=fl)
        for n, nm in ((b3, "S3"), (b, "S2")):
            if key in ("sha", "area", "cells"):
                link(f"7 {nm} 状態の NaN と{lab}", n, R1, log=lg, files=fall(stn, fl))
                link(f"7 S2 状態の NaN と{lab}と線7 の外", b, R1, log=lg + [spd7], files=fall(stn, fl)) if nm == "S2" else None
        for lab2, lg2, g2, f2 in hokano:
            if key in ("sha", "area", "cells") or lab2 in ("head の muH の違い", "状態のファイルの欠け"):
                link(f"7 M4 状態の NaN と{lab}と{lab2}", a, R1, log=lg + lg2, gate=g2, files=fall(stn, fl, f2))
    for lab2, lg2, g2, f2 in hokano:
        link(f"7 M4 状態の NaN と{lab2}だけ", a, R1, log=lg2, gate=g2, files=fall(stn, f2))
    # NaN の在り場所を替える（3 つの違いと一緒）
    m3 = combos["mittsu"]
    for lab, f_ in (("s_000 の y1", fnpz("s_000.npz", lambda q: q.update(y1=q["y1"] * nan))), ("s_000 の c1", fnpz("s_000.npz", lambda q: q.update(c1=q["c1"] * nan))),
                    ("s_009 の c1", fnpz("s_009.npz", lambda q: q.update(c1=q["c1"] * nan))), ("st_300 の cm", fnpz("st_300.npz", lambda q: q.update(cm=q["cm"] * nan))),
                    ("s_300 の cells", fnpz("s_300.npz", lambda q: q.update(cells=np.array([nan, 0.0]))))):
        link(f"7 決め39 M4 状態の NaN（{lab}）と sha・area・cells[{'sha,area,cells' if lab != 's_000 の c1' else 'area,cells'}]", a, R2, log=m3[1], files=f_)
    # 状態の配列の形の違い（決めの 4 つに無い）
    for lab, f_ in (("s_300 の c1 が短い", fnpz("s_300.npz", lambda q: q.update(c1=q["c1"][:-1]))), ("s_000 の c1 が短い", fnpz("s_000.npz", lambda q: q.update(c1=q["c1"][:-1]))),
                    ("s_300 の c1 が実数", fnpz("s_300.npz", lambda q: q.update(c1=q["c1"].real))), ("st_300 の cm が短い", fnpz("st_300.npz", lambda q: q.update(cm=q["cm"][:-1]))),
                    ("s_300 の cells が 3 つ", fnpz("s_300.npz", lambda q: q.update(cells=np.array([0, 0, 0])))), ("s_300 の y1 の欄が無い", fnpz("s_300.npz", lambda q: q.pop("y1")))):
        nanf = fnpz("s_400.npz", lambda q: q.update(y1=q["y1"] * nan))
        link(f"7 M4 状態の NaN と{lab}", a, {}, files=fall(f_, nanf))
        link(f"7 M4 状態が有限で{lab}", a, {}, files=f_)
    print(f"7 回目の足し {len(NEW) - n6}")
    UPD7 = {x[0]: R2 for x in NEW if x[0].startswith("6 M4 自分の start が") and "値は違いと状態の NaN" in x[0]}
    assert len(UPD7) == 3, UPD7
    NEW[:] = [(x[0], x[1], UPD7.get(x[0], x[2])) + x[3:] for x in NEW]

    # ---- 8 回目の足し（決め 40〜42：状態の配列の長さ・形。y1・ym の長さ）
    n7 = len(NEW)
    nanf = fnpz("s_400.npz", lambda q: q.update(y1=q["y1"] * nan))          # 別の歩の状態の NaN

    def A8(k, key, how):
        f = f"{'st' if key in ('cm', 'ym') else 's'}_{k:03d}.npz"
        g = dict(短い=lambda v: v[:-1], 長い=lambda v: np.r_[v, v[-1:]], 二次元=lambda v: v.reshape(-1, 1), 実数=lambda v: v.real, 整数=lambda v: v.real.astype(int),
                 三つ=lambda v: np.array([0, 0, 0]), 一つ=lambda v: v[:1], 縦=lambda v: v.reshape(2, 1), 数一つ=lambda v: np.array(0), 空=lambda v: v[:0])[how]
        return fnpz(f, lambda q: q.update({key: g(q[key])}))
    V8 = [(0, "c1", "短い"), (300, "c1", "短い"), (720, "c1", "短い"), (300, "c1", "長い"), (300, "c1", "二次元"), (300, "c1", "実数"), (0, "c1", "実数"),
          (1, "cm", "短い"), (300, "cm", "短い"), (720, "cm", "短い"), (300, "cm", "長い"), (300, "cm", "二次元"), (300, "cm", "実数"), (300, "cm", "空"),
          (0, "cells", "三つ"), (300, "cells", "三つ"), (720, "cells", "三つ"), (300, "cells", "一つ"), (300, "cells", "縦"), (300, "cells", "数一つ")]
    for k, key, how in V8:
        lab, f_ = f"歩 {k} の {key} が{how}", A8(k, key, how)
        link(f"8 決め40 M4 {lab}", a, R1, files=f_)
        link(f"8 決め40 M4 {lab}と状態の NaN", a, R1, files=fall(nanf, f_))
        link(f"8 決め42 M4 {lab}と log の NaN", a, R2, log=[wnan], files=f_)
        link(f"8 決め40 S3 {lab}", b3, R1, files=f_)
        if (k, how) in ((300, "短い"), (0, "短い"), (0, "三つ"), (300, "三つ")):
            link(f"8 決め40 S3 {lab}と状態の NaN", b3, R1, files=fall(nanf, f_))
            link(f"8 決め40 S3 {lab}と log の NaN", b3, R1, log=[wnan], files=f_)
            link(f"8 決め40 S2 {lab}", b, R1, files=f_)
            link(f"8 決め40 S2 {lab}と状態の NaN", b, R1, files=fall(nanf, f_))
            link(f"8 決め40 S2 {lab}と log の NaN", b, R1, log=[wnan], files=f_)
            link(f"8 決め40 S2 {lab}と線7 の外", b, R1, log=[spd7], files=f_)
    # 同じファイルに NaN と形の違い
    for lab, f_ in (("歩 300 の c1 が短く NaN", fnpz("s_300.npz", lambda q: q.update(c1=q["c1"][:-1] * nan))), ("歩 300 の cm が短く NaN", fnpz("st_300.npz", lambda q: q.update(cm=q["cm"][:-1] * nan))),
                    ("歩 300 の cells が 3 つで NaN", fnpz("s_300.npz", lambda q: q.update(cells=np.array([nan, 0.0, 0.0])))), ("歩 0 の c1 が短く NaN", fnpz("s_000.npz", lambda q: q.update(c1=q["c1"][:-1] * nan)))):
        link(f"8 決め40 M4 {lab}", a, R1, files=f_)
        link(f"8 決め42 M4 {lab}と log の NaN", a, R2, log=[wnan], files=f_)
        link(f"8 決め40 S3 {lab}", b3, R1, files=f_)
    link("8 決め42 M4 配列の形の違いと状態のファイルの欠けと log の NaN", a, R2, log=[wnan], files=fall(A8(300, "cm", "短い"), frm("s_301.npz")))
    link("8 決め40 M4 配列の形の違いと状態のファイルの欠けと状態の NaN", a, R1, files=fall(A8(300, "cm", "短い"), frm("s_301.npz"), nanf))
    # y1・ym の長さ（照らさない）
    for key, f in (("y1", "s_300.npz"), ("ym", "st_300.npz")):
        for how, g in (("短い", lambda v: v[:0]), ("長い", lambda v: np.r_[v, v, [0.0]])):
            f_ = fnpz(f, lambda q, key=key, g=g: q.update({key: g(q[key])}))
            link(f"8 M4 {key} が{how}", a, R6, files=f_)
            link(f"8 M4 {key} が{how}と状態の NaN", a, R2, files=fall(nanf, f_))
            link(f"8 M4 {key} が{how}と log の NaN", a, R2, log=[wnan], files=f_)
            link(f"8 S3 {key} が{how}と状態の NaN", b3, R1, files=fall(nanf, f_))
            if how == "短い":
                link(f"8 S3 {key} が{how}", b3, NASHI, files=f_)
                link(f"8 S2 {key} が{how}", b, NASHI, files=f_)
    link("8 M4 y1 の欄が無いと log の NaN", a, R2, log=[wnan], files=fnpz("s_300.npz", lambda q: q.pop("y1")))
    link("8 S3 y1 の欄が無い", b3, R1, files=fnpz("s_300.npz", lambda q: q.pop("y1")))
    link("8 M4 y1 が字の配列（字に無い）", a, {}, files=fnpz("s_300.npz", lambda q: q.update(y1=np.array(["x"]))))
    print(f"8 回目の足し {len(NEW) - n7}")
    shp = ("s_300 の c1 が短い", "s_000 の c1 が短い", "s_300 の c1 が実数", "st_300 の cm が短い", "s_300 の cells が 3 つ", "s_300 の y1 の欄が無い")
    UPD8 = {f"7 M4 状態{m}{l}": R1 for m in ("の NaN と", "が有限で") for l in shp}
    assert set(UPD8) <= {x[0] for x in NEW}, set(UPD8) - {x[0] for x in NEW}
    NEW[:] = [(x[0], x[1], UPD8.get(x[0], x[2])) + x[3:] for x in NEW]

    # ---- 9 回目の足し（決め 43・44：型の違う配列、壊れたファイル）
    import zipfile, struct
    T3 = load(da + "/tameshi_a3.py", "tameshi_a3_awase")
    n8 = len(NEW)
    NEW[:] = [(x[0], x[1], R1 if x[0] == "8 M4 y1 が字の配列（字に無い）" else x[2]) + x[3:] for x in NEW]

    def state(fname, make):
        """状態のファイル 1 つを make(元の配列の dict) の字に替える"""
        def go(d):
            p = f"{d}/{fname}"
            with load0(p) as h:
                q = {i: np.array(h[i]) for i in h.files}
            raw = make(q)
            os.remove(p)                                   # hard link の相手は替えない
            with open(p, "wb") as h:
                h.write(raw)
            RAW.add(p)
        return go

    def typed(key, v):
        def make(q):
            q[key] = v(q[key])
            b = io.BytesIO()
            np.savez(b, **q)
            return b.getvalue()
        return make

    TYPES = dict(字=lambda v: np.full(v.shape, "x"), 字の並び=lambda v: np.full(v.shape, b"x"), object=lambda v: np.full(v.shape, None, dtype=object), 真偽=lambda v: np.zeros(v.shape, bool),
                 時刻=lambda v: np.zeros(v.shape, "datetime64[s]"), 組の型=lambda v: np.zeros(v.shape, [("a", "f8")]), 実数=lambda v: np.array(v.real, float), 整数=lambda v: np.array(v.real, int))

    def member(key, kind):
        """ほかの配列は元のままで、key の 1 つだけを壊す"""
        def make(q):
            name = key + ".npy"
            raw = dict((k + ".npy", T3.npy(v)) for k, v in q.items())
            if kind == "巨大な形の頭":
                with zipfile.ZipFile(io.BytesIO(T3.huge(key))) as z:
                    raw[name] = z.read(name)
            if kind == "壊れた配列の頭":
                raw[name] = b"\x93NUMPY\x01\x00\x04\x00{{{\n"
            if kind == "中身が短い":
                raw[name] = raw[name][:-4]
            b = io.BytesIO()
            with zipfile.ZipFile(b, "w") as z:
                for k, v in raw.items():
                    z.writestr(k, v, compress_type=zipfile.ZIP_DEFLATED if k == name and kind == "壊れた圧縮" else zipfile.ZIP_STORED)
            s = bytearray(b.getvalue())
            with zipfile.ZipFile(io.BytesIO(bytes(s))) as z:
                info = z.getinfo(name)
            lo = info.header_offset
            ce = s.find(b"PK\x01\x02")
            while s[ce + 46:ce + 46 + len(name)] != name.encode():
                ce = s.find(b"PK\x01\x02", ce + 4)
            data = lo + 30 + sum(struct.unpack("<HH", bytes(s[lo + 26:lo + 30])))
            if kind == "壊れた圧縮":
                s[data:data + 6] = b"\xff" * 6
            if kind == "CRC の違い":
                s[data + info.compress_size - 1] ^= 1
            for at_l, at_c, k_, val in ((8, 10, "知らない圧縮の番号", 99), (6, 8, "暗号の印", 1)):
                if kind == k_:
                    s[lo + at_l:lo + at_l + 2] = struct.pack("<H", val)
                    s[ce + at_c:ce + at_c + 2] = struct.pack("<H", val)
            return bytes(s)
        return make

    def nine(lab, fname, make, full=True, more=False):
        f_ = state(fname, make)
        t = f"[{fname}] {lab}"
        if full:
            link(f"9 M4 {t}", a, R1, files=f_)
            link(f"9 M4 {t} と log の NaN", a, R2, log=[wnan], files=f_)
            link(f"9 S3 {t}", b3, R1, files=f_)
        if more:
            link(f"9 M4 {t} と状態の NaN", a, R1, files=fall(nanf, f_))
            link(f"9 S2 {t}", b, R1, files=f_)
            link(f"9 S3 {t} と log の NaN", b3, R1, log=[wnan], files=f_)

    i_ = 0
    for fname, key in (("s_000.npz", "c1"), ("s_300.npz", "c1"), ("st_300.npz", "cm"), ("s_300.npz", "y1"), ("st_300.npz", "ym"), ("s_300.npz", "cells")):
        for tn, tf in TYPES.items():
            if tn in ("実数", "整数") and key not in ("c1", "cm"):
                continue
            nine(f"{key} が型 {tn}", fname, typed(key, tf), more=i_ % 3 == 0)
            i_ += 1
    for fname, key in (("s_000.npz", "c1"), ("s_300.npz", "c1"), ("st_300.npz", "cm")):
        whole = dict(T3.files(key))
        good = T3.zipped([(key + ".npy", T3.npy(np.zeros(16, complex)))])
        whole["中身の CRC の違い"] = good.replace(b"\x93NUMPY", b"\x93NUMPZ")
        whole["末尾の欠け"] = good[:-10]
        whole["形が負"] = T3.zipped([(key + ".npy", T3.npy(np.zeros(4, complex)).replace(b"(4,)", b"(-4,)").replace(b"}  ", b"} ", 1))])
        for wn, raw in whole.items():
            nine(f"ファイルが{wn}", fname, lambda q, raw=raw: raw, more=i_ % 3 == 0)
            i_ += 1
    for fname, key in (("s_300.npz", "c1"), ("st_300.npz", "cm"), ("s_300.npz", "y1"), ("st_300.npz", "ym"), ("s_300.npz", "cells")):
        for kn_ in ("壊れた圧縮", "知らない圧縮の番号", "暗号の印", "巨大な形の頭", "壊れた配列の頭", "中身が短い", "CRC の違い"):
            nine(f"{key} の 1 つだけが{kn_}", fname, member(key, kn_), more=kn_ == "壊れた圧縮")
    NEW[:] = NEW[n8:] + NEW[:n8]                                  # 9 回目の分を先に流す
    print(f"9 回目の足し {len(NEW) - n8}", flush=True)

    # ---- 10 回目の場合（cells が複素・実数の型）。決め 46 で、実数の型も型の違い（期待を足した）
    n9 = len(NEW)

    def cells_no(tag, k_, lab, v, want_of):
        fname = f"s_{k_:03d}.npz"
        f_ = state(fname, typed("cells", lambda old, v=v: v))
        for nm, n_, extra in (("M4", a, ""), ("M4", a, "状態の NaN"), ("M4", a, "log の NaN"), ("S3", b3, ""), ("S3", b3, "状態の NaN"), ("S3", b3, "log の NaN"),
                              ("S2", b, ""), ("S2", b, "状態の NaN"), ("S2", b, "log の NaN"), ("S2", b, "線7 の外")):
            link(f"{tag} {nm} [{fname}] cells が{lab}" + (f" と{extra}" if extra else ""), n_, want_of(nm, extra),
                 log=[wnan] if extra == "log の NaN" else ([spd7] if extra == "線7 の外" else []), files=fall(nanf, f_) if extra == "状態の NaN" else f_)

    def chigau_kata(nm, extra):                                      # 型の違い（決め 45・46）
        return R2 if (nm, extra) == ("M4", "log の NaN") else R1
    CP = {"複素の 0": np.zeros(2, complex), "複素 64 の 0": np.zeros(2, np.complex64), "虚部が先に在る複素": np.array([1j, 0]), "虚部が後に在る複素": np.array([0, 1j]),
          "複素の NaN": np.full(2, complex(nan, 0)), "3 つの複素の 0": np.zeros(3, complex), "実数の 0": np.zeros(2), "実数の 0.5": np.array([0.5, 0.0]), "実数 32 の 0": np.zeros(2, np.float32)}
    for k_ in (0, 300, 720):
        for lab, v in CP.items():
            cells_no("10", k_, lab, v, chigau_kata)
    n10 = len(NEW)

    # ---- 11 回目の足し：実数の別の型と、整数（符号の在る・無い）
    for k_ in (0, 300):
        for lab, v in (("実数の NaN", np.full(2, nan)), ("実数 16 の 0", np.zeros(2, np.float16))):
            cells_no("11", k_, lab, v, chigau_kata)
        for lab, v in (("符号の無い 8 の 0", np.zeros(2, np.uint8)), ("符号の無い 32 の 0", np.zeros(2, np.uint32)), ("符号の無い 64 の 0", np.zeros(2, np.uint64)),
                       ("整数 32 の 0", np.zeros(2, np.int32)), ("整数 8 の 0", np.zeros(2, np.int8))):
            cells_no("11", k_, lab, v, lambda nm, extra: (R2 if extra else R6) if nm == "M4" else (R1 if extra in ("状態の NaN", "log の NaN") else R4 if extra else NASHI))
        cells_no("11", k_, "符号の無い 8 の 1 と 0", np.array([1, 0], np.uint8), lambda nm, extra: R2 if nm == "M4" and extra else R1)

    # ---- 決め 46 で替える期待（cells が NaN の実数の型は、状態の NaN の行 2 より型の違いが先）
    UPD11 = {"状態の cells の NaN M4 s_400": R1, "状態の cells の NaN M4 s_000": R1}
    UPD11.update({x[0]: R1 for x in NEW if x[0].startswith("7 決め39 M4 状態の NaN（s_300 の cells）")})
    print(f"決め 46 で期待を替えた場合 {len(UPD11)}：" + "／".join(UPD11))
    NEW[:] = [(x[0], x[1], UPD11.get(x[0], x[2])) + x[3:] for x in NEW]
    print(f"10 回目の場合 {n10 - n9}、11 回目の足し {len(NEW) - n10}", flush=True)
    NEW[:] = NEW[::-1]                                             # 新しい物から流す

    for i, (label, n, want, log, gate, files, look) in enumerate(NEW):
        if time.time() - T0 > LIMIT_N:
            skipped.append(label)
            continue
        run_case(f"n{i}", label, [n], make_link(n, log, gate, files), {look: want} if want else {}, [look], None)
    print(f"足しの場合 {len(NEW)}、流さず {len(skipped)}、経過 {time.time() - T0:.0f} 秒", flush=True)

    def run_old():
        for i, (label, edits, want, look, notes) in enumerate(CASES):
            if time.time() - T0 > LIMIT:
                skipped.append(label)
                continue

            def go(root, edits=edits):
                for n, edit in edits.items():
                    sp = copy.copy(base[n])
                    for k in ("seam", "d", "L0", "L1", "phi", "u", "spd"):
                        sp[k] = list(sp[k])
                    for k in ("curves", "mids", "head"):
                        sp[k] = dict(sp[k])
                    edit(sp)
                    write(root, n, sp)
            run_case(f"c{i}", label, list(edits), go, want, look, notes)
        print(f"2 回目の場合 {len(CASES)}、流さず（足しと合わせ） {len(skipped)}、経過 {time.time() - T0:.0f} 秒", flush=True)
    np.load = load0

    # ---- 両方の main：許しと、開くファイル
    record, on = [], [False]

    def hook(ev, args):
        if on[0] and ev in ("open", "os.listdir", "os.scandir") and args and isinstance(args[0], (str, bytes)):
            record.append((ev, os.fsdecode(args[0])))
    sys.addaudithook(hook)
    mains, lists = {}, {}
    for label, allow in (("全部", (GS1, GS2, GM)), ("M4 だけ", (GM,)), ("S-dan2 と M4", (GS2, GM)), ("S-dan1 と M4", (GS1, GM)), ("S の 2 つ", (GS1, GS2)),
                         ("S-dan2 だけ", (GS2,)), ("S-dan1 だけ", (GS1,)), ("無し", ())):
        put(ops + "/allow.txt", " ".join(allow))
        bare = label == "全部"
        A1.curve_quantities, Y.npz = (cq0, npz0) if bare else (cq, npz)
        for w, mod in (("a", A), ("b", B)):
            out = f"{oki}/out_{w}_{len(mains)}.json"
            put(ops + "/calls.txt", "")
            record.clear()
            on[0] = True
            code = 0
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                try:
                    mod.main(dan1, dan2, kotei, table, out)
                except SystemExit:
                    code = 1
                finally:
                    on[0] = False
            o = json.load(open(out)) if os.path.exists(out) else None
            paths = [x for _, x in record]
            first = next((i for i, x in enumerate(paths) if x.startswith((dan1, dan2))), None)
            gates = [i for i, x in enumerate(paths) if x == ops + "/calls.txt"]
            d1 = {x[len(dan1) + 1:] for ev, x in record if x.startswith(dan1) and ev == "open"}
            d2 = {x[len(dan2) + 1:] for ev, x in record if x.startswith(dan2 + "/") and ev == "open"}
            ichiran = sorted({x[len(oki) + 1:] for ev, x in record if ev != "open" and x.startswith((dan1, dan2))})
            s_open, m_open = GS1 in allow and GS2 in allow, GM in allow
            want2 = set(A.NAMES["S"] if s_open else []) | set(A.NAMES["M4"] if m_open else [])
            want1 = {f"{n}/{f_}" for n in A.DAN1 for f_ in ("log", "deguchi.json")} if s_open else set()
            okr = (d1 == want1 and {x.split("/")[0] for x in d2} == want2 and not any("/S1_" in x for x in paths)
                   and (first is None or max(gates) < first) and code == (0 if want2 else 1) and (o is None) == (not want2) and (o is None or set(o["runs"]) == want2))
            print(f"許し {label} {w}：{'期待どおり' if okr else '外れ'}  符号 {code}  dan1 {len(d1)} 個  dan2 {len({x.split('/')[0] for x in d2})} 本 {len(d2)} 個  一覧を取った所 {len(ichiran)}  紙の鍵 {None if o is None else sorted(o['sheets'])}")
            mains.setdefault(label, {})[w] = o
            lists.setdefault(label, {})[w] = (d1, d2)
        x, y = lists[label]["a"], lists[label]["b"]
        kinds = lambda s_: dict(collections.Counter(("状態" if v.endswith(".npz") else v.split("/")[-1]) for v in s_))
        print(f"  a と b の開くファイル {label}：dan1 同じ {x[0] == y[0]} {kinds(x[0])}、dan2 同じ {x[1] == y[1]}" + ("" if x[1] == y[1] else f" a だけ {kinds(x[1] - y[1])} b だけ {kinds(y[1] - x[1])}") + ("（覚えを外した読み）" if bare else "（dan2 の npz は覚えで開かないので、比べは参考）"))
    A1.curve_quantities, Y.npz = cq, npz
    oa, ob = mains["全部"]["a"], mains["全部"]["b"]
    okm = all(oa["runs"][n] == json.loads(json.dumps(ab[n])) for n in ab)
    okm = okm and all((ob["runs"][n]["complete"], ob["runs"][n]["lines"], ob["runs"][n]["F"]) == (q.deta, json.loads(json.dumps(q.lines)), q.F if q.kata == "S2" else None) for n, q in bb.items())
    sw = sheets(ab, bb, aite0)
    okm = okm and all((oa["sheets"][k]["word"], ob["sheets"][bk]["word"]) == sw[k][:2] for k, bk in (("S", "S"), ("M4", "MA")))
    print("中で呼んだ読みと、main の出力が同じ：", okm, flush=True)
    np.load = load1
    run_old()

    put(oki + "/kekka.json", json.dumps(results, ensure_ascii=False, default=str))
    allr = [(r, n, v) for r in results for n, v in r["runs"].items()]
    cnt = lambda f_: sum(1 for r, n, v in allr if f_(v))
    print(f"場合 {len(results)}（落ちた {sum(1 for r in results if 'ochita' in r)}）、走りの比べ {len(allr)}：語が違う {cnt(lambda v: v['diff'][0])}、線の内外が違う {cnt(lambda v: v['diff'][1])}、数が違う {cnt(lambda v: v['diff'][2])}、complete の欄だけ含め違う {cnt(lambda v: v['diff'][3])}")
    print(f"決めからの期待を置いた走り {sum(1 for r, n, v in allr if n in r['ketsu'])}：a が外れ {cnt(lambda v: not v['akime'])}、b が外れ {cnt(lambda v: not v['bkime'])}")
    sh = [(r["case"], k, v) for r in results for k, v in r["sheets"].items()]
    print(f"紙の語の比べ {len(sh)}：a と b が違う {sum(1 for _, _, v in sh if v[0] != v[1])}、決め（走りの語から）と a が違う {sum(1 for _, _, v in sh if v[0] != v[2])}")
    print("--- 落ちた・流さず")
    for r in results:
        if "ochita" in r:
            print(f"落ちた | {r['case']} | {r['ochita']}")
    print(skipped)
    print("--- 語が違う（形ごと）")
    g = collections.defaultdict(list)
    for r, n, v in allr:
        if v["diff"][0]:
            g[(tuple(v["a"]), tuple(v["b"]), v["akime"], v["bkime"], n[:2])].append(r["case"])
    for k, v in g.items():
        print(f"a {k[0]}{'' if k[2] else ' 決め外れ'} | b {k[1]}{'' if k[3] else ' 決め外れ'} | {k[4]} | {len(v)}：" + "／".join(v))
    print("--- 語は同じで決め外れ（両方）")
    print([(r["case"], v["a"]) for r, n, v in allr if not v["diff"][0] and not (v["akime"] and v["bkime"])])
    print("--- 紙の語が違う・決め外れ")
    sb = [(c_, k, v) for c_, k, v in sh if v[0] != v[1] or v[0] != v[2]]
    print(len(sb), [(c_, k) for c_, k, v in sb if not any(x["diff"][0] for r in results if r["case"] == c_ for x in r["runs"].values())])
    print("--- 語は同じで欄だけが違う")
    for lab, f_ in (("線の内外（両方が当てた線）", lambda v: [x for x in v["al"] if x.rstrip("外") in [y.rstrip("外") for y in v["bl"]] and x not in v["bl"]]),
                    ("線を当てた側", lambda v: (sorted(v["al"]) != sorted(v["bl"])) and [f"a {len(v['al'])} 本 b {len(v['bl'])} 本"]),
                    ("worst の数", lambda v: v["diff"][2]), ("complete", lambda v: v["diff"][3] and [f"a {v['complete'][0]} b {v['complete'][1]}"]),
                    ("NaN の note", lambda v: v.get("nan") and v["nan"] != [True, True] and [f"a {v['nan'][0]} b {v['nan'][1]}"])):
        g = collections.defaultdict(list)
        for r, n, v in allr:
            if not v["diff"][0]:
                x = f_(v)
                if x:
                    g[(str(x), str(v["a"]), n[:2])].append(r["case"])
        print(f"## {lab}：{sum(map(len, g.values()))}")
        for k, v in g.items():
            print(f"  {k} | {len(v)}：" + "／".join(v[:12]) + (" …" if len(v) > 12 else ""))
    print("--- 語が同じで start の note が片方だけ")
    g = collections.defaultdict(list)
    for r, n, v in allr:
        if not v["diff"][0] and "st" in v and v["st"][0] != v["st"][1]:
            g[(tuple(v["st"]), str(v["a"]), n[:2])].append(r["case"])
    for k, v in g.items():
        print(f"  {k} | {len(v)}：" + "／".join(v[:14]) + (" …" if len(v) > 14 else ""))
    print("--- 大文字の形の場合の語と start の note")
    g = collections.defaultdict(list)
    for r, n, v in allr:
        if "大文字" in r["case"] and "start" in r["case"]:
            g[(str(v["a"]), str(v["b"]), str(v.get("st")), n[:2], "値は違い" in r["case"], "相手" in r["case"])].append(r["case"])
    for k, v in g.items():
        print(f"  a {k[0]} b {k[1]} note {k[2]} {k[3]} 値違い {k[4]} 相手 {k[5]} | {len(v)}：" + v[0])
    print("--- 決め39 の違いを note に書くか（[a, b]）")
    g = collections.defaultdict(list)
    for r, n, v in allr:
        if "nd" in v:
            g[(str(v["nd"]), str(v["a"]), str(v["b"]))].append(r["case"])
    for k, v in g.items():
        print(f"  {k} | {len(v)}：{v[0]}")
    print("--- 決め40・42 の場合の語と、形の違いを note に書くか（[a, b]）")
    g = collections.defaultdict(list)
    for r, n, v in allr:
        if "ks" in v:
            g[(str(v.get("ks")), str(v["a"]), str(v["b"]), n[:2], "log の NaN" in r["case"])].append(r["case"])
    for k, v in g.items():
        print(f"  note {k[0]} a {k[1]} b {k[2]} {k[3]} logNaN {k[4]} | {len(v)}：" + "／".join(v[:3]))
    print("--- 9 回目：語と、note がファイルを名指すか（[a, b]）")
    g = collections.defaultdict(list)
    for r, n, v in allr:
        if "nt" in v:
            kind = "壊れ" if ("ファイルが" in r["case"] or "1 つだけ" in r["case"]) else "型"
            g[(kind, n[:2], "log の NaN" in r["case"], "状態の NaN" in r["case"], str(v["a"]), str(v["b"]), str(v["nt"]))].append((r["case"], v["notes"]))
    for k, v in g.items():
        print(f"  {k} | {len(v)}：" + "／".join(x[0] for x in v[:3]))
        if k[6] != "[True, True]":
            print(f"      例 a「{v[0][1][0]}」b「{v[0][1][1]}」")
    print("--- 9 回目：log の NaN の M4 の note の例")
    for k, v in g.items():
        if k[2] and k[1] == "MA" and k[6] == "[True, True]":
            print(f"  {k[0]} 例 a「{v[0][1][0]}」b「{v[0][1][1]}」")
    print(f"経過 {time.time() - T0:.0f} 秒")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("使い方：awase_dan2k.py <moto の置き場> <空の置き場>")
    main(*sys.argv[1:])
