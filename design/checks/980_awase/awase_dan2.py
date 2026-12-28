"""段 2 の読みの台本 a・b の突き合わせ（作った入力と偽の門だけ。実の走りの物は読まない）。
python -I awase_dan2.py <moto の置き場> <空の置き場（無いこと）>
<moto の置き場> には kotei980.json と 980_LINES.md が在る事。台本の字は git の版から取り出して、隔離の木に置く（取り出した後は git が見つからない PATH にする）。
作った入力：a の試しの作り（tameshi_a2.Make。格子 36 は 720 歩、24 は 320 歩の実の大きさ）に、b が要る物を足した
（s の y1、st の ym、head の NTH、gate.jsonl の 1・10 の倍数の歩、M4 の記録の area を曲線の面積に）。
場合ごとに、替えた走りだけを別の置き場に書き、両方の「走り 1 本の読み」と「紙の語」を中の関数で呼んで比べる。
b の走りの組み立ては yomi_b_dan2.main の写し（下の b_one）。全部が内の置き場では、両方の main の出力と同じ事を見る。
曲線の量は、曲線の中身が同じなら覚えた値を使う。"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True
import io, json, math, copy, shutil, hashlib, subprocess, importlib.util, contextlib, collections, itertools

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(HERE + "/../../..")
VA, VB = "75847a8f9b95113046d98a4976f97bf5df884121", "bd12804ee58e3213c1e1554faeb50344f4737131"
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
    for rev, sub, names in ((VA, "980_yomi_a", ("yomi_a.py", "yomi_a2.py", "tameshi_a2.py")), (VB, "980_yomi_b", ("yomi_b.py", "yomi_b_dan2.py"))):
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
    Y = B.Y
    A1 = A.A1

    # ---- 偽の門が使われる事を先に（走りの置き場が無いまま）
    A.gate()
    f = Y.mon()
    calls = open(ops + "/calls.txt").read().split("\n")
    ok = f.__code__.co_filename == ops + "/open_gate.py" and f.__globals__.get("NISE") is True and Y.ROOT == tree
    ok = ok and len([c for c in calls if c.startswith("FAKE ")]) == 2        # a：S は 1 つめの断りで止まり、M4 を聞く
    ok = ok and A.gate()[0] == {}
    print("偽の門が使われる（a・b とも、同じ木の物）：", ok)
    if not ok:
        raise SystemExit("偽の門が使われていない：止める")
    hs, ks = A1.sha_file(table), A1.sha_file(kotei)
    kz = json.load(open(kotei, encoding="utf-8"))
    print("表の SHA-256 が固定の値：", hs == A.HYOU_SHA == kz["hyou"]["SM"]["v"])

    # ---- 覚え（曲線の中身が同じなら同じ値）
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

    # ---- 作り（a の試しの Make）
    TA = load(da + "/tameshi_a2.py", "tameshi_a2_awase")
    np = TA.np

    class Np:
        def __getattr__(s, k):
            return getattr(np, k)

        def savez(s, f, **kw):
            if "c1" in kw:
                kw["y1"] = np.zeros(1)
            if "cm" in kw:
                kw["ym"] = np.zeros(1)
            np.savez(f, **kw)
    TA.np = Np()
    MK = TA.Make(A, kotei, table)
    uniq = itertools.count()

    def write(root, name, sp):
        sp = dict(sp)
        kind, _, n, _ = name.split("_")
        ten = 256 if kind in ("MC", "S3") else 64
        sp["head"] = {"NTH": ten * (2 * int(n) // 3), **sp["head"]}
        rows0, more0 = sp["rows"], sp["more"]

        def rows(r):
            if kind[0] == "M":
                a = A1.Curve(MK.start[name][0]).A
                for q in r:
                    if "rec" in q:
                        q["rec"]["area"] = a
            return rows0(r) if rows0 else r

        def more(d):
            M = sp["M"]
            put(d + "/gate.jsonl", "".join('{"k": %d}\n' % k for k in [1] + list(range(10, M + 1, 10))))
            with open(d + "/deguchi.json") as h:
                j = json.load(h)
            j["gate_sha256"] = A1.sha_file(d + "/gate.jsonl")
            put(d + "/deguchi.json", json.dumps(j))
            if more0:
                more0(d)
        sp["rows"], sp["more"] = rows, more
        d = f"{root}/{name}"
        keyd[d] = (name, tuple((k, v.tobytes()) for k, v in sorted(sp["curves"].items())), tuple((k, v.tobytes()) for k, v in sorted(sp["mids"].items())),
                   sp["cells_from"], next(uniq) if more0 else None)
        MK.write(root, name, sp)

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

    # ---- 走り 1 本の読み
    def a_read(n, root):
        return A.read_run(f"{root}/{n}", n, ks, full="_24_" not in n)

    def b_aite(n, root):
        return B.Aite(root, n, hs, kz, ks)

    def b_one(n, root, aite):
        """yomi_b_dan2.main の、走り 1 本の所の写し"""
        q = B.Hashiri2(root, n, hs, kz, ks)
        if q.complete:
            B.ateru(q, aite)
        B.go(q, aite)
        if q.kata == "S2" and q.complete and not (aite[f"S0_{n.split('_')[1]}_24_1"].complete and aite[n.replace("_36_", "_24_")].complete):
            q.chui.append("dan1 の相手が欠けて、線 6 と床が出ない")
            if not q.word:
                q.complete = False
                q.wake.append("線 6 の入力（dan1）が欠けた")
        return q

    areads = {n: a_read(n, dan1 if "_24_" in n else dan2) for n in base}
    aite0 = {n: b_aite(n, dan1) for n in B.AITE}
    ab = {n: A.judge_run(n, areads)[0] for n in A.NAMES["M4"] + A.NAMES["S"]}
    bb = {n: b_one(n, dan2, aite0 if n.startswith("S") else {}) for n in B.S_NA + B.M_NA}

    def a_norm(x):
        st = {"OK": "OK", "FAIL": "FAIL"}.get(x["status"], "欠け")
        m = x.get("mado") or {}
        return dict(st=st, row=x["row"], word=x["word"], lines={k: (v["pass"], v["worst"]) for k, v in x["lines"].items()},
                    F=x["F"], ident=x["ident_dn_max"], p_RA=x["p_RA_max"], p_R=x["p_nominalR_max"], slope=m.get("katamuki_24_36"), note=x["note"])

    def b_norm(q):
        st = "FAIL" if q.fail else "OK" if q.complete else "欠け"
        return dict(st=st, row=q.row, word=q.word, lines={k: (v["pass"], v["worst"]) for k, v in q.lines.items()},
                    F=q.F if q.kata == "S2" else None, ident=q.ident, p_RA=q.pA, p_R=q.pR, slope=q.slope, note="・".join(q.wake) + (q.fail or ""))

    def same_num(u, v, tol):
        if u is None or v is None:
            return u is None and v is None
        return math.isclose(u, v, rel_tol=1e-6, abs_tol=tol)

    def run_diff(x, y):
        out = []
        for k in ("st", "row", "word"):
            if x[k] != y[k]:
                out.append(k)
        if x["st"] == y["st"] == "OK":
            for k in x["lines"]:
                if x["lines"][k][0] != y["lines"][k][0]:
                    out.append(f"線{k}.pass")
                elif not same_num(x["lines"][k][1], y["lines"][k][1], 1e-15):
                    out.append(f"線{k}.worst")
            for k in ("F", "ident", "p_RA", "p_R", "slope"):
                if not same_num(x[k], y[k], 1e-16 if k in ("F", "slope") else 1e-13):
                    out.append(k)
        return out

    def sheets(aa, ba, aite):
        r = {}
        for sheet, bk in (("S", "S"), ("M4", "MA")):
            x = A.sheet_word(sheet, {n: aa[n] for n in A.NAMES[sheet]})
            y = B.kami_no_go(bk, [ba[n] for n in B.KAMI[bk][1]], list(aite.values()) if bk == "S" else [])
            r[sheet] = (x["word"], y["word"])
        return r

    results, tally = [], collections.Counter()

    def compare(label, names, aa, ba, aite):
        rec = dict(case=label, runs={}, sheets=sheets(aa, ba, aite))
        for n in names:
            x, y = a_norm(aa[n]), b_norm(ba[n])
            d = run_diff(x, y)
            tally["走り"] += 1
            rec["runs"][n] = dict(diff=d, a=[x["st"], x["row"], x["word"], [k for k, v in x["lines"].items() if v[0] is False]],
                                  b=[y["st"], y["row"], y["word"], [k for k, v in y["lines"].items() if v[0] is False]],
                                  nums={k: [x[k], y[k]] for k in ("F", "slope")}, anote=x["note"][:120], bnote=y["note"][:160])
        tally["場合"] += 1
        results.append(rec)

    compare("zenbu", A.NAMES["M4"] + A.NAMES["S"], ab, bb, aite0)

    # ---- 替える場合。(名, {走り: 替え方}, 見る走り)
    V, E0, GA, LEN, R = TA.V, TA.E0, TA.GAMMA, TA.LEN, TA.R
    kk = (2 * E0 - 0.001 / 720 + 2 * GA * LEN + 0.001 / 720) * (1000 + 2 * 1200) * 2.0 ** -53
    p = TA.put
    a, c, b, b3 = "MA_h_36_2", "MC_l_36_1", "S2_l_36_2", "S3_h_36_1"
    e, z = "S2_l_24_2", "S0_l_24_1"
    B_ = {n: MK.bn[n] for n in (b, b3)}
    e36, US = 0.5 * B_[b], math.sqrt(GA / R) / 1000
    g = lambda M, N: math.sqrt(1e-24 * M / 0.01) * 2e-18
    Fof = lambda u: 180 * (3e-16 + g(720, 36)) + 10 * u
    edge = (e36 / 100 - Fof(0)) / 10

    cut = lambda *tail: (lambda s: s.update(rows=lambda q: q[:300] + list(tail)))
    rec = lambda k, f: (lambda s: s.update(rows=lambda q: (f(q[2 + k]["rec"]), q)[1]))
    rows = lambda f: (lambda s: s.update(rows=f))
    head = lambda **k: (lambda s: s["head"].update(k))
    more = lambda f: (lambda s: s.update(more=f))
    both = lambda *f: (lambda s: [g_(s) for g_ in f])
    seam = lambda x: (lambda s: (p(s["phi"], 9, 0.0), p(s["seam"], 9, x)))
    seam4 = lambda f: (lambda s: (p(s["phi"], 9, 0.0), p(s["seam"], 9, -f * V / 1000), p(s["phi"], 19, f * V / 1000), p(s["seam"], 19, f * V / 1000)))
    slope = lambda q: (lambda s: s.update(u=[e36 * 1.5 ** q] * 321))
    flat = lambda u, n: (lambda s: s.update(u=[u] * n))
    died = cut(dict(died=298, why="RuntimeError: stop line not reached"))
    lost = more(lambda d: shutil.rmtree(d))
    rm = lambda f: more(lambda d: os.remove(f"{d}/{f}"))

    def still(s):
        f = s["phi"][0] / GA
        s["L0"][:] = [LEN - n * f for n in range(720)]
        s["L1"][:] = [LEN - (n + 1) * f for n in range(720)]

    def sha_bad(d):
        with open(d + "/deguchi.json") as h:
            j = json.load(h)
        j["log_sha256"] = "0"
        put(d + "/deguchi.json", json.dumps(j))

    def st_nan(d):
        np.savez(d + "/st_002.npz", cm=np.full(24, math.nan + 0j), ym=np.zeros(1))

    c3, z3 = MK.start[b3]
    sc = lambda f: z3 + (c3 - z3) * f
    t = 2 * np.pi * np.arange(24) / 24
    t = t + 0.02 * np.sin(2 * t + 0.7)
    hump = MK.coef(z3 + R * (1 + 3e-5 * np.cos(2 * t)) * np.exp(1j * t))
    hump = z3 + (hump - z3) * math.sqrt(A1.Curve(c3).A / A1.Curve(hump).A)

    CASES = []

    def case(label, edits, look=None):
        CASES.append((label, edits, look or [n for n in edits if "_36_" in n]))

    # M4 の線と語
    case("E に 2V/1000", {a: lambda s: p(s["seam"], 9, 2 * V / 1000)})
    case("K_n/2", {a: seam(kk / 2)})
    case("1.01 K_n", {a: seam(1.01 * kk)})
    case("d_n=Phi_n/2", {a: lambda s: p(s["d"], 9, 0.0005 / 720)})
    case("線3 1.01", {c: seam(-1.01 * V / 100)})
    case("線3 0.99", {c: seam(-0.99 * V / 100)})
    case("線4 1.01", {a: seam4(1.01)})
    case("線4 0.99", {a: seam4(0.99)})
    case("L0 の継ぎ目", {a: lambda s: p(s["L0"], 10, LEN + 5e-5)})
    case("行3 散逸", {a: lambda s: (s.update(phi=[1e-9] * 720), p(s["seam"], 9, V / 100))})
    case("行3 E の幅", {a: still})
    case("行4", {a: lambda s: (s.update(n_pts=10 ** 9), p(s["seam"], 9, V / 500))})
    # M4 の止まった・NaN・欠け
    case("M4 died", {c: died})
    case("M4 died ほかの訳", {a: cut(dict(died=298, why="points outside, phase area, or a number that is not finite"))})
    case("M4 died と頭の違い", {a: both(died, head(muL=0.02))})
    case("M4 died と欄の欠け", {a: both(rows(lambda q: (q[5]["rec"]["kn"].pop("dA"), q[:300] + [dict(died=298, why="x")])[1]))})
    case("M4 書きかけの died", {a: cut('{"died": 298, "wh')})
    case("M4 NaN（died なし）", {a: rec(7, lambda q: q["E_step"].update(after=float("nan")))})
    case("M4 NaN と欄の欠け", {a: rec(7, lambda q: (q["E_step"].update(after=float("nan")), q["kn"].pop("work_e")))})
    case("M4 状態の npz に NaN", {a: more(st_nan)})
    case("M4 使わない欄の NaN", {a: rec(7, lambda q: q.update(e_H=float("nan")))})
    case("M4 done が無い", {a: cut()})
    case("M4 paused で終わる", {a: cut(dict(paused=298))})
    case("M4 done と歩の不足", {a: cut(dict(done=True, E_next=[0.0, 0.0]))})
    case("M4 歩の欠け", {a: rows(lambda q: q[:50] + q[51:])})
    case("M4 欄の欠け", {a: rec(7, lambda q: q["kn"].pop("dA"))})
    case("M4 E_next が無い", {a: rows(lambda q: q[:-1] + [dict(done=True)])})
    case("M4 仕事が 0 でない", {a: rec(7, lambda q: q.update(work=1e-9))})
    case("M4 読めない行", {a: rows(lambda q: q[:5] + ["{x"] + q[5:])})
    case("M4 NOT RUN（置き場なし）", {a: lost})
    for k, v in dict(hyou="0" * 64, muH=0.02, tau=1 / 640, center=[0.5, 0.5], ten=256, M=640, U=[0.1, 0.0], force=True, DEEP=1, load=True, CQ=0.02, T=2.0,
                     kazu=dict(file="x"), sha256={}, start_sha256="0", Nc=20, NTH=1).items():
        case(f"M4 頭の {k}", {a: head(**{k: v})})
    case("MC が 64 点", {c: head(ten=64)})
    case("M4 状態の欠け", {a: rm("st_500.npz")})
    case("M4 deguchi が無い", {a: rm("deguchi.json")})
    case("M4 gate.jsonl が無い", {a: rm("gate.jsonl")})
    case("M4 log の SHA 違い", {a: more(sha_bad)})
    case("M4 記録の area 2e-9", {a: rec(0, lambda q: q.update(area=q["area"] * (1 + 2e-9)))})
    case("M4 cells が log と状態で違う", {a: rec(7, lambda q: q.update(cells=[1, 0]))})
    case("M4 visc が負", {a: rec(7, lambda q: q["E_step"].update(visc=-1e-30))})
    case("M4 died と欠けの 2 本", {a: died, c: cut()})
    case("M4 欠けと線の外の 2 本", {a: cut(), c: seam(-1.01 * V / 100)})
    # S の線と語
    case("線7 u 1.03", {b3: lambda s: p(s["u"], 720, 1.03 * B_[b3])})
    case("線7 u 1.01", {b3: lambda s: p(s["u"], 720, 1.01 * B_[b3])})
    case("線7 速さ 1.01", {b3: lambda s: p(s["spd"], 1, 1.01 * US)})
    case("線7 速さ 0.99", {b3: lambda s: p(s["spd"], 1, 0.99 * US)})
    case("線8 面積", {b3: lambda s: s["curves"].update({100: sc(1 + 5e-12)})})
    case("線8 形", {b3: lambda s: s["curves"].update({100: hump})})
    case("線8 名目の R", {b3: lambda s: s["curves"].update({k: sc(1 + min(k, 4) * 0.6e-6) for k in range(1, 721)})})
    case("線8 R_A", {b3: lambda s: s["curves"].update({99: sc(1 + 1.5e-6), 100: sc(1 - 1.5e-6)})})
    case("cells が替わる", {b3: lambda s: s.update(cells_from=100)})
    case("S died", {b3: died})
    case("S NaN", {b3: rec(3, lambda q: q.update(u_rho=float("nan")))})
    case("S done が無い", {b3: cut()})
    case("S NOT RUN", {b3: lost})
    case("S B_N 違い", {b3: lambda s: s.update(bn=1 + 1e-9)})
    case("S3 の粘性の入れ替え", {b3: head(muL=1e-4, muH=0.01)})
    case("S 欠けと線の外の 2 本", {b3: cut(), b: lambda s: p(s["spd"], 1, 1.01 * US)})
    # 窓と傾き（段 1 の側も替える）
    case("傾き 1.9", {e: slope(1.9)}, [b])
    case("傾き 1.8+1e-9", {e: slope(1.8 + 1e-9)}, [b])
    case("傾き 1.8-1e-9", {e: slope(1.8 - 1e-9)}, [b])
    case("傾き 1.7", {e: slope(1.7)}, [b])
    case("24 の 81 歩め", {e: both(slope(1.7), lambda s: p(s["u"], 81, e36 * 1.5 ** 4))}, [b])
    case("24 の 80 歩め", {e: both(slope(1.7), lambda s: p(s["u"], 80, e36 * 1.5 ** 4))}, [b])
    case("24 が 1e-11 ちょうど", {e: flat(1e-11, 321)}, [b])
    case("24 が .25 まで 1e-11、後で大", {e: both(flat(1e-11, 321), lambda s: p(s["u"], 200, e36 * 1.5 ** 4))}, [b])
    case("36 が 1e-11 ちょうど", {b: flat(1e-11, 721)})
    case("100F が少し上", {z: flat(edge * 1.001, 321)}, [b])
    case("100F が少し下", {z: flat(edge * 0.999, 321)}, [b])
    case("読めないと傾き 1.7", {z: flat(edge * 1.001, 321), e: slope(1.7)}, [b])
    case("S0 の .25 より後", {z: lambda s: p(s["u"], 81, 1e-9)}, [b])
    case("e_n が大きい", {b: lambda s: s.update(dual=1e-11)})
    case("36 の 181 歩め", {b: lambda s: p(s["u"], 181, 1.03 * B_[b])})
    case("24 が 1e-11 以下と線7 の外", {e: flat(1e-11, 321), b: lambda s: p(s["spd"], 1, 1.01 * US)}, [b])
    case("傾き 1.7 と線7 の外", {e: slope(1.7), b: lambda s: p(s["spd"], 1, 1.01 * US)}, [b])
    case("S0 が欠ける", {z: cut()}, [b])
    case("S0 が欠け、24 が 1e-11 以下", {z: cut(), e: flat(1e-11, 321)}, [b])
    case("S0 が欠け、線7 の外", {z: cut(), b: lambda s: p(s["spd"], 1, 1.01 * US)}, [b])
    case("S0 が欠け、傾き 1.7", {z: cut(), e: slope(1.7)}, [b])
    case("S0 が欠け、36 が 1e-11", {z: cut(), b: flat(1e-11, 721)})
    case("S0 が died",{z: cut(dict(died=298, why="x"))}, [b])
    case("24 の欄の欠け", {e: rec(3, lambda q: q.pop("u_rho"))}, [b])
    case("24 の NaN", {e: rec(3, lambda q: q.update(u_rho=float("nan")))}, [b])
    case("24 の頭の違い", {e: head(muL=0.02)}, [b])
    case("24 の deguchi が無い", {e: rm("deguchi.json")}, [b])
    case("24 の状態の欠け", {e: rm("s_005.npz")}, [b])
    case("24 の log の SHA 違い", {e: more(sha_bad)}, [b])
    case("24 の u_rho のほかの欄の欠け", {e: rec(3, lambda q: q.pop("umax_H"))}, [b])

    for i, (label, edits, look) in enumerate(CASES):
        root = f"{oki}/c{i}"
        os.makedirs(root)
        ar, ai, aa, ba = dict(areads), dict(aite0), dict(ab), dict(bb)
        for n, edit in edits.items():
            sp = copy.copy(base[n])
            for k in ("seam", "d", "L0", "L1", "phi", "u", "spd"):
                sp[k] = list(sp[k])
            for k in ("curves", "mids", "head"):
                sp[k] = dict(sp[k])
            edit(sp)
            write(root, n, sp)
            ar[n] = a_read(n, root)
            if "_24_" in n:
                ai[n] = b_aite(n, root)
        again = set(look) | {n for n in edits if "_36_" in n}
        for n in again:
            aa[n] = A.judge_run(n, ar)[0]
            ba[n] = b_one(n, root if n in edits else dan2, ai if n.startswith("S") else {})
        compare(label, sorted(again), aa, ba, ai)
        shutil.rmtree(root)

    # ---- 両方の main：許しと、開くファイル
    record, on = [], [False]

    def hook(ev, args):
        if on[0] and ev in ("open", "os.listdir", "os.scandir") and args and isinstance(args[0], (str, bytes)):
            record.append(os.fsdecode(args[0]))
    sys.addaudithook(hook)
    mains = {}
    for label, allow in (("全部", (GS1, GS2, GM)), ("M4 だけ", (GM,)), ("S-dan2 と M4", (GS2, GM)), ("S-dan1 と M4", (GS1, GM)), ("S の 2 つ", (GS1, GS2)),
                         ("S-dan2 だけ", (GS2,)), ("無し", ())):
        put(ops + "/allow.txt", " ".join(allow))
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
            first = next((i for i, x in enumerate(record) if x.startswith((dan1, dan2))), None)
            gates = [i for i, x in enumerate(record) if x == ops + "/calls.txt"]
            d1 = sorted({x[len(dan1) + 1:] for x in record if x.startswith(dan1 + "/")})
            d2 = sorted({x[len(dan2) + 1:].split("/")[0] for x in record if x.startswith(dan2 + "/")})
            kinds = collections.Counter(("状態" if x.endswith(".npz") else x.split("/")[-1]) for x in d1)
            s_open = GS1 in allow and GS2 in allow
            m_open = GM in allow
            want2 = set(A.NAMES["S"] if s_open else []) | set(A.NAMES["M4"] if m_open else [])
            want1 = set(A.DAN1) if s_open else set()
            okr = (set(d2) == want2 and {x.split("/")[0] for x in d1} == want1 and not any("/S1_" in x for x in record)
                   and (first is None or max(gates) < first) and code == (0 if want2 else 1) and (o is None) == (not want2)
                   and (o is None or set(o["runs"]) == want2))
            print(f"許し {label} {w}：{'期待どおり' if okr else '外れ'}  符号 {code}  dan1 {len({x.split('/')[0] for x in d1})} 本 {dict(kinds)}  dan2 {len(d2)} 本  紙の鍵 {None if o is None else sorted(o['sheets'])}")
            mains.setdefault(label, {})[w] = o
    # 走り 1 本の写し（b_one・judge_run）が main の出力と同じか（全部の許し）
    oa, ob = mains["全部"]["a"], mains["全部"]["b"]
    okm = all(oa["runs"][n] == json.loads(json.dumps(ab[n])) for n in ab)
    okm = okm and all((ob["runs"][n]["complete"], ob["runs"][n]["lines"], ob["runs"][n]["F"]) == (q.complete, json.loads(json.dumps(q.lines)), q.F if q.kata == "S2" else None) for n, q in bb.items())
    sw = sheets(ab, bb, aite0)
    okm = okm and all((oa["sheets"][k]["word"], ob["sheets"][bk]["word"]) == sw[k] for k, bk in (("S", "S"), ("M4", "MA")))
    print("中で呼んだ読みと、main の出力が同じ：", okm)

    put(oki + "/kekka.json", json.dumps(results, ensure_ascii=False))
    nrun = sum(len(r["runs"]) for r in results)
    bad = [(r["case"], n, v) for r in results for n, v in r["runs"].items() if v["diff"]]
    fields = collections.Counter(k for _, _, v in bad for k in v["diff"])
    lines_bad = sum(1 for _, _, v in bad if any(k.startswith("線") or k in ("F", "ident", "p_RA", "p_R", "slope") for k in v["diff"]))
    print(f"場合 {len(results)}、走りの比べ {nrun}、合わない走り {len(bad)}、線・数が合わない走り {lines_bad}、欄 {dict(fields)}")
    sheet_bad = [(r["case"], k, v) for r in results for k, v in r["sheets"].items() if v[0] != v[1]]
    print(f"紙の語の比べ {2 * len(results)}、合わない {len(sheet_bad)}")
    print("--- zenbu の違い")
    z0 = results[0]["runs"]
    grp = collections.Counter((n[:2], str(v["diff"]), str(v["a"]), str(v["b"])) for n, v in z0.items() if v["diff"])
    for k, v in grp.items():
        print(" ", v, "本", *k)
    print("紙", results[0]["sheets"])
    print("--- 場合ごとの違い（全部が内の M4 の行 6 だけの違いは除く）")
    for r in results[1:]:
        for n, v in r["runs"].items():
            if v["diff"] and not (v["a"][:3] == ["OK", 6, "条件付き"] and v["b"][:3] == ["OK", None, None] and v["diff"] == ["row", "word"]):
                print(f"{r['case']} | {n} | {','.join(v['diff'])} | a {v['a']} {v['nums']['slope'][0]} | b {v['b']} | a:{v['anote'][:70]} | b:{v['bnote'][:90]}")
        for k, v in r["sheets"].items():
            if v[0] != v[1]:
                print(f"{r['case']} | 紙 {k} | a {v[0]} | b {v[1]}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("使い方：awase_dan2.py <moto の置き場> <空の置き場>")
    main(*sys.argv[1:])
