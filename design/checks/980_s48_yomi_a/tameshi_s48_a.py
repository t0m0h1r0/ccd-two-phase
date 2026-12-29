"""yomi_s48_a.py を、作った入力と偽の門で確かめる。tameshi_s48_a.py <一時の場所（無いこと）> <kotei980.json> <表 980_LINES.md>
一時の場所に木を作り、台本の写しと偽の tools/ops/open_gate.py を置く。偽の門が使われる事を先に確かめ、外れたら何も試さない。実の走りは読まない。
門・引数・もとの 2 本は、台本を別の過程で流す。1 本だけ替える場合は、同じ過程で写しの read_run・judge_run・sheet_word を呼ぶ（状態の読みと曲線の表は、試しの側で控えて速くする。控えの有り無しで値が同じ事を先に見る）。"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import copy, hashlib, importlib.util, json, math, shutil, subprocess, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FAKE = '''"""偽の門（試し専用）。git を呼ばない。allow.txt に在る組だけを許す"""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
def require_open(table_version, group, repo=None):
    with open(os.path.join(HERE, "calls.txt"), "a") as f: f.write("FAKE %s %s\\n" % (table_version, group))
    with open(os.path.join(HERE, "allow.txt")) as f: ok = f.read().split()
    if group not in ok: raise SystemExit("FAKE-GATE: not permitted " + group)
    return "0" * 40
'''
GAMMA, R, N, NC, M, TAU = 0.1, 0.26, 48, 32, 1280, 1.0 / 1280
L, H = "S0_l_48_1", "S0_h_48_1"
up, down = lambda v: math.nextafter(v, math.inf), lambda v: math.nextafter(v, 0.0)


def load_mod(path, name):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def sha(f):
    with open(f, "rb") as h: return hashlib.sha256(h.read()).hexdigest()


class Make:
    """走りの記録の形（8447b7bf の run980.py の head・rec・done、kn980.py の kn、gate980.py の k、dan980.py の deguchi.json）で書く"""
    def __init__(s, Y, tmp):
        s.Y, s.tmp = Y, tmp; F0 = [float(v) for v in Y.A1.basis()[0]]; s.G = np.zeros((NC, NC))
        for j in range(NC):
            for a in range(6): s.G[j, (j + a - 2) % NC] += F0[a]
        t = 2 * np.pi * np.arange(NC) / NC; s.t = t; s.c0 = s.coef(0.5 + 0.5j + R * np.exp(1j * t)); s.A0 = Y.A1.Curve(s.c0).A

    def coef(s, z): return np.linalg.solve(s.G, z.real) + 1j * np.linalg.solve(s.G, z.imag)

    def kei(s, m, a, area=1.0):
        """m 山で振幅 a R のゆがみ、面積は始めの円の area 倍"""
        c = s.coef(R * (1 + a * np.cos(m * s.t)) * np.exp(1j * s.t)); return c * math.sqrt(area * s.A0 / s.Y.A1.Curve(c).A) + (0.5 + 0.5j)

    def base(s): return dict(u=[1e-13] * (M + 1), spd=[1e-12] * (M + 1), dual=[1e-16] * M, curves={}, mids={}, cells=None, c0=s.c0, head={}, rows=None, ato=None)

    def write(s, d, name, sp, moto=None):
        """moto：同じ中身の状態を hard link で置く、もとの走り"""
        os.makedirs(d); light, inn = 0.001, name[3] == "l"; c0, done, areas, seen = sp["c0"], {}, [], {}

        def npz(f, c, cells, key):
            k = (key, c.tobytes(), cells)
            if k in done: os.link(done[k], f)
            elif moto and c is s.c0 and cells == (0, 0): os.link(f"{moto}/{'s_000' if key == 'c1' else 'st_001'}.npz", f); done[k] = f
            else: np.savez(f, **{key: c, "y1" if key == "c1" else "ym": np.zeros(4), **({"cells": np.array(cells)} if key == "c1" else {})}); done[k] = f
        for k in range(M + 1):
            c = sp["curves"].get(k, c0); ce = (1, 0) if sp["cells"] and k >= sp["cells"] else (0, 0)
            if ce != (0, 0): c = c - complex(*ce) / N
            if c.tobytes() not in seen: seen[c.tobytes()] = s.Y.A1.Curve(c).A
            areas.append(seen[c.tobytes()]); npz(f"{d}/s_{k:03d}.npz", c, ce, "c1")
            if k: npz(f"{d}/st_{k:03d}.npz", sp["mids"].get(k, c), (0, 0), "cm")
        head = dict(name=name, kind="S0", drop=name[3], pos="1", kazu=None, hyou=s.Y.A2.HYOU_SHA, notes=[], ten=64, kn=True, U=[0.0, 0.0], N=N, Nc=NC, M=M, r=1000.0 if inn else .001, rL=light if inn else 1.0, rH=1.0 if inn else light, muL=.01, muH=.01, theta=.08, NTH=64 * NC, WT="mass",
                    WL=.5, SGM=GAMMA, R=R, center=[0.5, 0.5], T=1.0, tau=TAU, force=False, load=False, CQ=.01, DEEP=0, start_sha256=hashlib.sha256(c0.tobytes()).hexdigest(), sha256=dict(s.Y.FILES)); head.update(sp["head"])
        E, vis = 1e-30, 1e-33; rows = [dict(head=head), dict(lines=dict(curve=1e-13, solve=1e-12, theta=1e-12, map=1e-16), CQ=.01)]
        rec = lambda k: dict(k=k, u_rho=sp["u"][k], umax_L=sp["spd"][k] / 2, umax_H=sp["spd"][k], area=areas[k], E=E, e_L=float("nan"))
        rows.append(dict(rec=rec(0)))
        for n in range(M):
            rows.append(dict(rec=dict(rec(n + 1), cells=[1, 0] if sp["cells"] and n + 1 >= sp["cells"] else [0, 0], E_step=dict(before=E, after=E, visc=vis), work=0.0, dsurf=0.0, stop=dict(curve=1e-18, solve=1e-18, theta=1e-18, map=1e-18, theta_it=[[1.0]]),
                                      kn=dict(L0=1.6, L1=1.6, work_s=0.0, work_e=0.0, drop=0.0, mu=0.0, dA=0.0, dual_s=sp["dual"][n], dual_e=sp["dual"][n], n_pts=1000, n_curve=1600, sg=GAMMA))))
        rows.append(dict(done=True, secs=1.0, cpu=1.0, peak_GB=1.0, E_next=[E, 0.0]))
        if sp["rows"]: rows = sp["rows"](rows) or rows
        with open(d + "/log", "w") as f: f.writelines((q if isinstance(q, str) else json.dumps(q)) + "\n" for q in rows)
        with open(d + "/gate.jsonl", "w") as f: f.writelines('{"k": %d}\n' % k for k in [1, *range(10, M + 1, 10)])
        s.deguchi(d, name); s.bn(d, name)
        if sp["ato"]: sp["ato"](d)

    def bn(s, d, na, **k):
        """bn980.py の終わりの 1 行の形（数は字）。k の値が None の欄は書かない"""
        q = dict(name=na, B_N="1.2345678901234567e-10", L_minus="7.6207896051e-20", L_h="1.633628179866692", A="0.2123716634", keta=50); q.update(k)
        with open(d + "/bn.json", "w") as f: f.write(json.dumps({a: b for a, b in q.items() if b is not None}) + "\n")

    def deguchi(s, d, name, **k):
        q = dict(name=name, steps=M, log_sha256=sha(d + "/log"), gate_sha256=sha(d + "/gate.jsonl"), commit=s.Y.HAN); q.update(k)
        with open(d + "/deguchi.json", "w") as f: json.dump({a: b for a, b in q.items() if b is not None}, f)


def main(tmp, kotei, table):
    t0 = time.time(); os.makedirs(tmp); tool, ops, hon, ba = tmp + "/tree/design/checks/980_s48_yomi_a", tmp + "/tree/tools/ops", tmp + "/hon", tmp + "/ba"
    os.makedirs(ops); os.makedirs(hon); os.makedirs(ba); shutil.copytree(HERE, tool, ignore=shutil.ignore_patterns("__pycache__")); results = []
    with open(ops + "/open_gate.py", "w") as f: f.write(FAKE)

    def allow(*g):
        with open(ops + "/allow.txt", "w") as f: f.write(" ".join(g))

    def run(h=hon, ko=kotei, tab=table):
        o = tmp + "/out.json"
        if os.path.exists(o): os.remove(o)
        p = subprocess.run([sys.executable, "-I", "-B", tool + "/yomi_s48_a.py", h, ko, tab, o], capture_output=True, text=True)
        if not os.path.exists(o): return p, None
        with open(o) as f: return p, json.load(f)

    def check(label, cond, info=""):
        results.append(bool(cond)); print(("OK " if cond else "NG ") + label + ("" if cond else " : " + str(info)[:700]), flush=True)

    def owari():
        print(f"{sum(results)}/{len(results)} 秒 {time.time() - t0:.0f}"); return 0 if all(results) else 1

    # --- 門 ---
    allow(); p, q = run(tmp + "/nai"); calls = open(ops + "/calls.txt").read() if os.path.exists(ops + "/calls.txt") else ""
    check("偽の門が使われ、表の版と組の名が渡り、許しが無ければ出力が無い", p.returncode == 1 and q is None and "FAKE-GATE" in p.stderr and calls == "FAKE f3e581bf41e6be8f880993bbf08a49eeed3b9954 980-S-dan3\n", p.stderr)
    if not results[-1]: raise SystemExit("偽の門が使われていない：止める")
    allow("980-S-dan1", "980-S-dan2"); p, q = run(tmp + "/nai"); check("段 1・段 2 の許しだけでは開かない", p.returncode == 1 and q is None and "FAKE-GATE" in p.stderr, p.stderr)
    allow("980-S-dan3"); p, q = run(tmp + "/nai"); check("記録が無い 2 本は NOT RUN・行 1 判定不能、組も判定不能", q and list(q["runs"]) == [L, H] and all((x["status"], x["row"], x["word"]) == ("NOT RUN", 1, "判定不能") for x in q["runs"].values()) and q["sheets"]["S"]["word"] == "判定不能", p.stderr or q)
    for f, src in (("hyou", table), ("kotei", kotei)):
        with open(src, "rb") as h, open(f"{tmp}/{f}_chigai", "wb") as g: g.write(h.read() + b"\n")
    p, q = run(tmp + "/nai", tab=tmp + "/hyou_chigai"); check("表が 1 字違うと止まる", p.returncode == 1 and q is None and "固定の表" in p.stderr, p.stderr)
    p, q = run(tmp + "/nai", ko=tmp + "/kotei_chigai"); check("数の紙が 1 字違うと止まる", p.returncode == 1 and q is None and "kotei980.json" in p.stderr, p.stderr)

    # --- もとの 2 本 ---
    Y = load_mod(tool + "/yomi_s48_a.py", "yomi_s48_copy"); mk = Make(Y, tmp)
    for n in (L, H): mk.write(f"{hon}/{n}", n, mk.base())
    opened, watch = [], [False]

    def hook(ev, a):
        if watch[0] and ev == "open" and isinstance(a[0], (str, os.PathLike)) and os.fspath(a[0]).startswith(hon): opened.append(os.path.relpath(os.fspath(a[0]), hon))
        if watch[0] and ev in ("os.listdir", "os.scandir", "os.stat"): opened.append(ev)
    sys.addaudithook(hook); allow(); watch[0] = True; toma = ""
    try: Y.main(hon, kotei, table, tmp + "/x.json")
    except SystemExit as e: toma = str(e)
    watch[0] = False; check("門が閉じている時、走りの場所のファイルを 1 つも開かない（記録は在る）", "FAKE-GATE" in toma and not opened and not os.path.exists(tmp + "/x.json"), (toma, opened[:5]))
    allow("980-S-dan3"); p, q = run(); r = q["runs"] if q else {}
    check("全部が内：線 5・8 は内、ほかの線は null、語は出ない（合格の語が無い）", q and all(x["status"] == "OK" and x["complete"] and x["row"] is None and x["word"] is None and x["lines"]["5"]["pass"] and x["lines"]["8"]["pass"] and all(x["lines"][k]["pass"] is None for k in ("1", "1a", "2", "3", "4", "6", "7")) and x["note"].startswith("語はまだ出ない") for x in r.values()) and q["sheets"]["S"]["word"] is None, p.stderr or q)
    if not all(results): owari(); raise SystemExit("もとの入力で外れ：ここで止める")
    te = M * (3e-16 + math.sqrt(1e-33 / (TAU * .01)) * 2e-18); check("床 F の手の数（密度は重い方）", all(math.isclose(x["F"], te, rel_tol=1e-9) for x in r.values()), (r[L]["F"], te))
    watch[0] = True; reads = {n: Y.read_run(f"{hon}/{n}", n) for n in (L, H)}; watch[0] = False
    want = {f"{n}/{f}" for n in (L, H) for f in ["log", "deguchi.json", "gate.jsonl", "bn.json"] + [f"s_{k:03d}.npz" for k in range(M + 1)] + [f"st_{k:03d}.npz" for k in range(1, M + 1)]}
    check("開くのは log・deguchi.json・gate.jsonl・bn.json・状態だけ", {f for f in opened if not f.startswith("os.")} == want, sorted({f for f in opened if not f.startswith("os.")} ^ want)[:5])

    # --- 控え（試しの側だけ） ---
    npload, curve, kept, kc = np.load, Y.A1.Curve, {}, {}

    class Z(dict):
        files = property(lambda s: list(s)); __enter__ = lambda s: s; __exit__ = lambda s, *a: None

    def load(f, *a, **k):
        i = os.stat(f); key = (i.st_ino, i.st_mtime_ns, i.st_size)
        if key not in kept:
            with npload(f, *a, **k) as z: kept[key] = Z({n: np.array(z[n]) for n in z.files})
        return kept[key]

    def Curve(c):
        if c.tobytes() not in kc: kc[c.tobytes()] = curve(c)
        return kc[c.tobytes()]
    np.load, Y.A1.Curve = load, Curve; got = {n: Y.judge_run(Y.read_run(f"{hon}/{n}", n)) for n in (L, H)}
    check("控えを付けても、別の過程の出力と同じ", got == r, got); ban = [0]; good = r[L]

    def case(label, edit, expect, name=H, kumi=True):
        ban[0] += 1; d = f"{ba}/{ban[0]:03d}"; sp = copy.copy(mk.base()); e = edit(sp)
        if isinstance(e, dict): sp.update(e)
        mk.write(f"{d}/{name}", name, sp, moto=f"{hon}/{name}"); x = Y.judge_run(Y.read_run(f"{d}/{name}", name)); json.dumps(x, allow_nan=False)
        shutil.rmtree(d); o = L if name == H else H; sh = Y.sheet_word({k: x if k == name else r[o] for k in Y.NAMES})
        check(label, expect(x) and sh["word"] == x["word"] and (x["word"] is None or sh["runs"] == [name]) and x["word"] not in ("達成済み", "条件付き"), (x, sh)); return x
    is_ = lambda row, word, status="OK", out=None, note="": lambda x: (x["row"], x["word"], x["status"]) == (row, word, status) and (out is None or [k for k, v in x["lines"].items() if v["pass"] is False] == out) and note in x["note"]
    uchi = is_(None, None, out=[]); soto5, soto8, soto58 = is_(4, "未達", out=["5"]), is_(4, "未達", out=["8"]), is_(4, "未達", out=["5", "8"]); yomenai = is_(3, "判定不能", out=["5"]); bad = lambda note="": is_(1, "判定不能", "INVALID", out=[], note=note)
    one = lambda key, k, v: lambda s: {key: [v if i == k else a for i, a in enumerate(s[key])]}
    # 線 5
    for k in (0, 700, M):
        case(f"線 5：|u|_rho が歩 {k} だけ 1e-11 ちょうど → 内", one("u", k, 1e-11), uchi); case(f"線 5：歩 {k} だけ 1e-11 のすぐ上 → 外、未達", one("u", k, up(1e-11)), lambda x, k=k: soto5(x) and x["u_rho_max_k"] == k)
    case("線 5：|u|_rho が 1e-11 のすぐ下 → 内", one("u", 9, down(1e-11)), uchi, L)
    for n in (L, H):
        case(f"線 5：速さが 1e-9 のすぐ下 → 内（{n}）", one("spd", 1279, down(1e-9)), uchi, n); case(f"線 5：速さが 1e-9 のすぐ上 → 外（{n}）", one("spd", 1279, up(1e-9)), soto5, n)
    case("線 5：速さが 1e-9 ちょうど → 内", one("spd", 3, 1e-9), uchi)

    def umaxL(rows): rows[50]["rec"]["umax_L"] = 1.1e-9
    case("線 5：軽い側の欄 umax_L だけが外 → 外", lambda s: dict(rows=umaxL), soto5)
    # 床と行 3・4
    F = lambda v: lambda s: dict(dual=[(v - (te - M * 3e-16)) / (3 * M)] * M)
    both = lambda a, b: lambda s: {**a(s), **b(s)}; uo = one("u", 9, 1.1e-11)
    case("行 4：線 5 の外、F が 1e-11 のすぐ下（1e-6 の割合）→ 未達", both(uo, F(1e-11 * (1 - 1e-6))), lambda x: soto5(x) and x["F"] < 1e-11)
    case("行 3：線 5 の外、F が 1e-11 のすぐ上 → 判定不能", both(uo, F(1e-11 * (1 + 1e-6))), lambda x: yomenai(x) and x["F"] > 1e-11)
    case("行 3：速さだけの外でも、F が大きければ判定不能", both(one("spd", 9, 2e-9), F(2e-11)), yomenai)
    case("線 5 の内なら、F が大きくても語は出ない", F(1e-9), uchi)
    af = lambda s: dict(dual=[1e308] * M); jyuu = lambda out: lambda x: is_(10, "判定不能", out=out, note="有限でない")(x) and x["F"] is None
    case("F の和があふれる：線は内 → 行 10", af, jyuu([])); case("F の和があふれる：線 5 の外 → 行 10（行 3 より先）", both(uo, af), jyuu(["5"])); case("F の和があふれる：線 8 の外 → 行 10（行 4 より先）", both(af, lambda s: dict(curves={M: mk.kei(3, 2e-5)})), jyuu(["8"]), L)
    def afureru(k, **kn):
        def g(rows):
            x = rows[2 + k]["rec"]; x["E_step"].update(before=1e308, after=-1e308); x["kn"].update(kn)
        return lambda s: dict(rows=g)
    ji = lambda out: lambda x: is_(10, "判定不能", out=out, note="恒等式の差 が有限でない")(x) and x["ident_dn_max"] is None and x["F"] is not None
    case("恒等式の差があふれる（無限）→ 行 10", afureru(5), ji([])); case("恒等式の差が NaN（後の歩だけ）→ 行 10", afureru(900, work_s=1e308), ji([]), L)
    case("恒等式の差があふれる：線 5 の外 → 行 10（行 4 より先）", both(uo, afureru(5)), ji(["5"]))
    # 線 8（別の数えの側の値と、内外）
    k0 = 640; sh = lambda a: {k: mk.kei(3, a) for k in range(k0, M + 1)}; ar = lambda e: {k: mk.kei(3, 0.0, 1 + e) for k in range(k0, M + 1)}; near = lambda v, w, t: math.isclose(v, w, rel_tol=t)
    case("線 8：面積が 1 + .99e-12 倍 → 内", lambda s: dict(curves=ar(.99e-12)), lambda x: uchi(x) and near(x["menseki_max"], .99e-12, 2e-3)); case("線 8：面積が 1 + 1.01e-12 倍 → 外", lambda s: dict(curves=ar(1.01e-12)), lambda x: soto8(x) and near(x["menseki_max"], 1.01e-12, 2e-3))
    case("線 8：面積が 1 − 1.01e-12 倍 → 外", lambda s: dict(curves=ar(-1.01e-12)), soto8, L)
    case("線 8：3 山のゆがみ .99e-5 → 内", lambda s: dict(curves=sh(.99e-5)), lambda x: uchi(x) and near(x["katachi_max"], .99e-5, 5e-3)); case("線 8：3 山のゆがみ 1.01e-5 → 外（形だけ）", lambda s: dict(curves=sh(1.01e-5)), lambda x: soto8(x) and near(x["katachi_max"], 1.01e-5, 5e-3) and x["menseki_max"] <= 1e-12 and x["p_RA_max"] <= 1e-6)
    case("線 8：歩 1280 だけの形の外 → 外", lambda s: dict(curves={M: mk.kei(3, 1.01e-5)}), soto8)
    # 圧力だけ：8 山のゆがみ .9e-5 と、途中の曲線 cm の 8 山のゆがみ b
    A = Y.A1; c8 = mk.kei(8, .9e-5); o_, a_ = curve(c8), curve(c8); pq = lambda b: abs(A.pressure_q(o_, curve(mk.kei(8, b)), a_, curve(c8)) * R - 1); lo, hi = 0.0, .1
    check("圧力だけの入力が作れる", pq(lo) < .99e-6 < 1.01e-6 < pq(hi), (pq(lo), pq(hi)))
    def solve(v):
        a, b = lo, hi
        for _ in range(40): m = (a + b) / 2; a, b = (m, b) if pq(m) < v else (a, m)
        return a
    pp = lambda v: lambda s: dict(curves={k: c8 for k in range(k0, M + 1)}, mids={k0 + 5: mk.kei(8, solve(v))})
    case("線 8：圧力の外れ .99e-6 → 内", pp(.99e-6), lambda x: uchi(x) and near(x["p_nominalR_max"], .99e-6, 1e-3)); case("線 8：圧力の外れ 1.01e-6 → 外（圧力だけ）", pp(1.01e-6), lambda x: soto8(x) and near(x["p_nominalR_max"], 1.01e-6, 1e-3) and near(x["p_RA_max"], 1.01e-6, 1e-3) and x["menseki_max"] <= 1e-12 and x["katachi_max"] <= 1e-5)
    case("線 5・8 の外、F は小さい → 行 4、2 つとも名指す", both(uo, lambda s: dict(curves=sh(2e-5))), soto58)
    case("線 5・8 の外、F が大きい → 行 3 が先、線 8 の外は note", both(both(uo, F(2e-11)), lambda s: dict(curves=sh(2e-5))), is_(3, "判定不能", out=["5", "8"], note="線 8 も外"))
    case("線 8 だけの外、F が大きい → 行 4", both(F(2e-11), lambda s: dict(curves=sh(2e-5))), soto8)
    # 止まった・NaN
    rw = lambda g: lambda s: dict(rows=g)
    case("died（停止の線に届かない）→ 行 1、訳と歩が note に出る", rw(lambda q: q[:500] + [dict(died=498, why="RuntimeError: stop line not reached")]), bad("stop line not reached"))
    case("書きかけの died の行 → 行 1", rw(lambda q: q[:500] + ['{"died": 498, "wh']), bad("died")); case("died の走りに線 5 の外の歩が在っても、行 1", both(uo, rw(lambda q: q[:500] + [dict(died=498, why="x")])), bad("died"))

    def put(k, v, *key):
        def g(rows):
            x = rows[2 + k]["rec"]
            for a in key[:-1]: x = x[a]
            if v is None: del x[key[-1]]
            else: x[key[-1]] = v
        return rw(g)
    nan, inf = float("nan"), float("inf")
    for w, k, v, key in (("u_rho が NaN", 5, nan, ("u_rho",)), ("u_rho が無限", 1280, inf, ("u_rho",)), ("umax_H が NaN", 0, nan, ("umax_H",)), ("umax_L が −無限", 7, -inf, ("umax_L",)), ("kn.dual_s が NaN", 7, nan, ("kn", "dual_s")), ("stop.theta が無限", 7, inf, ("stop", "theta")), ("area が NaN", 7, nan, ("area",))):
        case(f"有限でない数：歩 {k} の {w} → 行 1", put(k, v, *key), bad(key[-1]))
    case("使わない欄 e_L の NaN は語に効かない（もとの入力の全部の歩に在る）", lambda s: {}, uchi)

    def npz(f, **k):
        def g(d):
            with npload(f"{d}/{f}") as z: q = {n: np.array(z[n]) for n in z.files}
            os.remove(f"{d}/{f}"); q.update(k); np.savez(f"{d}/{f}", **{a: b for a, b in q.items() if b is not None})
        return lambda s: dict(ato=g)
    c_ = mk.c0.copy(); c_[3] = nan
    for w, e, n in (("s_ の y1 が NaN", npz("s_700.npz", y1=np.array([0., nan, 0., 0.])), "s_700"), ("st_ の cm が NaN", npz("st_700.npz", cm=c_), "st_700"), ("始めの曲線が NaN", npz("s_000.npz", c1=c_), "s_000")): case(f"状態の {w} → 行 1", e, bad(n))
    # 欠け・形
    for w, k, key in (("u_rho", 5, ("u_rho",)), ("umax_L", 0, ("umax_L",)), ("kn.dual_e", 1280, ("kn", "dual_e")), ("stop.map", 5, ("stop", "map")), ("E_step.visc", 5, ("E_step", "visc")), ("cells", 5, ("cells",)), ("kn の全部", 5, ("kn",))): case(f"欄の欠け：{w} → 行 1", put(k, None, *key), bad("欄の欠け"))
    case("欄が字 → 行 1", put(5, "1e-13", "u_rho"), bad("欄の欠け")); case("桁の多すぎる整数 → 行 1（落ちない）", put(5, 10 ** 400, "u_rho"), bad()); case("cells が 3 つ → 行 1", put(5, [0, 0, 0], "cells"), bad("cells"))
    case("歩が 1 つ欠ける → 行 1", rw(lambda q: q[:600] + q[601:]), bad("歩の欠け：598")); case("歩の行が重なる → 行 1", rw(lambda q: q[:600] + q[599:]), bad("重なり")); case("歩の順が入れ替わる → 行 1", rw(lambda q: q[:600] + [q[601], q[600]] + q[602:]), bad("順"))
    case("終わりの行が無い → NOT RUN・行 1", rw(lambda q: q[:-1]), is_(1, "判定不能", "NOT RUN", out=[])); case("途中で切れて paused → NOT RUN・行 1", rw(lambda q: q[:500] + [dict(paused=497)]), is_(1, "判定不能", "NOT RUN", out=[]))
    case("続きから流した印（resumed）が在っても読める", rw(lambda q: q[:500] + [dict(resumed=497)] + q[500:]), uchi)
    case("done が 2 本 → 行 1", rw(lambda q: q + [q[-1]]), bad("done の行")); case("done の後に行 → 行 1", rw(lambda q: q + [dict(x=1)]), bad("終わりの行")); case("途中の読めない行 → 行 1", rw(lambda q: q[:500] + ['{"rec": {'] + q[500:]), bad("読めない行")); case("lines の行が無い → 行 1", rw(lambda q: q[:1] + q[2:]), bad("lines")); case("head が無い → 行 1", rw(lambda q: q[1:]), bad("head"))
    # 頭
    for w, h in (("格子 36", dict(N=36)), ("歩の数 720", dict(M=720)), ("1 区間 256 点", dict(ten=256)), ("粘性", dict(muL=1e-4)), ("表面張力", dict(SGM=.2)), ("密度の向き", dict(rL=.001, rH=1.0)), ("足し無し", dict(kn=False)), ("試しの数", dict(kazu=dict(file="x"))), ("表の SHA-256", dict(hyou="0" * 64)), ("名", dict(name=L)), ("位置", dict(center=[.51, .5])), ("停止の線の係数 CQ", dict(CQ=.1)), ("床の試し DEEP", dict(DEEP=1)), ("始めの曲線の SHA-256", dict(start_sha256="0" * 64))):
        case(f"頭の違い：{w} → 行 1", lambda s, h=h: dict(head=h), bad("head の"))
    case("頭の tau が NaN → 行 1", lambda s: dict(head=dict(tau=nan)), bad("head.tau")); case("頭の欄の欠け（muH が null）→ 行 1", lambda s: dict(head=dict(muH=None)), bad("欄の欠け"))
    for f in ("run980.py", "kotei980.json", "stop.py", "r3r_d.py"): case(f"頭の sha256 の {f} が違う → 行 1", lambda s, f=f: dict(head=dict(sha256={**Y.FILES, f: "0" * 64})), bad(f))
    case("頭の sha256 の theta.py が無い → 行 1", lambda s: dict(head=dict(sha256={a: b for a, b in Y.FILES.items() if a != "theta.py"})), bad("theta.py"))
    case("頭の sha256 に余りの名が 1 つ → 行 1", lambda s: dict(head=dict(sha256={**Y.FILES, "curve.py": "0" * 64})), bad("curve.py"))
    # 出口の記録・門の歩・状態のファイル
    dg = lambda **k: lambda s: dict(ato=lambda d: mk.deguchi(d, H, **k)); rm = lambda f: lambda s: dict(ato=lambda d: os.remove(f"{d}/{f}"))
    for w, e, n in (("log の SHA-256 が違う", dg(log_sha256="0" * 64), "log と違う"), ("gate の SHA-256 が違う", dg(gate_sha256="0" * 64), "gate と違う"), ("commit が違う", dg(commit="0" * 40), "commit"), ("commit が無い", dg(commit=None), "commit"), ("歩の数が違う", dg(steps=720), "歩の数"), ("deguchi.json が無い（機械の確かめに外れた走り）", rm("deguchi.json"), "FileNotFound"), ("gate.jsonl が無い", rm("gate.jsonl"), "FileNotFound"), ("状態 s_ が 1 つ無い", rm("s_1280.npz"), "s_1280"), ("状態 st_ が 1 つ無い", rm("st_001.npz"), "st_001")): case(f"{w} → 行 1", e, bad(n))

    bn = lambda **k: lambda s: dict(ato=lambda d: mk.bn(d, H, **k)); kaku = lambda t: lambda s: dict(ato=lambda d: open(d + "/bn.json", "w").write(t))
    for w, e in (("無い", rm("bn.json")), ("空", kaku("")), ("途中で切れている", kaku('{"name": "S0_h')), ("並び", kaku("[]")), ("名が違う", bn(name=L)), ("名が無い", bn(name=None)), ("B_N が無い", bn(B_N=None)), ("B_N が nan", bn(B_N="nan")), ("B_N が無限", bn(B_N="+inf")), ("B_N が数の NaN", bn(B_N=float("nan"))), ("B_N が数でない字", bn(B_N="x"))): case(f"bn.json：{w} → 行 1", e, bad("bn.json"))
    case("bn.json：B_N が 0 は読める（値は比べない）", bn(B_N="0.0"), uchi)
    case("head の行が 2 本（head の後で切れて続きから）→ 行 1", rw(lambda q: q[:1] + q), bad("head の行")); case("head と lines が 2 本ずつ → 行 1", rw(lambda q: q[:2] + q), bad("head の行")); case("2 本目の head が歩の途中に在る → 行 1", rw(lambda q: q[:500] + q[:1] + q[500:]), bad("head の行"))

    fuyasu = lambda a, b: lambda s: dict(ato=lambda d: os.link(f"{d}/{a}", f"{d}/{b}"))
    for a, b in (("s_1280.npz", "s_1281.npz"), ("st_1280.npz", "st_1281.npz"), ("st_001.npz", "st_000.npz")): case(f"歩の外の状態のファイル {b} が在る → 行 1", fuyasu(a, b), bad(b))

    def gate10(d):
        with open(d + "/gate.jsonl") as f: q = f.readlines()
        with open(d + "/gate.jsonl", "w") as f: f.writelines(q[:-1])
        mk.deguchi(d, H)
    case("gate.jsonl の終わりの歩が無い → 行 1", lambda s: dict(ato=gate10), bad("gate.jsonl"))

    def kowasu(d):
        f = d + "/s_700.npz"; b = open(f, "rb").read(); os.remove(f); open(f, "wb").write(b[:len(b) // 2])
    case("状態のファイルが途中で切れている → 行 1", lambda s: dict(ato=kowasu), bad("s_700"))
    for w, e, n in (("c1 の長さ", npz("s_700.npz", c1=mk.c0[:-1]), "c1"), ("cm が複素でない", npz("st_700.npz", cm=mk.c0.real), "cm"), ("cells が整数でない型", npz("s_700.npz", cells=np.zeros(2)), "cells"), ("cells が log と違う", npz("s_700.npz", cells=np.array([1, 0])), "合わない"), ("y1 が無い", npz("s_700.npz", y1=None), "s_700"), ("c1 が log の area と合わない", npz("s_700.npz", c1=mk.kei(3, 0., 1 + 1e-8)), "面積")): case(f"状態の {w} → 行 1", e, bad(n))
    c2 = mk.coef(.5 + .5j + R * np.exp(1j * (mk.t + .02 * np.sin(2 * mk.t + .7)))); case("始めの曲線が不等間隔の円（S2 の形。SHA-256 は合う）→ 行 1", lambda s: dict(c0=c2), bad("円と違う"))
    case("外力の仕事が 0 でない → 行 1", put(5, 1e-9, "work"), bad("外力")); case("sg が違う → 行 1", put(5, .2, "kn", "sg"), bad("sg"))
    case("cells がそろって替わる走りは読め、note に歩が出る", lambda s: dict(cells=600), lambda x: uchi(x) and "[600]" in x["note"])
    case("後の半分の速さが 1.1 倍を超える → note だけ", lambda s: dict(spd=[1e-12] * 641 + [1.2e-12] * 640), lambda x: uchi(x) and "後の半分で大きい" in x["note"])
    # 組の語
    g = lambda **k: dict(good, **k); f4, b1 = g(row=4, word="未達"), g(row=1, word="判定不能", status="INVALID"); w = lambda a, b: Y.sheet_word({L: a, H: b})
    check("組の語：未達が先、次に判定不能", w(b1, f4)["word"] == "未達" and w(b1, f4)["runs"] == [H] and w(b1, good)["word"] == "判定不能" and w(good, good)["word"] is None)
    # 効く事：線を 10 倍ゆるめた写しでは、上の「外」が「内」に替わる（試しが線を見分けている事）
    e5, e8 = Y.U_SEN, Y.SEN8["shape"]; Y.U_SEN, Y.SEN8["shape"] = 1e-10, 1e-4
    case("効く事：線 5 と形の線を 10 倍にした写しでは内になる", both(uo, lambda s: dict(curves=sh(2e-5))), uchi); Y.U_SEN, Y.SEN8["shape"] = e5, e8
    # 書いたファイルから、別の過程で（1 本が外、1 本が died）
    h2 = tmp + "/hon2"; mk.write(f"{h2}/{L}", L, {**mk.base(), **uo(mk.base())}, moto=f"{hon}/{L}"); mk.write(f"{h2}/{H}", H, {**mk.base(), "rows": lambda q: q[:500] + [dict(died=498, why="x")]}, moto=f"{hon}/{H}")
    p, q = run(h2); check("別の過程：1 本が未達、1 本が止まった → 組は未達。出力に版と許しの commit", q and q["sheets"]["S"]["word"] == "未達" and q["sheets"]["S"]["runs"] == [L] and q["runs"][H]["row"] == 1 and q["inputs"]["nagashita"] == Y.HAN and q["inputs"]["yurushi"] == {"980-S-dan3": "0" * 40}, p.stderr or q)
    return owari()


if __name__ == "__main__":
    if len(sys.argv) != 4: raise SystemExit("使い方：tameshi_s48_a.py <一時の場所> <kotei980.json> <表 980_LINES.md>")
    sys.exit(main(*sys.argv[1:]))
