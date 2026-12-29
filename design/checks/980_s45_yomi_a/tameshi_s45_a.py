"""yomi_s45_a.py を、作った入力と偽の門で確かめる。tameshi_s45_a.py <一時の場所（無いこと）> <kotei980.json> <表 980_LINES.md>
一時の場所に木を作り、台本の写し・moto の写し・偽の tools/ops/open_gate.py を置く。偽の門が使われる事を先に確かめ、外れたら何も試さない。実の走りは読まない。
門と置き場の記録は、台本を別の過程で流す。語の場合は、同じ過程で関数を呼ぶ。そこでは B_N と曲線の量（線 8）だけを、試しの決めた値に差し替える
（この 2 つの式は前の段の台本の物。差し替えない読みは、1 本で先に通す）。"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import hashlib, importlib.util, json, math, shutil, subprocess, time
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
BN = 1e-6
up, down = lambda v: math.nextafter(v, math.inf), lambda v: math.nextafter(v, 0.0)
U0 = {24: 4e-8, 36: 4e-9, 48: 8e-10}          # S2 の |u|_rho の作った値。傾きは 5.7 と 5.6
L1, S0L48, S0L24, S24, S36 = "S2_l_48_1", "S0_l_48_1", "S0_l_24_1", "S2_l_24_1", "S2_l_36_1"


def load_mod(path, name):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


class Make:
    def __init__(s, Y, tmp):
        s.Y, s.tmp = Y, tmp; F0 = [float(v) for v in Y.A1.basis()[0]]; s.tpl = {}
        for p in "123":
            C = Y.A2.consts(f"S2_l_48_{p}"); n = C["NC"]; G = np.zeros((n, n))
            for j in range(n):
                for a in range(6): G[j, (j + a - 2) % n] += F0[a]
            t = 2 * np.pi * np.arange(n) / n; z = complex(*C["ctr"]) + C["R"] * np.exp(1j * (t + .02 * np.sin(2 * t + .7)))
            c = np.linalg.solve(G, z.real) + 1j * np.linalg.solve(G, z.imag); d = f"{tmp}/tpl/{p}"; os.makedirs(d)
            np.savez(d + "/s.npz", c1=c, y1=np.zeros(4), cells=np.array((0, 0))); np.savez(d + "/st.npz", cm=c, ym=np.zeros(4))
            s.tpl[p] = (d, c, Y.A1.Curve(c).A)

    def base(s, name):
        C = s.Y.A2.consts(name); u = U0[C["N"]] if C["kind"] == "S2" else 1e-13
        return dict(u=[u] * (C["M"] + 1), spd=[1e-12] * (C["M"] + 1), head={}, rows=None, dg={}, bn=repr(BN), ato=None)

    def write(s, d, name, stage, sp):
        os.makedirs(d); C = s.Y.A2.consts(name); M = C["M"]; E, vis = 1e-30, 1e-33
        tpl, c, area = s.tpl[C["pos"]] if stage == 4 else (None, None, 0.2)
        head = dict(name=name, kind=C["kind"], drop=C["drop"], pos=C["pos"], kazu=None, hyou=s.Y.A2.HYOU_SHA, ten=C["ten"], kn=True, U=[0.0, 0.0], N=C["N"], Nc=C["NC"], M=M, rL=C["rL"], rH=C["rH"], muL=C["muL"], muH=C["muH"],
                    NTH=C["ten"] * C["NC"], SGM=C["gamma"], R=C["R"], center=C["ctr"], T=C["T"], tau=C["tau"], force=False, load=False, CQ=.01, DEEP=0,
                    start_sha256=hashlib.sha256(c.tobytes()).hexdigest() if c is not None else "0" * 64, sha256=dict(s.Y.FILES)); head.update(sp["head"])
        rec = lambda k: dict(k=k, u_rho=sp["u"][k], umax_L=sp["spd"][k] / 2, umax_H=sp["spd"][k], area=area, E=E)
        rows = [dict(head=head), dict(lines=dict(curve=1e-13)), dict(rec=rec(0))]
        for n in range(M):
            rows.append(dict(rec=dict(rec(n + 1), cells=[0, 0], E_step=dict(before=E, after=E, visc=vis), work=0.0, dsurf=0.0, stop=dict(theta=1e-18, map=1e-18),
                                      kn=dict(L0=1.6, L1=1.6, work_s=0.0, work_e=0.0, drop=0.0, mu=0.0, dA=0.0, dual_s=1e-16, dual_e=1e-16, n_pts=1000, n_curve=1600, sg=C["gamma"]))))
        rows.append(dict(done=True, E_next=[E, 0.0]))
        if sp["rows"]: rows = sp["rows"](rows) or rows
        with open(d + "/log", "w") as f: f.writelines(json.dumps(q) + "\n" for q in rows)
        if stage == 4:
            for k in range(M + 1):
                os.link(tpl + "/s.npz", f"{d}/s_{k:03d}.npz")
                if k: os.link(tpl + "/st.npz", f"{d}/st_{k:03d}.npz")
            with open(d + "/gate.jsonl", "w") as f: f.writelines('{"k": %d}\n' % k for k in [1, *range(10, M + 1, 10)])
            with open(d + "/bn.json", "w") as f: f.write(json.dumps(dict(name=name, B_N=sp["bn"])) + "\n")
        dg = dict(name=name, steps=M, log_sha256=s.Y.sha_file(d + "/log"), gate_sha256=s.Y.sha_file(d + "/gate.jsonl") if stage == 4 else "0" * 64, commit=s.Y.HAN if stage == 4 else s.Y.NAGASHITA[stage])
        dg.update(sp["dg"])
        with open(d + "/deguchi.json", "w") as f: json.dump(dg, f)
        if sp["ato"]: sp["ato"](d)


def main(tmp, kotei, table):
    t0 = time.time(); os.makedirs(tmp); tree = tmp + "/tree"; tool, ops = tree + "/design/checks/980_s45_yomi_a", tree + "/tools/ops"; results = []
    os.makedirs(ops); shutil.copytree(HERE, tool, ignore=shutil.ignore_patterns("__pycache__"))
    shutil.copytree(os.path.join(HERE, "..", "980_s48_yomi_a", "moto"), tree + "/design/checks/980_s48_yomi_a/moto", ignore=shutil.ignore_patterns("__pycache__"))
    with open(ops + "/open_gate.py", "w") as f: f.write(FAKE)

    def allow(*g):
        with open(ops + "/allow.txt", "w") as f: f.write(" ".join(g))

    def check(label, cond, info=""):
        results.append(bool(cond)); print(("OK " if cond else "NG ") + label + ("" if cond else " : " + str(info)[:700]), flush=True)

    def owari():
        print(f"{sum(results)}/{len(results)} 秒 {time.time() - t0:.0f}"); return 0 if all(results) else 1

    outs = {i: f"{tmp}/OUT{i}" for i in (1, 2, 3, 4)}

    def run(ko=kotei, tab=table):
        o = tmp + "/out.json"
        if os.path.exists(o): os.remove(o)
        p = subprocess.run([sys.executable, "-I", "-B", tool + "/yomi_s45_a.py", *[outs[i] for i in (1, 2, 3, 4)], ko, tab, o], capture_output=True, text=True)
        if not os.path.exists(o): return p, None
        with open(o) as f: return p, json.load(f)

    # --- 門 ---
    ALL = ("980-S-dan1", "980-S-dan2", "980-S-dan3", "980-S-dan4")
    allow(); p, q = run(); calls = open(ops + "/calls.txt").read() if os.path.exists(ops + "/calls.txt") else ""
    check("偽の門が使われ、表の版と組の名が渡り、許しが無ければ出力が無い", p.returncode == 1 and q is None and "FAKE-GATE" in p.stderr and calls == "FAKE f3e581bf41e6be8f880993bbf08a49eeed3b9954 980-S-dan1\n", p.stderr)
    if not results[-1]: raise SystemExit("偽の門が使われていない：止める")
    for i in range(4):
        allow(*(g for j, g in enumerate(ALL) if j != i)); p, q = run(); check(f"{ALL[i]} の許しだけが無くても開かない", p.returncode == 1 and q is None and ALL[i] in p.stderr, p.stderr)

    Y = load_mod(tool + "/yomi_s45_a.py", "yomi_s45_copy"); mk = Make(Y, tmp); sub = lambda st, n: f"{outs[st]}/{Y.SUB[st]}/{n}"
    for n, (st, how) in Y.keys().items(): mk.write(sub(st, n), n, st, mk.base(n))

    def kaku(f, q):
        with open(f, "w") as h: json.dump(q, h)
    hj = lambda **k: kaku(outs[4] + "/hajime.json", dict(dict(dan=4, commit=Y.HAN), **k))
    dg = lambda i, **k: kaku(outs[i] + "/deguchi.json", dict(dict(commit=Y.NAGASHITA[i], hyou=Y.A2.HYOU_SHA), **k))
    hj(); [dg(i) for i in (1, 2, 3)]

    # --- 門が閉じている時は走りの場所を開かない ---
    opened, watch = [], [False]

    def hook(ev, a):
        if watch[0] and ev == "open" and isinstance(a[0], (str, os.PathLike)) and os.fspath(a[0]).startswith(tmp + "/OUT"): opened.append(os.fspath(a[0]))
    sys.addaudithook(hook); allow(); watch[0] = True; toma = ""
    try: Y.main(*[outs[i] for i in (1, 2, 3, 4)], kotei, table, tmp + "/x.json")
    except SystemExit as e: toma = str(e)
    watch[0] = False; check("門が閉じている時、走りの場所を 1 つも開かない", "FAKE-GATE" in toma and not opened and not os.path.exists(tmp + "/x.json"), (toma, opened[:5]))

    # --- 紙と置き場の記録 ---
    allow(*ALL)
    for name, src in (("hyou", table), ("kotei", kotei)):
        with open(src, "rb") as h, open(f"{tmp}/{name}_chigai", "wb") as g: g.write(h.read() + b"\n")
    p, q = run(tab=tmp + "/hyou_chigai"); check("表が 1 字違うと止まる", p.returncode == 1 and q is None and "固定の表" in p.stderr, p.stderr)
    p, q = run(ko=tmp + "/kotei_chigai"); check("数の紙が 1 字違うと止まる", p.returncode == 1 and q is None and "kotei980.json" in p.stderr, p.stderr)
    for label, edit, back, word in (("段の番号が 5", lambda: hj(dan=5), hj, "段の番号"), ("段 4 の版が違う", lambda: hj(commit="0" * 40), hj, "版"),
                                    ("段 2 の版が違う", lambda: dg(2, commit="0" * 40), lambda: dg(2), "OUT2"), ("段 3 の表が違う", lambda: dg(3, hyou="0" * 64), lambda: dg(3), "OUT3")):
        edit(); p, q = run(); back(); check(f"置き場の記録：{label} → 走りを読まずに止まる", p.returncode == 1 and q is None and word in p.stderr, p.stderr)
    p, q = run()
    check("別の過程：出力が出る。作った bn.json は本物の B_N と違うので 6 本とも行 1", q and list(q["runs"]) == Y.NAMES and all((x["status"], x["row"]) == ("INVALID", 1) for x in q["runs"].values()) and q["sheets"]["S"]["word"] == "判定不能", p.stderr or q)

    # --- 差し替えない読みを 1 本 ---
    C = Y.A2.consts(L1); sp = mk.base(L1); sp["bn"] = repr(Y.A1.bn_value(mk.tpl["1"][1], C["gamma"])); mk.write(f"{tmp}/real/{L1}", L1, 4, sp)
    r = Y.read_48(f"{tmp}/real/{L1}", L1); check("差し替えない読み：走りが読める（線の内外は見ない）", r["status"] == "OK", r["why"])
    if r["status"] == "OK": print("   記録だけ：", {k: r["data"]["curve"][k] for k in ("area", "shape", "p_RA", "p_R")}, "B_N", r["data"]["B_N"])

    # --- 語の場合（B_N と曲線の量を差し替える） ---
    cq = {}
    Y.A1.bn_value = lambda c, g: BN
    Y.A1.curve_quantities = lambda d, C, areas: dict(dict(area=0.0, shape=0.0, p_RA=0.0, p_R=0.0, moved=[]), **cq)
    base = Y.load(outs); J = Y.judge(base); json.dumps(J, allow_nan=False)
    P36, P48, P60 = "S2_l_1_24-36", "S2_l_1_36-48", "S2_l_1_48-60"
    check("もと：6 本は線が内で語が無い", all(x["status"] == "OK" and x["row"] is None and x["word"] is None and x["lines"]["7"]["pass"] and x["lines"]["8"]["pass"] for x in J["runs"].values()), J["runs"])
    check("もと：24→36・36→48 の 12 組は 1.8 以上", all(q["state"] == "1.8 以上" and q["word"] is None for n, q in J["jisuu"].items() if not n.endswith("48-60")), J["jisuu"])
    check("もと：48→60 の 6 組は行 1、組の語は判定不能、線 6 は true にしない", J["sheets"]["S"]["word"] == "判定不能" and len(J["sheets"]["S"]["units"]) == 6 and all(n.endswith("48-60") for n in J["sheets"]["S"]["units"]) and J["line6"]["pass"] is None, J["sheets"])
    check("床 F の手の数（48 は S0 の 48、36 は S0 の 24）", math.isclose(J["jisuu"][P48]["F"], 320 * 3e-16 + 1e-12, rel_tol=1e-6) and math.isclose(J["jisuu"][P36]["F"], 180 * 3e-16 + 1e-12, rel_tol=1e-6) and J["jisuu"][P48]["S0"] == S0L48 and J["jisuu"][P36]["S0"] == S0L24, (J["jisuu"][P36], J["jisuu"][P48]))
    if not all(results): owari(); raise SystemExit("もとの入力で外れ：ここで止める")
    ban = [0]

    def case(label, name, edit, expect):
        ban[0] += 1; st, how = Y.keys()[name]; d = f"{tmp}/ba/{ban[0]:03d}/{name}"; sp = mk.base(name); sp.update(edit(sp) or {})
        mk.write(d, name, st, sp); x = Y.judge(dict(base, **{name: Y.load_one(d, name, how)})); json.dumps(x, allow_nan=False); shutil.rmtree(d)
        check(label, expect(x), dict(run=x["runs"].get(name), pairs={k: (v["row"], v["word"], v["state"]) for k, v in x["jisuu"].items() if k.startswith("S2_l_1")}, sheet=x["sheets"]["S"]))

    def one(key, k, v): return lambda s: {key: [v if i == k else a for i, a in enumerate(s[key])]}
    def zen(v): return lambda s: {"u": [v] * len(s["u"])}
    def both(a, b): return lambda s: {**a(s), **b(s)}
    W = lambda x: x["sheets"]["S"]["word"]
    pw = lambda x, n: (x["jisuu"][n]["row"], x["jisuu"][n]["word"])
    rw = lambda x, n=L1: (x["runs"][n]["row"], x["runs"][n]["word"])
    soto = lambda out: lambda x: rw(x) == (4, "未達") and [k for k, v in x["runs"][L1]["lines"].items() if v["pass"] is False] == out and W(x) == "未達"
    uchi = lambda x: rw(x) == (None, None) and W(x) == "判定不能"
    # 線 7・8（走り）
    case("線 7：歩 1000 の |u| が 1.02 B_N ちょうど → 内", L1, one("u", 1000, 1.02 * BN), uchi)
    case("線 7：すぐ上 → 未達。次数は時刻 .25 までなので動かない", L1, one("u", 1000, up(1.02 * BN)), lambda x: soto(["7"])(x) and pw(x, P48) == (None, None))
    us = math.sqrt(.1 / .26) / 1000
    case("線 7：速さが U_sigma/1000 ちょうど → 内", L1, one("spd", 5, us), uchi)
    case("線 7：速さがすぐ上 → 未達", L1, one("spd", 5, up(us)), soto(["7"]))
    for key, lim in Y.SEN8.items():
        cq[key] = lim; case(f"線 8：{key} がちょうど → 内", L1, lambda s: None, uchi)
        cq[key] = up(lim); case(f"線 8：{key} がすぐ上 → 未達", L1, lambda s: None, soto(["8"])); del cq[key]
    # 線 6（次数）
    case("線 6：歩 320 の細の値で 36→48 の傾きが 1.8 より小 → 行 6 未達、組も未達", L1, one("u", 320, 3e-9), lambda x: pw(x, P48) == (6, "未達") and pw(x, P36) == (None, None) and rw(x) == (None, None) and W(x) == "未達" and x["line6"] == {"pass": False, "soto": [P48]})
    case("線 6：歩 321 は読まない", L1, one("u", 321, 3e-9), lambda x: pw(x, P48) == (None, None) and W(x) == "判定不能")
    case("丸めに届いた：細の最大が 1e-11 → 通す", L1, zen(1e-11), lambda x: x["jisuu"][P48]["state"] == "丸めに届いた" and pw(x, P48) == (None, None))
    case("S0 の 48 の歩 320 が 1e-11 → 36→48 だけ読めない（中が軽い滴の 3 位置）", S0L48, one("u", 320, 1e-11), lambda x: all(pw(x, f"S2_l_{p}_36-48") == (5, "判定不能") and pw(x, f"S2_l_{p}_24-36") == (None, None) and pw(x, f"S2_h_{p}_36-48") == (None, None) for p in "123"))
    case("S0 の 48 の歩 321 は読まない", S0L48, one("u", 321, 1e-11), lambda x: pw(x, P48) == (None, None))
    case("S0 の 24 の歩 80 が 1e-11 → 24→36 だけ読めない", S0L24, one("u", 80, 1e-11), lambda x: pw(x, P36) == (5, "判定不能") and pw(x, P48) == (None, None))
    case("S0 の 24 の歩 81 は読まない", S0L24, one("u", 81, 1e-11), lambda x: pw(x, P36) == (None, None))
    # 行 2
    case("格子 24 が 1e-11 → 走りも 2 つの組も行 2", S24, zen(1e-11), lambda x: rw(x) == (2, "判定不能") and pw(x, P36) == (2, "判定不能") and pw(x, P48) == (2, "判定不能") and rw(x, "S2_h_48_1") == (None, None))
    case("格子 24 がすぐ上 → 行 2 でない", S24, zen(up(1e-11)), lambda x: rw(x) == (None, None) and x["jisuu"][P36]["row"] != 2)
    case("格子 24 が時刻 .25 まででは 1e-11 以下、後で超える → 組は未決、語は null", S24, lambda s: dict(u=[1e-11 if k <= 80 else 4e-8 for k in range(len(s["u"]))]), lambda x: pw(x, P36) == (None, "未決") and pw(x, P48) == (None, "未決") and W(x) is None)
    ban[0] += 1; d = f"{tmp}/ba/{ban[0]:03d}/{L1}"; mk.write(d, L1, 4, dict(mk.base(L1), spd=[1.0] * 1281)); ds = f"{tmp}/ba/{ban[0]:03d}/{S24}"; mk.write(ds, S24, 1, dict(mk.base(S24), u=[1e-11] * 321))
    x = Y.judge(dict(base, **{L1: Y.load_one(d, L1, "48"), S24: Y.load_one(ds, S24, False)})); shutil.rmtree(os.path.dirname(d))
    check("行 2 と行 4 の両方 → 走りは未決、ほかに未達が無ければ組の語は null", rw(x) == (None, "未決") and W(x) is None and x["sheets"]["S"]["miketsu"] == [L1], (x["runs"][L1], x["sheets"]))
    # 読めない入力（行 1）
    died = lambda q: q[:500] + [dict(died=498, why="x")]; nodone = lambda q: q[:-1]; two = lambda q: q[:1] + q
    r1 = lambda x: rw(x) == (1, "判定不能") and pw(x, P48) == (1, "判定不能") and pw(x, P36) == (None, None) and W(x) == "判定不能"
    for label, ed in (("終わりの行が無い", dict(rows=nodone)), ("died", dict(rows=died)), ("head が 2 本", dict(rows=two)), ("頭の sha256 に余りの名", dict(head=dict(sha256=dict(Y.FILES, **{"x.py": "0" * 64})))),
                      ("頭の sha256 の theta.py が違う", dict(head=dict(sha256=dict(Y.FILES, **{"theta.py": "0" * 64})))), ("出口の版が違う", dict(dg=dict(commit="0" * 40))), ("格子が違う", dict(head=dict(N=36))), ("B_N が合わない", dict(bn="2e-6")),
                      ("歩の外の状態のファイル", dict(ato=lambda d: os.link(d + "/s_1280.npz", d + "/s_1281.npz"))), ("状態が 1 つ欠け", dict(ato=lambda d: os.remove(d + "/st_700.npz")))):
        case(f"段 4 の 1 本：{label} → 行 1", L1, lambda s, ed=ed: ed, r1)
    nai = lambda x: pw(x, P36) == (1, "判定不能") and pw(x, P48) == (1, "判定不能") and rw(x) == (None, None)
    case("段 2 の 36 が died → 2 つの組が行 1", S36, lambda s: dict(rows=died), nai)

    def nokesu(rows): del rows[10]["rec"]["kn"]["dual_s"]
    case("段 2 の 36 の dual_s が欠け → 2 つの組が行 1", S36, lambda s: dict(rows=nokesu), nai)
    case("段 3 の S0 が終わっていない → 36→48 だけ行 1", S0L48, lambda s: dict(rows=nodone), lambda x: pw(x, P48) == (1, "判定不能") and pw(x, P36) == (None, None))
    case("格子 24 の相手が終わっていない → 組は行 1、走りは行 2 を見ていないと書く", S24, lambda s: dict(rows=nodone), lambda x: pw(x, P36) == (1, "判定不能") and pw(x, P48) == (1, "判定不能") and "行 2 は見ていない" in x["runs"][L1]["note"])

    # --- 語の関数の境 ---
    F = 1e-12; b = 100 * F; st = lambda *a: Y.pair_word(*a)["state"]; a18 = 4e-9 * (4 / 3) ** 1.8
    check("100F ちょうどは読む、すぐ下は読めない", st(1e-6, b, 36, 48, 1, 1, F) == "1.8 以上" and st(1e-6, down(b), 36, 48, 1, 1, F) == "読めない")
    check("傾き 1.8 の両側（1e-6 の割合）", st(a18 * (1 + 1e-6), 4e-9, 36, 48, 1, 1, F) == "1.8 以上" and st(a18 * (1 - 1e-6), 4e-9, 36, 48, 1, 1, F) == "1.8 より小さい")
    check("1e-11 ちょうどは丸め、すぐ上は F で読む", st(1.0, 1e-11, 36, 48, 1, 1, F) == "丸めに届いた" and st(1.0, up(1e-11), 36, 48, 1, 1, F) == "読めない")
    check("粗が 0 で細が大きい → 1.8 より小さい", st(0.0, 1e-8, 36, 48, 1, 1, F) == "1.8 より小さい")
    check("F が無限 → 行 10", Y.pair_word(1e-6, 1e-8, 36, 48, 1, 1, math.inf)["row"] == 10)
    ok, ng = dict(**{"pass": True}), dict(**{"pass": False}); r = lambda *a: Y.run_word(*a)[:2]
    check("走りの語の上からの順", r(ok, ok, False, []) == (None, None) and r(ng, ok, False, []) == (4, "未達") and r(ok, ok, True, []) == (2, "判定不能") and r(ok, ng, True, []) == (None, "未決") and r(ok, ok, False, ["x"]) == (10, "判定不能") and r(ng, ok, False, ["x"]) == (4, "未達") and r(ng, ok, None, []) == (4, "未達"))
    w = lambda word, row: dict(word=word, row=row)
    check("組の語：未達が先、次に未決で null、次に判定不能", Y.sheet_word({"a": w("未達", 4)}, {"b": w("未決", None)})["word"] == "未達" and Y.sheet_word({"a": w("未決", None)}, {"b": w("判定不能", 1)})["word"] is None and Y.sheet_word({"a": w(None, None)}, {"b": w("判定不能", 1)})["word"] == "判定不能")
    return owari()


if __name__ == "__main__":
    if len(sys.argv) != 4: raise SystemExit("使い方：tameshi_s45_a.py <一時の場所> <kotei980.json> <表 980_LINES.md>")
    sys.exit(main(*sys.argv[1:]))
