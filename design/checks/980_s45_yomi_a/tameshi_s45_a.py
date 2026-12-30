"""yomi_s45_a.py を、作った入力と偽の門で確かめる。tameshi_s45_a.py <一時の場所（無いこと）> <kotei980.json> <表 980_LINES.md>
一時の場所に木を作り、台本の写し・moto の写し・段 3 の台本 a の写し・偽の tools/ops/open_gate.py を置く。偽の門が使われる事を先に確かめ、外れたら何も試さない。実の走りは読まない。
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
        s.Y, s.tmp = Y, tmp; s.F0 = [float(v) for v in Y.A1.basis()[0]]; s.tpl = {}

    def tp(s, C):
        """状態の型（場所、始めの曲線、面積）。S0 は等間隔の角度、ほかは不等間隔"""
        key = (C["kind"] == "S0", C["N"], C["pos"])
        if key not in s.tpl:
            n = C["NC"]; G = np.zeros((n, n))
            for j in range(n):
                for a in range(6): G[j, (j + a - 2) % n] += s.F0[a]
            t = 2 * np.pi * np.arange(n) / n
            if not key[0]: t = t + .02 * np.sin(2 * t + .7)
            z = complex(*C["ctr"]) + C["R"] * np.exp(1j * t)
            c = np.linalg.solve(G, z.real) + 1j * np.linalg.solve(G, z.imag); d = f"{s.tmp}/tpl/{int(key[0])}_{key[1]}_{key[2]}"; os.makedirs(d)
            np.savez(d + "/s.npz", c1=c, y1=np.zeros(4), cells=np.array((0, 0))); np.savez(d + "/st.npz", cm=c, ym=np.zeros(4))
            s.tpl[key] = (d, c, s.Y.A1.Curve(c).A)
        return s.tpl[key]

    def base(s, name):
        C = s.Y.A2.consts(name); u = U0[C["N"]] if C["kind"] == "S2" else 1e-13
        return dict(u=[u] * (C["M"] + 1), spd=[1e-12] * (C["M"] + 1), head={}, rows=None, dg={}, bn=repr(BN), ato=None)

    def write(s, d, name, stage, sp, full=None):
        """full：状態・gate.jsonl・bn.json も書く（書かなければ段 4 だけ）"""
        os.makedirs(d); C = s.Y.A2.consts(name); M = C["M"]; E, vis = 1e-30, 1e-33
        full = stage == 4 if full is None else full
        tpl, c, area = s.tp(C) if full else (None, None, 0.2)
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
        if full:
            for k in range(M + 1):
                os.link(tpl + "/s.npz", f"{d}/s_{k:03d}.npz")
                if k: os.link(tpl + "/st.npz", f"{d}/st_{k:03d}.npz")
            with open(d + "/gate.jsonl", "w") as f: f.writelines('{"k": %d}\n' % k for k in [1, *range(10, M + 1, 10)])
            with open(d + "/bn.json", "w") as f: f.write(json.dumps(dict(name=name, B_N=sp["bn"])) + "\n")
        dg = dict(name=name, steps=M, log_sha256=s.Y.sha_file(d + "/log"), gate_sha256=s.Y.sha_file(d + "/gate.jsonl") if full else "0" * 64, commit=s.Y.HAN if stage == 4 else s.Y.NAGASHITA[stage])
        dg.update(sp["dg"])
        with open(d + "/deguchi.json", "w") as f: json.dump(dg, f)
        if sp["ato"]: sp["ato"](d)


def main(tmp, kotei, table):
    t0 = time.time(); os.makedirs(tmp); tree = tmp + "/tree"; tool, ops = tree + "/design/checks/980_s45_yomi_a", tree + "/tools/ops"; results = []
    os.makedirs(ops); shutil.copytree(HERE, tool, ignore=shutil.ignore_patterns("__pycache__"))
    shutil.copytree(os.path.join(HERE, "..", "980_s48_yomi_a", "moto"), tree + "/design/checks/980_s48_yomi_a/moto", ignore=shutil.ignore_patterns("__pycache__"))
    shutil.copy(os.path.join(HERE, "..", "980_s48_yomi_a", "yomi_s48_a.py"), tree + "/design/checks/980_s48_yomi_a/yomi_s48_a.py")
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
    DAN = {n: 1 for n in Y.A1.NAMES["S"]}          # 段 1〜3 の語を出し直すので、S1 と S3 も要る。状態まで書く
    DAN.update({n: 2 for n in Y.A2.NAMES["S"]}); DAN.update({n: 3 for n in Y.S48.NAMES}); DAN.update({n: 4 for n in Y.NAMES})
    for n, st in DAN.items(): mk.write(sub(st, n), n, st, mk.base(n), full=True)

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
    for label, edit, back, word in (("段 3 の版が違う", lambda: dg(3, commit="0" * 40), lambda: dg(3), "OUT3"), ("段 3 の表が違う", lambda: dg(3, hyou="0" * 64), lambda: dg(3), "OUT3"),
                                    ("段 2 の表が違う", lambda: dg(2, hyou="0" * 64), lambda: dg(2), "OUT2")):
        edit(); p, q = run(); back(); check(f"置き場の記録：{label} → 走りを読まずに止まる", p.returncode == 1 and q is None and word in p.stderr, p.stderr)
    p, q = run()
    check("別の過程：作った bn.json は本物の B_N と違うので、段 1 の語が前の読みと違う → 段 4 の語を出さずに止まる", p.returncode == 1 and q is None and "前の読みと違う" in p.stderr and "S2_l_24_1" in p.stderr, p.stderr or q)

    # --- 差し替えない読みを 1 本 ---
    C = Y.A2.consts(L1); sp = mk.base(L1); sp["bn"] = repr(Y.A1.bn_value(mk.tp(C)[1], C["gamma"])); mk.write(f"{tmp}/real/{L1}", L1, 4, sp)
    r = Y.read_48(f"{tmp}/real/{L1}", L1); check("差し替えない読み：走りが読める（線の内外は見ない）", r["status"] == "OK", r["why"])
    if r["status"] == "OK": print("   記録だけ：", {k: r["data"]["curve"][k] for k in ("area", "shape", "p_RA", "p_R")}, "B_N", r["data"]["B_N"])

    # --- NaN の時に使う歩ごとの線 8 の量（差し替える前に、本物を見る） ---
    d = f"{tmp}/real/{L1}"; c1s, scells, _ = Y.A2.read_states(d, C, Y.A2.Fields()); cms = [Y.A2.load_state(f"{d}/st_{k:03d}.npz")["cm"] for k in range(1, C["M"] + 1)]
    Y.A1.N = C["N"]; mo = Y.A1.curve_quantities(d, C, [mk.tp(C)[2]] * (C["M"] + 1)); ay = Y.curve_ayumi(c1s, cms, scells, C)
    aym = {k: max(q[k] for q in ay if k in q) for k in Y.SEN8}
    check("curve_ayumi：全部有限なら、歩の最大が moto の curve_quantities と同じ", all(math.isclose(aym[k], mo[k], rel_tol=1e-12, abs_tol=1e-15) for k in Y.SEN8), (aym, mo))
    c = mk.tp(C)[1]; kake = c.copy(); kake[0] = np.nan; zero = [[0, 0]] * 4
    a3 = Y.curve_ayumi([c, c, kake, c], [c, c, c], zero, dict(C, M=3)); a1 = Y.curve_ayumi([c, c], [kake], zero[:2], dict(C, M=1))
    katachi, zenbu = {"shape", "area"}, set(Y.SEN8)
    check("curve_ayumi：有限でない状態を使う量だけを入れない", [set(q) for q in a3] == [katachi, zenbu, set(), katachi] and [set(q) for q in a1] == [katachi, katachi], (a3, a1))

    # --- 語の場合（B_N と曲線の量を差し替える） ---
    cq = {}
    Y.A1.bn_value = lambda c, g: BN
    Y.curve_ayumi = lambda c1s, cms, scells, C: [dict(dict(area=0.0, shape=0.0, p_RA=0.0, p_R=0.0), **cq) for _ in c1s]
    Y.A1.curve_quantities = lambda d, C, areas: dict(dict(area=0.0, shape=0.0, p_RA=0.0, p_R=0.0, moved=[]), **cq)
    Y.S48.A1.curve_quantities = Y.A1.curve_quantities          # 段 3 の台本は、moto を別に読んでいる
    with open(kotei, encoding="utf-8") as h: ko = json.load(h)

    # --- 段 1〜3 の語の照らし（決め 6） ---
    go = Y.mae_go(outs, ko)
    check("決め 6：出し直した 20 本の語が前の読みと同じ", go == Y.MAE_GO, {n: v for n, v in go.items() if v != (None, None)})

    def hon(o):
        """同じ過程で台本の全部を流す：(止まった字, 出力)"""
        if os.path.exists(o): os.remove(o)
        try: Y.main(*[outs[i] for i in (1, 2, 3, 4)], kotei, table, o)
        except SystemExit as e: return str(e), None
        with open(o) as f: return "", json.load(f)

    toma, q = hon(tmp + "/y.json")
    check("決め 6・5：同じなら出力が出る。組の語は null、48→60 の組が無いと書く", q is not None and len(q["mae_no_go"]) == 20 and q["sheets"]["S"]["word"] is None and "語はまだ出ない。48→60 の組が無い" in q["sheets"]["S"]["note"] and q["p_toukatsu_e"] == [], (toma, q and q["sheets"]))
    for st, n in ((1, "S1_l_24_1"), (2, "S3_h_36_1"), (3, "S0_l_48_1")):
        f = sub(st, n) + "/deguchi.json"; os.rename(f, f + ".moto"); opened.clear(); watch[0] = True
        toma, q = hon(tmp + "/z.json"); watch[0] = False; os.rename(f + ".moto", f)
        hiraita = [p for p in opened if p.startswith(f"{outs[4]}/{Y.SUB[4]}/")]
        check(f"決め 6：段 {st} の {n} の語が違う → 段 4 の走りを開かず、語を出さない", q is None and "前の読みと違う" in toma and n in toma and not hiraita, (toma, hiraita[:3]))
    for label, ed in (("1 本の語が違う", dict(Y.MAE_GO, **{S36: (6, "未達")})), ("1 本が無い", {n: v for n, v in Y.MAE_GO.items() if n != S36})):
        toma = ""
        try: Y.terasu(ed)
        except SystemExit as e: toma = str(e)
        check(f"決め 6：{label} → 止まる", S36 in toma and "前の読みと違う" in toma, toma)

    base = Y.load(outs); J = Y.judge(base); json.dumps(J, allow_nan=False)
    P36, P48, P60 = "S2_l_1_24-36", "S2_l_1_36-48", "S2_l_1_48-60"
    check("もと：6 本は線が内で語が無い", all(x["status"] == "OK" and x["row"] is None and x["word"] is None and x["lines"]["7"]["pass"] and x["lines"]["8"]["pass"] and "有限でない" not in x["note"] for x in J["runs"].values()), J["runs"])
    check("もと：24→36・36→48 の 12 組は 1.8 以上", all(q["state"] == "1.8 以上" and q["word"] is None for n, q in J["jisuu"].items() if not n.endswith("48-60")), J["jisuu"])
    check("もと：48→60 の 6 組は行 1、組の語は出ない、線 6 は true にしない", J["sheets"]["S"]["word"] is None and J["sheets"]["S"]["units"] == [] and len(J["sheets"]["S"]["hantei_funou"]) == 6 and all(n.endswith("48-60") for n in J["sheets"]["S"]["hantei_funou"]) and "語はまだ出ない。48→60 の組が無い" in J["sheets"]["S"]["note"] and J["p_toukatsu_e"] == [] and J["line6"]["pass"] is None, J["sheets"])
    check("床 F の手の数（48 は S0 の 48、36 は S0 の 24）", math.isclose(J["jisuu"][P48]["F"], 320 * 3e-16 + 1e-12, rel_tol=1e-6) and math.isclose(J["jisuu"][P36]["F"], 180 * 3e-16 + 1e-12, rel_tol=1e-6) and J["jisuu"][P48]["S0"] == S0L48 and J["jisuu"][P36]["S0"] == S0L24, (J["jisuu"][P36], J["jisuu"][P48]))
    if not all(results): owari(); raise SystemExit("もとの入力で外れ：ここで止める")

    # --- 8232694164：台本の全部を流す場合（走りの置き場を替えて、戻す） ---
    theta = lambda s: dict(head=dict(sha256=dict(Y.FILES, **{"theta.py": "0" * 64})))
    rows48 = lambda q, n: q["runs"][n]["row"]

    def kaeru(st, n, edit):
        d = sub(st, n); shutil.rmtree(d); sp = mk.base(n); sp.update(edit(sp) or {}); mk.write(d, n, st, sp, full=True)

    toma, q = hon(tmp + "/m.json")
    check("もと（全部）：P 統括へ出す行、結果の投稿への行、段 1・2 の違い、t の名は、どれも空", q is not None and q["p_toukatsu_hoka"] == [] and q["kekka_ni_utsusu"] == [] and q["dan12_han"] == {} and q["jotai_t_nashi"] == [], (toma, q and q["p_toukatsu_hoka"]))
    kaeru(2, S36, lambda s: {"u": [5e-11] * len(s["u"])}); toma, q = hon(tmp + "/a.json"); kaeru(2, S36, lambda s: None)
    check("1：読み直した格子 36 が行 5 → 止めない。組は行 5、名と 8162338497 の字を出力の行に出す", q is not None and q["mae_no_go"][S36] == [5, "判定不能"] and q["jisuu"]["S2_l_1_24-36"]["row"] == 5 and len(q["kekka_ni_utsusu"]) == 1 and all(w in q["kekka_ni_utsusu"][0] for w in (S36, "行 5", "8162338497")), (toma, q and q["kekka_ni_utsusu"]))
    for label, st, n in (("S1", 1, "S1_l_24_1"), ("S3", 2, "S3_h_36_1")):
        kaeru(st, n, theta); toma, q = hon(tmp + f"/b{st}.json"); kaeru(st, n, lambda s: None)
        check(f"5：単位が使わない {label} の頭が違う → 止めず、名を出す", q is not None and list(q["dan12_han"]) == [n] and n in "".join(q["p_toukatsu_hoka"]) and rows48(q, L1) is None, (toma, q and q["p_toukatsu_hoka"]))
    dg(1, commit="0" * 40); toma, q = hon(tmp + "/c.json"); dg(1)
    check("5：段 1 の置き場の版が違う → 止めず、段 1 を使う 6 本と 12 組が行 1、名を出す", q is not None and all(rows48(q, n) == 1 for n in Y.NAMES) and all(v["row"] == 1 for v in q["jisuu"].values()) and len(q["dan12_han"]) == 10, (toma, q and q["dan12_han"]))
    dg(2, commit="0" * 40); toma, q = hon(tmp + "/d.json"); dg(2)
    check("5：段 2 の置き場の版が違う → 36 を使う 12 組だけが行 1", q is not None and all(rows48(q, n) is None for n in Y.NAMES) and all(v["row"] == 1 for k, v in q["jisuu"].items() if not k.endswith("48-60")) and len(q["dan12_han"]) == 8, (toma, q and q["dan12_han"]))
    for label, edit in (("版が違う", lambda: hj(commit="0" * 40)), ("段の番号が 5", lambda: hj(dan=5)), ("読めない", lambda: os.remove(outs[4] + "/hajime.json"))):
        edit(); opened.clear(); watch[0] = True; toma, q = hon(tmp + "/e.json"); watch[0] = False; hj()
        hiraita = [p for p in opened if p.startswith(f"{outs[4]}/{Y.SUB[4]}/")]
        check(f"6：段 4 の hajime.json が{label} → 6 本を開かず行 1、出力は出す、P 統括への字", q is not None and not hiraita and all(rows48(q, n) == 1 for n in Y.NAMES) and all((v["row"] == 1) == (not k.endswith("24-36")) for k, v in q["jisuu"].items()) and "読み直しの前に P 統括へ出す" in "".join(q["p_toukatsu_hoka"]) and "読み直しの前に P 統括へ出す" in q["sheets"]["S"]["note"], (toma, q and q["p_toukatsu_hoka"], hiraita[:3]))
    f36 = sub(2, S36) + "/st_001.npz"
    with np.load(f36) as z: q36 = {i: np.array(z[i]) for i in z.files}
    q36["t"] = np.array(np.nan); os.remove(f36); np.savez(f36, **q36); toma, q = hon(tmp + "/f.json"); kaeru(2, S36, lambda s: None)
    check("3：格子 36 の状態の t だけが NaN → 語は前の読みと同じで、名を出す", q is not None and q["jotai_t_nashi"] == [S36 + "/st_001.npz"] and q["jisuu"]["S2_l_1_24-36"]["row"] is None, (toma, q and q["jotai_t_nashi"]))
    for label, ed, tomaru in (("格子 36 の行 5 は通す", {S36: (5, "判定不能")}, False), ("格子 24 の行 5 は止める", {S24: (5, "判定不能")}, True)):
        toma = ""
        try: Y.terasu(dict(Y.MAE_GO, **ed))
        except SystemExit as e: toma = str(e)
        check(f"1：照らし：{label}", bool(toma) == tomaru, toma)
    ban = [0]

    def case(label, name, edit, expect):
        ban[0] += 1; st, how = Y.keys()[name]; d = f"{tmp}/ba/{ban[0]:03d}/{name}"; sp = mk.base(name); sp.update(edit(sp) or {})
        mk.write(d, name, st, sp); x = Y.judge(dict(base, **{name: Y.load_one(d, name, how)})); json.dumps(x, allow_nan=False); shutil.rmtree(d)
        check(label, expect(x), dict(run=x["runs"].get(name), pairs={k: (v["row"], v["word"], v["state"]) for k, v in x["jisuu"].items() if k.startswith("S2_l_1")}, sheet=x["sheets"]["S"]))

    def two(label, e1, e24, expect):
        """段 4 の 1 本（L1）と、同じ滴・位置の格子 24（S24）の両方を替える"""
        ban[0] += 1; top_ = f"{tmp}/ba/{ban[0]:03d}"; d, ds = f"{top_}/{L1}", f"{top_}/{S24}"; a, b = mk.base(L1), mk.base(S24); a.update(e1(a) or {}); b.update(e24(b) or {})
        mk.write(d, L1, 4, a); mk.write(ds, S24, 1, b); x = Y.judge(dict(base, **{L1: Y.load_one(d, L1, "48"), S24: Y.load_one(ds, S24, False)})); json.dumps(x, allow_nan=False); shutil.rmtree(top_)
        check(label, expect(x), dict(run=x["runs"][L1], pairs={k: (v["row"], v["word"], v["state"]) for k, v in x["jisuu"].items() if k.startswith("S2_l_1")}, sheet=x["sheets"]["S"]))

    def one(key, k, v): return lambda s: {key: [v if i == k else a for i, a in enumerate(s[key])]}
    def zen(v): return lambda s: {"u": [v] * len(s["u"])}
    def mae_ato(a, b): return lambda s: {"u": [a if k <= 80 else b for k in range(len(s["u"]))]}          # 格子 24：時刻 .25 までと後
    def both(a, b): return lambda s: {**a(s), **b(s)}
    W = lambda x: x["sheets"]["S"]["word"]
    pw = lambda x, n: (x["jisuu"][n]["row"], x["jisuu"][n]["word"])
    rw = lambda x, n=L1: (x["runs"][n]["row"], x["runs"][n]["word"])
    soto = lambda out: lambda x: rw(x) == (4, "未達") and [k for k, v in x["runs"][L1]["lines"].items() if v["pass"] is False] == out and W(x) == "未達"
    uchi = lambda x: rw(x) == (None, None) and W(x) is None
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
    case("線 6：歩 321 は読まない", L1, one("u", 321, 3e-9), lambda x: pw(x, P48) == (None, None) and W(x) is None)
    case("丸めに届いた：細の最大が 1e-11 → 通す", L1, zen(1e-11), lambda x: x["jisuu"][P48]["state"] == "丸めに届いた" and pw(x, P48) == (None, None))
    case("S0 の 48 の歩 320 が 1e-11 → 36→48 だけ読めない（中が軽い滴の 3 位置）", S0L48, one("u", 320, 1e-11), lambda x: all(pw(x, f"S2_l_{p}_36-48") == (5, "判定不能") and pw(x, f"S2_l_{p}_24-36") == (None, None) and pw(x, f"S2_h_{p}_36-48") == (None, None) for p in "123"))
    case("S0 の 48 の歩 321 は読まない", S0L48, one("u", 321, 1e-11), lambda x: pw(x, P48) == (None, None))
    case("S0 の 24 の歩 80 が 1e-11 → 24→36 だけ読めない", S0L24, one("u", 80, 1e-11), lambda x: pw(x, P36) == (5, "判定不能") and pw(x, P48) == (None, None))
    case("S0 の 24 の歩 81 は読まない", S0L24, one("u", 81, 1e-11), lambda x: pw(x, P36) == (None, None))
    # 行 2（決め 3）
    case("格子 24 が 1e-11 → 走りも 2 つの組も行 2。P 統括へは出さない", S24, zen(1e-11), lambda x: rw(x) == (2, "判定不能") and pw(x, P36) == (2, "判定不能") and pw(x, P48) == (2, "判定不能") and rw(x, "S2_h_48_1") == (None, None) and x["p_toukatsu_e"] == [] and W(x) is None)
    case("格子 24 がすぐ上 → 行 2 でない", S24, zen(up(1e-11)), lambda x: rw(x) == (None, None) and x["jisuu"][P36]["row"] != 2 and x["p_toukatsu_e"] == [])
    case("決め 3：格子 24 が時刻 .25 まででだけ 1e-11 以下 → INVALID（走りも 2 つの組も行 1）、P 統括へ", S24, mae_ato(1e-11, 4e-8), lambda x: rw(x) == (1, "判定不能") and x["runs"][L1]["status"] == "INVALID" and "P 統括" in x["runs"][L1]["note"] and pw(x, P36) == (1, "判定不能") and pw(x, P48) == (1, "判定不能") and "P 統括" in x["jisuu"][P48]["state"] and x["p_toukatsu_e"] == [S24] and "P 統括" in x["sheets"]["S"]["note"] and W(x) is None)
    case("決め 3：時刻 .25 より後だけが 1e-11 以下 → 全部の歩の最大は超えるので当たらない", S24, mae_ato(4e-8, 1e-11), lambda x: rw(x) == (None, None) and pw(x, P36) == (None, None) and pw(x, P48) == (None, None) and x["p_toukatsu_e"] == [])
    # 決め 1
    two("決め 1：線 7 の外と、格子 24 が 1e-11 → 走りは行 4 未達、組は行 2", one("spd", 5, 1.0), zen(1e-11), lambda x: rw(x) == (4, "未達") and pw(x, P48) == (2, "判定不能") and W(x) == "未達")
    two("決め 1・3：線 7 の外と、格子 24 の INVALID → 走りは行 4 で、P 統括への字も残る", one("spd", 5, 1.0), mae_ato(1e-11, 4e-8), lambda x: rw(x) == (4, "未達") and "P 統括" in x["runs"][L1]["note"] and pw(x, P48) == (1, "判定不能") and W(x) == "未達")

    # 決め 2（Σe_n を倍精度であふれさせる。記録の値はどれも有限）
    def afure(rows): rows[10]["rec"]["kn"]["dual_s"] = 1e308

    case("決め 2：Σe_n が有限でなく、線は内 → 行 10、note に書く", L1, lambda s: dict(rows=afure), lambda x: rw(x) == (10, "判定不能") and "Σe_n" in x["runs"][L1]["note"] and pw(x, P48) == (10, "判定不能") and W(x) is None)
    case("決め 2：Σe_n が有限でなく、線 7 も外 → 行 4、note に書く", L1, both(one("u", 1000, up(1.02 * BN)), lambda s: dict(rows=afure)), lambda x: soto(["7"])(x) and "Σe_n" in x["runs"][L1]["note"])
    # 読めない入力（行 1）
    died = lambda q: q[:500] + [dict(died=498, why="x")]; nodone = lambda q: q[:-1]; two_head = lambda q: q[:1] + q
    r1 = lambda x: rw(x) == (1, "判定不能") and pw(x, P48) == (1, "判定不能") and pw(x, P36) == (None, None) and W(x) is None
    for label, ed in (("終わりの行が無い", dict(rows=nodone)), ("died", dict(rows=died)), ("head が 2 本", dict(rows=two_head)), ("頭の sha256 に余りの名", dict(head=dict(sha256=dict(Y.FILES, **{"x.py": "0" * 64})))),
                      ("頭の sha256 の theta.py が違う", dict(head=dict(sha256=dict(Y.FILES, **{"theta.py": "0" * 64})))), ("出口の版が違う", dict(dg=dict(commit="0" * 40))), ("格子が違う", dict(head=dict(N=36))), ("B_N が合わない", dict(bn="2e-6")),
                      ("歩の外の状態のファイル", dict(ato=lambda d: os.link(d + "/s_1280.npz", d + "/s_1281.npz"))), ("状態が 1 つ欠け", dict(ato=lambda d: os.remove(d + "/st_700.npz")))):
        case(f"段 4 の 1 本：{label} → 行 1", L1, lambda s, ed=ed: ed, r1)
    nai = lambda x: pw(x, P36) == (1, "判定不能") and pw(x, P48) == (1, "判定不能") and rw(x) == (None, None)
    case("段 2 の 36 が died → 2 つの組が行 1", S36, lambda s: dict(rows=died), nai)

    def nokesu(rows): del rows[10]["rec"]["kn"]["dual_s"]
    case("段 2 の 36 の dual_s が欠け → 2 つの組が行 1", S36, lambda s: dict(rows=nokesu), nai)
    case("決め 4：段 3 の S0（48）が終わっていない → 36→48 だけ行 1。格子 24 の S0 へ落とさない", S0L48, lambda s: dict(rows=nodone), lambda x: pw(x, P48) == (1, "判定不能") and S0L48 in x["jisuu"][P48]["state"] and "F" not in x["jisuu"][P48] and pw(x, P36) == (None, None))
    case("格子 24 の相手が終わっていない → 組は行 1、走りは行 2 を見ていないと書く", S24, lambda s: dict(rows=nodone), lambda x: pw(x, P36) == (1, "判定不能") and pw(x, P48) == (1, "判定不能") and "行 2 は見ていない" in x["runs"][L1]["note"])


    # 8219544969 の 1：段 4 の走りの記録・状態の NaN
    def many(key, d): return lambda s: {key: [d.get(i, a) for i, a in enumerate(s[key])]}

    def gyou(*fs):
        def f(rows):
            for g in fs: g(rows)
        return lambda s: dict(rows=f)

    def kowasu(file, key):
        def f(d):
            p = f"{d}/{file}"
            with np.load(p) as z: q = {i: np.array(z[i]) for i in z.files}
            q[key][0] = np.nan; os.remove(p); np.savez(p, **q)          # 型の写しへの堅い結びを外してから書く
        return lambda s: dict(ato=f)

    memo = lambda x: x["runs"][L1]["note"]
    u_nan = many("u", {5: math.nan}); u_soto = many("u", {5: math.nan, 1000: 1.0}); spd_soto = one("spd", 5, 1.0)
    gyou1 = lambda x: r1(x) and x["runs"][L1]["status"] == "INVALID"
    case("記録の NaN：有限の歩が線 7 の外 → 行 4、NaN の欄と歩を note に書く。組は行 1", L1, u_soto, lambda x: soto(["7"])(x) and "u_rho（歩 5）" in memo(x) and pw(x, P48) == (1, "判定不能"))
    case("記録の NaN：有限の歩が全部内 → 行 1 のまま", L1, u_nan, lambda x: gyou1(x) and "u_rho（歩 5）" in memo(x))

    def nan_umax(rows): rows[7]["rec"]["umax_L"] = math.nan          # rows[2 + k] が歩 k

    case("記録の NaN：同じ歩の umax_L が NaN、umax_H が外 → 行 4", L1, both(spd_soto, gyou(nan_umax)), lambda x: soto(["7"])(x) and "umax_L（歩 5）" in memo(x))
    cq["p_R"] = up(Y.SEN8["p_R"]); case("記録の NaN：有限の歩が線 8 の外 → 行 4", L1, u_nan, soto(["8"])); del cq["p_R"]
    case("状態の NaN：線 7 の外 → 行 4、note に書く", L1, both(spd_soto, kowasu("st_700.npz", "cm")), lambda x: soto(["7"])(x) and "状態 st の cm（歩 700）" in memo(x))
    case("状態の NaN：全部内 → 行 1", L1, kowasu("st_700.npz", "cm"), lambda x: gyou1(x) and "状態 st の cm（歩 700）" in memo(x))

    def nan_kake(rows): del rows[10]["rec"]["kn"]["dual_s"]
    def done2(rows): rows.append(dict(done=True, E_next=[1e-30, 0.0]))

    for label, ed in (("欄の欠け", gyou(nan_kake)), ("done が 2 本（形の異常）", gyou(done2)), ("頭の sha256 が違う", lambda s: dict(head=dict(sha256=dict(Y.FILES, **{"theta.py": "0" * 64})))),
                      ("頭の値が違う", lambda s: dict(head=dict(N=36))), ("出口の版が違う", lambda s: dict(dg=dict(commit="0" * 40))), ("B_N が合わない", lambda s: dict(bn="2e-6")),
                      ("状態が 1 つ欠け", lambda s: dict(ato=lambda d: os.remove(d + "/st_700.npz")))):
        case(f"NaN と線の外が在っても、{label} → 行 1", L1, both(u_soto, ed), gyou1)

    def nan_dual(rows): rows[10]["rec"]["kn"]["dual_s"] = math.nan

    case("記録の NaN（Σe_n に入る欄）：線は内 → 行 10 でなく行 1", L1, gyou(nan_dual), lambda x: gyou1(x) and "kn.dual_s（歩 8）" in memo(x))
    case("記録の NaN（Σe_n に入る欄）：線の外 → 行 4", L1, both(one("u", 1000, up(1.02 * BN)), gyou(nan_dual)), lambda x: soto(["7"])(x) and "kn.dual_s（歩 8）" in memo(x))

    def nan_tsukawanai(rows): rows[7]["rec"]["e_H"] = math.nan

    case("使わない欄の NaN は見ない", L1, gyou(nan_tsukawanai), lambda x: uchi(x) and "NaN" not in memo(x))
    case("始めの曲線の NaN：B_N が出ないので |u|_rho の線は当てない → 行 1", L1, both(one("u", 1000, 1.0), kowasu("s_000.npz", "c1")), gyou1)
    case("始めの曲線の NaN：速さが外 → 行 4", L1, both(spd_soto, kowasu("s_000.npz", "c1")), soto(["7"]))
    two("記録の NaN・線の外・格子 24 の INVALID → 行 4 で、P 統括への字も残る", u_soto, mae_ato(1e-11, 4e-8), lambda x: rw(x) == (4, "未達") and "P 統括" in memo(x) and "u_rho（歩 5）" in memo(x) and x["p_toukatsu_e"] == [S24])

    # --- 8232694164：走りを 1・2 本替える場合 ---
    theta_ = theta(None)
    worst = lambda x, k="7": x["runs"][L1]["lines"][k]["worst"]

    def afure_at(k):
        def f(rows): rows[2 + k]["rec"]["kn"]["dual_s"] = 1e308
        return lambda s: dict(rows=f)

    case("0：歩 320（時刻 .25）の Σe_n があふれる → 行 10", L1, afure_at(320), lambda x: rw(x) == (10, "判定不能") and pw(x, P48) == (10, "判定不能"))
    case("0：歩 321 からの値は和に入れない → 行 10 でない", L1, afure_at(321), lambda x: uchi(x) and "有限でない" not in memo(x) and pw(x, P48) == (None, None))

    def nan_cells(rows): rows[7]["rec"]["cells"] = [math.nan, 0]

    for label, ed in (("頭の数の欄", lambda s: dict(head=dict(CQ=math.nan))), ("log の cells", gyou(nan_cells))):
        case(f"2：{label}が NaN で線の外が見える → 行 1、P 統括へ出す字と値", L1, both(spd_soto, ed), lambda x: gyou1(x) and "P 統括へ出す" in memo(x) and worst(x) > 0 and any(L1 in l for l in x["p_toukatsu_hoka"]))
        case(f"2：{label}が NaN で線は内 → 行 1、P 統括へは出さない", L1, ed, lambda x: gyou1(x) and "P 統括" not in memo(x) and worst(x) < 0 and x["p_toukatsu_hoka"] == [])

    def t_ni(v, mae=None):
        def f(d):
            if mae: mae(d)
            for file in ("s_000.npz", "st_700.npz"):
                p = f"{d}/{file}"
                with np.load(p) as z: q = {i: np.array(z[i]) for i in z.files}
                q["t"] = np.array(v); os.remove(p); np.savez(p, **q)
        return lambda s: dict(ato=f)

    case("3：状態の t だけが NaN → 止めずに読み、note に書く", L1, t_ni(math.nan), lambda x: uchi(x) and "状態の t" in memo(x) and "st_700.npz" in memo(x))
    case("3：t が有限なら note に書かない", L1, t_ni(1.0), lambda x: uchi(x) and "状態の t" not in memo(x))
    case("3：t が NaN で線の外 → 行 4", L1, both(spd_soto, t_ni(math.nan)), lambda x: soto(["7"])(x) and "状態の t" in memo(x))
    case("3：t と cm が NaN → t だけではないので行 1", L1, t_ni(math.nan, kowasu("st_700.npz", "cm")(None)["ato"]), lambda x: gyou1(x) and "状態 st の cm（歩 700）" in memo(x))

    def bn2(d):
        with open(d + "/bn.json", "a") as f: f.write("\n")

    case("4：bn.json が 2 行 → 行 1", L1, lambda s: dict(ato=bn2), r1)
    case("4：bn.json が 2 行で、NaN と線の外 → 行 1", L1, both(u_soto, lambda s: dict(ato=bn2)), gyou1)

    nai_han = lambda x: nai(x) and S36 in x["dan12_han"]
    case("5：段 2 の 36 の頭が違う → 2 つの組が行 1、名を出す", S36, theta, nai_han)
    case("5：段 2 の 36 の走りの版が違う → 2 つの組が行 1、名を出す", S36, lambda s: dict(dg=dict(commit="0" * 40)), nai_han)

    def nuku(d):
        with open(d + "/deguchi.json") as f: q = json.load(f)
        del q["commit"]
        with open(d + "/deguchi.json", "w") as f: json.dump(q, f)

    case("5：走りの deguchi.json に版の欄が無いだけなら、違いに数えない", S36, lambda s: dict(ato=nuku), lambda x: pw(x, P36) == (None, None) and x["dan12_han"] == {})
    for label, ed in (("頭", theta), ("版", lambda s: dict(dg=dict(commit="0" * 40)))):
        two(f"5：格子 24 の{label}が違う → 走りと 2 つの組が行 1", lambda s: None, ed, lambda x: rw(x) == (1, "判定不能") and x["runs"][L1]["status"] == "INVALID" and "P 統括" in memo(x) and pw(x, P36) == (1, "判定不能") and pw(x, P48) == (1, "判定不能") and S24 in x["dan12_han"])
    two("5：格子 24 の頭が違っても、走りの線の外は行 4", spd_soto, theta, lambda x: rw(x) == (4, "未達") and "P 統括" in memo(x))
    two("5：格子 24 の頭が違っても、NaN の走りの線の外は行 4", u_soto, theta, lambda x: rw(x) == (4, "未達") and "P 統括" in memo(x))

    case("7：頭が違う行 1 でも、線の値は出す（内外は書かない）", L1, lambda s: theta_, lambda x: r1(x) and worst(x) < 0 and worst(x, "8") < 0 and x["runs"][L1]["lines"]["7"]["pass"] is None)
    case("7：died の行 1 は、値が無いので null", L1, lambda s: dict(rows=died), lambda x: r1(x) and worst(x) is None and worst(x, "8") is None)

    # --- 語の関数の境 ---
    F = 1e-12; b = 100 * F; st = lambda *a: Y.pair_word(*a)["state"]; a18 = 4e-9 * (4 / 3) ** 1.8
    check("100F ちょうどは読む、すぐ下は読めない", st(1e-6, b, 36, 48, 1, 1, F) == "1.8 以上" and st(1e-6, down(b), 36, 48, 1, 1, F) == "読めない")
    check("傾き 1.8 の両側（1e-6 の割合）", st(a18 * (1 + 1e-6), 4e-9, 36, 48, 1, 1, F) == "1.8 以上" and st(a18 * (1 - 1e-6), 4e-9, 36, 48, 1, 1, F) == "1.8 より小さい")
    check("1e-11 ちょうどは丸め、すぐ上は F で読む", st(1.0, 1e-11, 36, 48, 1, 1, F) == "丸めに届いた" and st(1.0, up(1e-11), 36, 48, 1, 1, F) == "読めない")
    check("粗が 0 で細が大きい → 1.8 より小さい", st(0.0, 1e-8, 36, 48, 1, 1, F) == "1.8 より小さい")
    check("F が無限 → 行 10", Y.pair_word(1e-6, 1e-8, 36, 48, 1, 1, math.inf)["row"] == 10)
    pr = lambda zm, zz: Y.pair_word(1e-6, 1e-8, 36, 48, zm, zz, F)["row"]
    check("格子 24 の 2 つの最大の境：両方 1e-11 は行 2、時刻 .25 までだけは行 1、すぐ上は当たらない", pr(1e-11, 1e-11) == 2 and pr(1e-11, up(1e-11)) == 1 and pr(up(1e-11), up(1e-11)) is None)
    ok, ng = dict(**{"pass": True}), dict(**{"pass": False}); r = lambda *a: Y.run_word(*a)[:2]
    check("走りの語の順：線の外が先", r(ng, ok, False, []) == (4, "未達") and r(ok, ng, True, []) == (4, "未達") and r(ng, ok, False, ["x"]) == (4, "未達") and r(ng, ok, None, []) == (4, "未達") and r(ng, ok, False, [], S24) == (4, "未達"))
    check("走りの語：線が内の時", r(ok, ok, False, []) == (None, None) and r(ok, ok, True, []) == (2, "判定不能") and r(ok, ok, False, ["x"]) == (10, "判定不能") and r(ok, ok, False, [], S24) == (1, "判定不能"))
    check("有限でない数は、どの行でも note に書く", all("Σe_n" in Y.run_word(*a, ["Σe_n"])[2] for a in ((ng, ok, False), (ok, ok, True), (ok, ok, False))))
    w = lambda word, row: dict(word=word, row=row)
    s1 = Y.sheet_word({"a": w("未達", 4)}, {"b": w("判定不能", 1)}); s2 = Y.sheet_word({"a": w(None, None)}, {"b": w("判定不能", 1)}); s3 = Y.sheet_word({"a": w(None, None)}, {"b": w(None, None)})
    check("決め 5：未達が在る時だけ未達、ほかは語が出ない", s1["word"] == "未達" and s2["word"] is None and s3["word"] is None and all("語はまだ出ない。48→60 の組が無い" in s["note"] for s in (s2, s3)), (s1, s2, s3))
    return owari()


if __name__ == "__main__":
    if len(sys.argv) != 4: raise SystemExit("使い方：tameshi_s45_a.py <一時の場所> <kotei980.json> <表 980_LINES.md>")
    sys.exit(main(*sys.argv[1:]))
