"""yomi_s5_a.py を、作った入力と偽の門で確かめる。tameshi_s5_a.py <一時の場所（無いこと）> <kotei980.json> <表 980_LINES.md>
一時の場所に木を作り、台本の写し・段 4 の台本 a（元）と試しの写し・moto の写し・段 3 の台本 a の写し・偽の tools/ops/open_gate.py を置く。偽の門が使われる事を先に確かめ、外れたら何も試さない。実の走りは読まない。
作った走りの書き手と偽の門は、段 4 の試し（tameshi_s45_a.py）の Make と FAKE をそのまま使う。
「元と同じ」：元の yomi_s45_a.py を別に読み込んだ物（Y0）に同じ入力を読ませ、格子 48 の 6 本と 24→36・36→48 の 12 組の出力の全部（語・行・値・note）が等しい事を見る。語の場合の全部で見る。
語の場合は、B_N と曲線の量（線 8）だけを、試しの決めた値に差し替える（前の段の式。差し替えない読みは、格子 60 の 1 本で先に通す）。"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import importlib.util, json, math, shutil, subprocess, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); S45, S48 = os.path.join(HERE, "..", "980_s45_yomi_a"), os.path.join(HERE, "..", "980_s48_yomi_a")
HA, HB = "396af7cabaabbac9051c0e50024ddc693c3e0e0d", "1c440730b26c86713e4a556187ad7f733bd50f0a"
L60, H60, L48, S0L48, S0L24, S24, S36 = "S2_l_60_1", "S2_h_60_1", "S2_l_48_1", "S0_l_48_1", "S0_l_24_1", "S2_l_24_1", "S2_l_36_1"
P36, P48, P60 = "S2_l_1_24-36", "S2_l_1_36-48", "S2_l_1_48-60"
FU = "判定不能"


def load_mod(path, name):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def main(tmp, kotei, table):
    t0 = time.time(); os.makedirs(tmp); checks, ops = tmp + "/tree/design/checks", tmp + "/tree/tools/ops"; results = []
    os.makedirs(ops); os.makedirs(checks + "/980_s45_yomi_a"); nozoku = shutil.ignore_patterns("__pycache__"); shutil.copytree(HERE, checks + "/980_s5_yomi_a", ignore=nozoku)
    for f in ("yomi_s45_a.py", "tameshi_s45_a.py"): shutil.copy(os.path.join(S45, f), checks + "/980_s45_yomi_a/" + f)
    shutil.copytree(os.path.join(S48, "moto"), checks + "/980_s48_yomi_a/moto", ignore=nozoku); shutil.copy(os.path.join(S48, "yomi_s48_a.py"), checks + "/980_s48_yomi_a/yomi_s48_a.py")
    T45 = load_mod(checks + "/980_s45_yomi_a/tameshi_s45_a.py", "tameshi_s45_moto"); up, BN = T45.up, T45.BN
    T45.U0[60] = 2.4e-10          # 48 の 8e-10 から、傾き 5.4。100F は約 1.15e-10
    with open(ops + "/open_gate.py", "w") as f: f.write(T45.FAKE)

    def allow(*g):
        with open(ops + "/allow.txt", "w") as f: f.write(" ".join(g))

    def check(label, cond, info=""):
        results.append(bool(cond)); print(("OK " if cond else "NG ") + label + ("" if cond else " : " + str(info)[:900]), flush=True)

    def owari():
        print(f"{sum(results)}/{len(results)} 秒 {time.time() - t0:.0f}"); return 0 if all(results) else 1

    def kaku(f, q):
        with open(f, "w") as h: json.dump(q, h)

    outs = {i: f"{tmp}/OUT{i}" for i in (1, 2, 3, 4, 5)}; OUTS, tegaki = [outs[i] for i in (1, 2, 3, 4, 5)], tmp + "/mae_tegaki.json"

    def run():
        o = tmp + "/out.json"
        if os.path.exists(o): os.remove(o)
        p = subprocess.run([sys.executable, "-I", "-B", checks + "/980_s5_yomi_a/yomi_s5_a.py", *OUTS, HA, tegaki, kotei, table, o], capture_output=True, text=True)
        return p, os.path.exists(o)

    # --- 門 ---
    ALL = ("980-S-dan1", "980-S-dan2", "980-S-dan3", "980-S-dan4", "980-S-dan5")
    allow(); p, deta = run(); calls = ""
    if os.path.exists(ops + "/calls.txt"):
        with open(ops + "/calls.txt") as f: calls = f.read()
    check("偽の門が使われ、表の版と組の名が渡り、許しが無ければ出力が無い", p.returncode == 1 and not deta and "FAKE-GATE" in p.stderr and calls == "FAKE f3e581bf41e6be8f880993bbf08a49eeed3b9954 980-S-dan1\n", p.stderr)
    if not results[-1]: raise SystemExit("偽の門が使われていない：止める")
    for g in ALL:
        allow(*(h for h in ALL if h != g)); p, deta = run(); check(f"{g} の許しだけが無くても開かない", p.returncode == 1 and not deta and "FAKE-GATE: not permitted " + g in p.stderr, p.stderr)

    # --- 作った走り ---
    D = load_mod(checks + "/980_s5_yomi_a/yomi_s5_a.py", "yomi_s5_copy"); Y0 = load_mod(checks + "/980_s45_yomi_a/yomi_s45_a.py", "yomi_s45_moto")
    D.Y60.HAN = HA; mk, mk5 = T45.Make(D.Y, tmp), T45.Make(D.Y60, tmp); sub = lambda st, n: f"{outs[st]}/{D.Y.SUB[st]}/{n}"
    DAN = {n: 1 for n in D.Y.A1.NAMES["S"]}; DAN.update({n: 2 for n in D.Y.A2.NAMES["S"]}); DAN.update({n: 3 for n in D.Y.S48.NAMES}); DAN.update({n: 4 for n in D.Y.NAMES})
    for n, st in DAN.items(): mk.write(sub(st, n), n, st, mk.base(n), full=True)
    for n in D.NAMES5: b = D.basho(n); mk5.write(f"{outs[5]}/hon/{b}", b, 4, mk5.base(b))          # 4：状態まで書く形。版は Y60.HAN（段 5 の物）になる
    hj4 = lambda: kaku(outs[4] + "/hajime.json", dict(dan=4, commit=D.Y.HAN)); hj5 = lambda **k: kaku(outs[5] + "/hajime.json", dict(dict(dan=5, commit=HA), **k))
    dg = lambda i, **k: kaku(outs[i] + "/deguchi.json", dict(dict(commit=D.Y.NAGASHITA[i], hyou=D.Y.A2.HYOU_SHA), **k))
    hj4(); hj5(); [dg(i) for i in (1, 2, 3)]
    kara = lambda: dict(runs={n: [None, None] for n in D.Y.NAMES}, jisuu={k: [None, None] for k in D.KUMI4}, sheets={"S": {"word": None}})
    kaku(tegaki, kara())

    opened, watch = [], [False]

    def hook(ev, a):
        if watch[0] and ev == "open" and isinstance(a[0], (str, os.PathLike)) and os.fspath(a[0]).startswith(tmp + "/OUT"): opened.append(os.fspath(a[0]))
    sys.addaudithook(hook)

    def hon(han=HA, mae=tegaki, ko=kotei, tab=table):
        """同じ過程で台本の全部を流す：(止まった字, 出力)。開いた走りの場所は opened"""
        o = tmp + "/hon.json"; opened.clear(); toma = ""
        if os.path.exists(o): os.remove(o)
        watch[0] = True
        try: D.main(*OUTS, han, mae, ko, tab, o)
        except SystemExit as e: toma = str(e)
        finally: watch[0] = False
        if not os.path.exists(o): return toma, None
        with open(o) as f: return toma, json.load(f)

    def moto4(o):
        """元の段 4 の台本の全部を流す。出力の道 o は、段 4 の前の読みの語として渡せる"""
        if os.path.exists(o): os.remove(o)
        try: Y0.main(*OUTS[:4], kotei, table, o)
        except SystemExit as e: return str(e), None
        with open(o) as f: return "", json.load(f)

    aita = lambda i: [p for p in opened if p.startswith(outs[i] + "/")]
    aita_hon = lambda i: [p for p in opened if p.startswith(f"{outs[i]}/hon/")]
    allow(); toma, q = hon(); check("門が閉じている時、走りの場所を 1 つも開かない", "FAKE-GATE" in toma and q is None and not opened, (toma, opened[:5]))
    allow(*ALL)
    toma, q = hon(han="0" * 40); check("段 5 の版が 2 つのどちらでもない → 何も開かずに止まる", q is None and "どちらでもない" in toma and not opened, toma)
    toma, q = hon(han=D.Y.HAN); check("段 5 の版に段 4 の版を渡す → 止まる", q is None and "どちらでもない" in toma and not opened, toma)
    for name, src in (("hyou", table), ("kotei", kotei)):
        with open(src, "rb") as h, open(f"{tmp}/{name}_chigai", "wb") as g: g.write(h.read() + b"\n")
    toma, q = hon(tab=tmp + "/hyou_chigai"); check("表が 1 字違うと止まる", q is None and "固定の表" in toma and not opened, toma)
    toma, q = hon(ko=tmp + "/kotei_chigai"); check("数の紙が 1 字違うと止まる", q is None and "kotei980.json" in toma and not opened, toma)
    p, deta = run(); check("別の過程：作った bn.json は本物の B_N と違うので、段 1 の語が前の読みと違う → 止まる", p.returncode == 1 and not deta and "前の読みと違う" in p.stderr and S24 in p.stderr, p.stderr)

    # --- 格子 60 の定数と、差し替えない読みを 1 本 ---
    C = D.Y60.A2.consts(L60); M48 = D.Y60.A2.consts(L48)
    check("格子 60 の定数：500 歩、時刻 .25、刻みは時刻 1 の時と同じ、名は _500。格子 48 は替わらない", (C["N"], C["NC"], C["M"], C["T"], C["name"]) == (60, 40, 500, .25, L60 + "_500") and math.isclose(C["tau"] * 3600, 1.8, rel_tol=1e-12) and M48 == D.Y.A2.consts(L48) and (D.made(C), D.made(M48)) == (500, 320), C)
    check("頭の 17 ファイル：段 5 で替わるのは kotei980.py の 1 つだけ。段 4 の側は元のまま", set(D.Y60.FILES) == set(D.Y.FILES) and [n for n in D.Y.FILES if D.Y.FILES[n] != D.Y60.FILES[n]] == ["kotei980.py"] and D.Y.FILES == Y0.FILES, "")
    b60 = D.basho(L60); sp = mk5.base(b60); sp["bn"] = repr(D.Y60.A1.bn_value(mk5.tp(C)[1], C["gamma"])); d = f"{tmp}/real/{b60}"; mk5.write(d, b60, 4, sp)
    r = D.yomu_5(d, L60); check("差し替えない読み：格子 60 の走りが読める（線の内外は見ない）", r["status"] == "OK" and len(r["data"]["state"]) == 501, r["why"])
    if r["status"] == "OK": print("   記録だけ：", {k: r["data"]["curve"][k] for k in ("area", "shape", "p_RA", "p_R")}, "B_N", r["data"]["B_N"])
    shutil.rmtree(f"{tmp}/real")

    # --- B_N と曲線の量を差し替える ---
    cq4, cq5 = {}, {}; ZERO = dict(area=0.0, shape=0.0, p_RA=0.0, p_R=0.0)

    def sashikae(Y, cq):
        Y.A1.bn_value = lambda c, g: BN
        Y.curve_ayumi = lambda c1s, cms, scells, C: [dict(ZERO, **cq) for _ in c1s]
        Y.A1.curve_quantities = lambda d, C, areas: dict(dict(ZERO, moved=[]), **cq)
        Y.S48.A1.curve_quantities = Y.A1.curve_quantities
    sashikae(D.Y, cq4); sashikae(Y0, cq4); sashikae(D.Y60, cq5)

    rw = lambda x, n=L60: (x["runs"][n]["row"], x["runs"][n]["word"])
    pw = lambda x, n=P60: (x["jisuu"][n]["row"], x["jisuu"][n]["word"])
    W = lambda x: x["sheets"]["S"]["word"]
    memo = lambda x, n=L60: x["runs"][n]["note"]
    NASHI = (None, None)

    def onaji(x, x0):
        """段 4 までの部分の出力が、元の段 4 の台本の出力と同じ"""
        return (all(x["runs"][n] == x0["runs"][n] for n in Y0.NAMES) and all(x["jisuu"][k] == v for k, v in x0["jisuu"].items() if not k.endswith("48-60"))
                and all(x[k] == x0[k] for k in ("mae_no_dan", "p_toukatsu_e", "dan12_han")) and x["p_toukatsu_hoka"][:len(x0["p_toukatsu_hoka"])] == x0["p_toukatsu_hoka"])

    # --- 台本の全部を流す場合 ---
    MAE = tmp + "/mae4.json"; toma0, q0 = moto4(MAE); check("元の段 4 の台本が、作った入力で出力を出す", q0 is not None, toma0)
    if not results[-1]: owari(); raise SystemExit("元の段 4 の台本が止まった：ここで止める")
    toma, q = hon(mae=MAE)
    check("もと：段 4 の読みの出力をそのまま相手に渡せて、段 5 まで読める", q is not None, toma)
    if not results[-1]: owari(); raise SystemExit("もとの入力で外れ：ここで止める")
    check("もと：段 4 までの部分が元と同じ（全部を流す）", onaji(q, q0) and q["mae_no_go"] == q0["mae_no_go"] and len(q["dan4_no_go"]) == 19, "")
    check("もと：12 本は線が内、18 組は 1.8 以上、線 6 は true", len(q["runs"]) == 12 and len(q["jisuu"]) == 18 and all(x["status"] == "OK" and x["row"] is None and x["lines"]["7"]["pass"] and x["lines"]["8"]["pass"] for x in q["runs"].values()) and all(v["state"] == "1.8 以上" for v in q["jisuu"].values()) and q["line6"] == {"pass": True, "soto": []}, (q["runs"], q["jisuu"]))
    s = q["sheets"]["S"]; check("もと：S の紙は「条件付き」まで。証 6 と、G4・項目 16 の判定不能を書く", s["word"] == "条件付き" and "証 6" in s["note"] and "G4 と項目 16 は判定不能" in s["note"] and q["G4"] == FU and q["koumoku_16"] == FU and q["p_toukatsu_hoka"] == [] and q["p_toukatsu_e"] == [], s)
    v = q["jisuu"][P60]; check("床 F（60）：500 歩の和と、S0 の格子 48", math.isclose(v["F"], 500 * 3e-16 + 1e-12, rel_tol=1e-6) and v["S0"] == S0L48 and math.isclose(v["sum_e_n"], 500 * 3e-16, rel_tol=1e-6), v)
    check("段 5 の版と、段 4 の相手の SHA-256 が出力に入る", q["inputs"]["nagashita"]["5"] == HA and q["inputs"]["han5_GB"] == "GB 5" and q["inputs"]["dan4_no_mae_no_go_sha256"] == D.Y.sha_file(MAE), q["inputs"])
    if not all(results): owari(); raise SystemExit("もとの入力で外れ：ここで止める")
    toma, q = hon(); check("段 4 の相手を手で書いた語だけの json で渡す → 同じ", q is not None and W(q) == "条件付き", toma)

    # 段 4 の前の読みの語が無い・欠ける・違う
    toma, q = hon(mae=tmp + "/nai.json"); check("段 4 の相手のファイルが無い → 走りを 1 つも開かず、語を出さない", q is None and "段 4 の前の読みの語が無い" in toma and not opened, (toma, opened[:3]))
    for label, edit in (("6 本の 1 つが欠ける", lambda m: m["runs"].pop(L48)), ("12 組の 1 つが欠ける", lambda m: m["jisuu"].pop(P48)), ("紙の語が欠ける", lambda m: m["sheets"].pop("S")), ("行が無い", lambda m: m["runs"].update({L48: {"word": None}}))):
        m = kara(); edit(m); kaku(tmp + "/mae_x.json", m); toma, q = hon(mae=tmp + "/mae_x.json"); check(f"段 4 の相手：{label} → 止まる", q is None and "段 4 の前の読みの語が無い" in toma and not opened, toma)
    m = kara(); m["jisuu"][P48] = [6, "未達"]; kaku(tmp + "/mae_x.json", m); toma, q = hon(mae=tmp + "/mae_x.json")
    check("段 4 の語が前の読みと違う（全部を流す）→ 段 5 の置き場を開かず、語を出さない", q is None and "段 4 の語が前の読みと違う" in toma and P48 in toma and aita_hon(4) and not aita(5), (toma, aita(5)[:3]))
    go4 = {**{n: NASHI for n in [*D.Y.NAMES, *D.KUMI4]}, "S": NASHI}
    for label, k, v, tomaru in (("同じ", L48, NASHI, False), ("行だけ違う", L48, (1, None), True), ("走りの語が違う", L48, (4, "未達"), True), ("紙の語が違う", "S", (None, "未達"), True)):
        toma = ""
        try: D.terasu4(go4, dict(go4, **{k: v}))
        except SystemExit as e: toma = str(e)
        check(f"段 4 の照らし：{label} → {'止まる' if tomaru else '通る'}", bool(toma) == tomaru, toma)
    f = sub(3, S0L48) + "/deguchi.json"; os.rename(f, f + ".moto"); toma, q = hon(); os.rename(f + ".moto", f)
    check("段 3 の語が前の読みと違う → 段 4・5 の走りを開かず、語を出さない", q is None and "段 1〜3 の語が前の読みと違う" in toma and S0L48 in toma and not aita_hon(4) and not aita(5), (toma, aita(5)[:3]))

    # 段 5 の置き場の記録と版
    kai5 = lambda x: all(rw(x, n) == (1, FU) for n in D.NAMES5) and all(pw(x, k) == (1, FU) for k in D.KUMI5) and all(rw(x, n) == NASHI for n in D.Y.NAMES) and all(pw(x, k) == NASHI for k in D.KUMI4) and W(x) is None and x["line6"]["pass"] is None
    toma, q = hon(han=HB); check("置き場の版が、許しの行のもう 1 つの版と違う → 6 本を開かず行 1、出力は出す、P 統括への字", q is not None and kai5(q) and not aita_hon(5) and "読み直しの前に P 統括へ出す" in "".join(q["p_toukatsu_hoka"]) and "P 統括へ出す" in q["sheets"]["S"]["note"], (toma, q and q["p_toukatsu_hoka"], aita_hon(5)[:3]))
    hj5(commit=HB); toma, q = hon(han=HB); hj5()
    check("置き場の版は許しの行と同じで、6 本の版が違う → 6 本とも行 1、名を 6 つ出す", q is not None and kai5(q) and aita_hon(5) and len(q["p_toukatsu_hoka"]) == 6 and all(n in "".join(q["p_toukatsu_hoka"]) for n in D.NAMES5), (toma, q and q["p_toukatsu_hoka"]))
    D.Y60.HAN = HA; check("okiba5：同じなら空", D.okiba5(outs[5]) == "", D.okiba5(outs[5]))
    for label, edit, ji in (("段の番号が 4", lambda: hj5(dan=4), "段の番号"), ("版が段 4 の物", lambda: hj5(commit=D.Y.HAN), "版が"), ("読めない", lambda: os.remove(outs[5] + "/hajime.json"), "読めない"), ("並び", lambda: kaku(outs[5] + "/hajime.json", []), "形が違う")):
        edit(); w = D.okiba5(outs[5]); hj5(); check(f"okiba5：{label} → 違いの字", ji in w, w)

    def kaeru(st, n, edit):
        d = sub(st, n); shutil.rmtree(d); sp = mk.base(n); sp.update(edit(sp) or {}); mk.write(d, n, st, sp, full=True)

    def one(key, k, v): return lambda s: {key: [v if i == k else a for i, a in enumerate(s[key])]}
    def many(key, d): return lambda s: {key: [d.get(i, a) for i, a in enumerate(s[key])]}
    def zen(v): return lambda s: {"u": [v] * len(s["u"])}
    def mae_ato(a, b): return lambda s: {"u": [a if k <= 80 else b for k in range(len(s["u"]))]}          # 格子 24：時刻 .25 までと後
    def both(a, b): return lambda s: {**a(s), **b(s)}
    moto = lambda s: None
    theta = lambda s: dict(head=dict(sha256=dict(D.Y.FILES, **{"theta.py": "0" * 64}))); theta5 = lambda s: dict(head=dict(sha256=dict(D.Y60.FILES, **{"theta.py": "0" * 64})))

    # 段 4 までの部分が元と同じ（替えた入力で、両方の台本の全部を流す）
    MX = tmp + "/mae4_x.json"
    kaeru(4, L48, one("spd", 5, 1.0)); toma, q = hon(mae=MAE); check("段 4 の走りが前の読みの後に替わった → 照らしで止まる", q is None and "段 4 の語が前の読みと違う" in toma and L48 in toma and not aita(5), toma)
    toma0, q0 = moto4(MX); toma, q = hon(mae=MX); kaeru(4, L48, moto)
    check("元と同じ：格子 48 の 1 本が線 7 の外 → 紙は未達", q0 is not None and q is not None and onaji(q, q0) and rw(q, L48) == (4, "未達") and W(q0) == W(q) == "未達" and q["sheets"]["S"]["units"] == [L48] and q["sheets"]["S"]["rows"] == [4], (toma0, toma, q and q["sheets"]))
    kaeru(2, S36, zen(5e-11)); toma0, q0 = moto4(MX); toma, q = hon(mae=MX); kaeru(2, S36, moto)
    check("元と同じ：読み直した格子 36 が行 5 → 止めず、結果の投稿への行を出す。紙は、36→48 の傾きの未達", q0 is not None and q is not None and onaji(q, q0) and q["kekka_ni_utsusu"] == q0["kekka_ni_utsusu"] and len(q["kekka_ni_utsusu"]) == 1 and pw(q, P36) == (5, FU) and pw(q) == NASHI and W(q0) == W(q) == "未達" and q["sheets"]["S"]["units"] == [P48], (toma0, toma, q and q["sheets"]))
    dg(1, commit="0" * 40); toma0, q0 = moto4(MX); toma, q = hon(mae=MX); dg(1)
    check("元と同じ：段 1 の置き場の版が違う → 12 本と 18 組が行 1", q0 is not None and q is not None and onaji(q, q0) and all(v["row"] == 1 for v in [*q["runs"].values(), *q["jisuu"].values()]) and W(q) is None, (toma0, toma, q and q["sheets"]))
    kaeru(1, "S1_l_24_1", theta); toma0, q0 = moto4(MX); toma, q = hon(mae=MX); kaeru(1, "S1_l_24_1", moto)
    check("元と同じ：S1 の頭が違う → 名を出す。12 本と 18 組は読めても、紙の語は出ない", q0 is not None and q is not None and onaji(q, q0) and list(q["dan12_han"]) == ["S1_l_24_1"] and all(v["row"] is None for v in [*q["runs"].values(), *q["jisuu"].values()]) and W(q) is None and "P 統括へ出す物" in q["sheets"]["S"]["note"], (toma0, toma, q and q["sheets"]))

    # --- 語の場合（走りを 1〜2 本替える。段 4 までの部分は、どの場合でも元と比べる） ---
    D.Y60.HAN = HA; B4, B0, B5, GO = D.Y.load(outs), Y0.load(outs), D.load5(outs[5]), dict(D.Y.MAE_GO); ban = [0]
    J = D.judge5(GO, D.Y.judge(B4), B4, B5); check("関数を呼ぶ道でも、もとは「条件付き」", W(J) == "条件付き", J["sheets"])

    def case(label, edits, expect):
        ban[0] += 1; top_ = f"{tmp}/ba/{ban[0]:03d}"; r4, r0, r5 = dict(B4), dict(B0), dict(B5)
        for n, edit in edits.items():
            if n in D.NAMES5: b = D.basho(n); d = f"{top_}/{b}"; sp = mk5.base(b); sp.update(edit(sp) or {}); mk5.write(d, b, 4, sp); r5[n] = D.yomu_5(d, n)
            else: st, how = Y0.keys()[n]; d = f"{top_}/{n}"; sp = mk.base(n); sp.update(edit(sp) or {}); mk.write(d, n, st, sp); r4[n] = D.Y.load_one(d, n, how); r0[n] = Y0.load_one(d, n, how)
        x, x0 = D.judge5(GO, D.Y.judge(r4), r4, r5), Y0.judge(r0); json.dumps(x, allow_nan=False); shutil.rmtree(top_); same = onaji(x, x0)
        check(label, same and expect(x), dict(moto_to_onaji=same, run=x["runs"][L60], pairs={k: (v["row"], v["word"], v["state"]) for k, v in x["jisuu"].items() if k.startswith("S2_l_1")}, sheet=x["sheets"]["S"], hoka=x["p_toukatsu_hoka"]))

    jou = lambda x: rw(x) == NASHI and pw(x) == NASHI and W(x) == "条件付き"
    soto = lambda out: lambda x: rw(x) == (4, "未達") and [k for k, v in x["runs"][L60]["lines"].items() if v["pass"] is False] == out and W(x) == "未達" and L60 in x["sheets"]["S"]["units"]
    gyou1 = lambda x: rw(x) == (1, FU) and pw(x) == (1, FU) and rw(x, L48) == NASHI and pw(x, P48) == NASHI and rw(x, H60) == NASHI and W(x) is None and x["line6"]["pass"] is None
    # 線 7・8
    us = math.sqrt(.1 / .26) / 1000
    case("線 7：歩 500 の |u| が 1.02 B_N ちょうど → 走りは内（次数は行 6）", {L60: one("u", 500, 1.02 * BN)}, lambda x: rw(x) == NASHI and pw(x) == (6, "未達"))
    case("線 7：すぐ上 → 行 4 未達", {L60: one("u", 500, up(1.02 * BN))}, soto(["7"]))
    case("線 7：歩 500 の速さが U_sigma/1000 ちょうど → 内", {L60: one("spd", 500, us)}, jou)
    case("線 7：速さがすぐ上 → 行 4 未達。次数は動かない", {L60: one("spd", 500, up(us))}, lambda x: soto(["7"])(x) and pw(x) == NASHI)
    for key, lim in D.Y.SEN8.items():
        cq5[key] = lim; case(f"線 8：{key} がちょうど → 内", {L60: moto}, jou)
        cq5[key] = up(lim); case(f"線 8：{key} がすぐ上 → 行 4 未達", {L60: moto}, soto(["8"])); del cq5[key]
    # 線 6（48→60）
    for k in (126, 500):          # 126 は M/4 のすぐ後：格子 60 は 500 歩の全部が時刻 .25 まで
        case(f"線 6：格子 60 の歩 {k} の値で傾きが 1.8 より小 → 行 6 未達、紙も未達", {L60: one("u", k, 5.5e-10)}, lambda x: pw(x) == (6, "未達") and rw(x) == NASHI and W(x) == "未達" and x["line6"] == {"pass": False, "soto": [P60]} and x["sheets"]["S"]["rows"] == [6])
    case("線 6：格子 48 の歩 320 は粗の値に入る → 1.8 以上", {L60: one("u", 500, 5.5e-10), L48: one("u", 320, 8.5e-10)}, jou)
    case("線 6：格子 48 の歩 321 は入らない → 行 6", {L60: one("u", 500, 5.5e-10), L48: one("u", 321, 8.5e-10)}, lambda x: pw(x) == (6, "未達"))
    case("丸めに届いた：格子 60 の最大が 1e-11 → 通し、紙の note に組の名を書く", {L60: zen(1e-11)}, lambda x: jou(x) and x["jisuu"][P60]["state"] == "丸めに届いた" and P60 in x["sheets"]["S"]["note"])
    case("格子 60 が 1e-11 のすぐ上 → 100F より小さいので行 5。紙の語は出ない", {L60: zen(up(1e-11))}, lambda x: pw(x) == (5, FU) and rw(x) == NASHI and W(x) is None)
    case("S0 の 48 の歩 320 が 3e-13 → 48→60 だけ読めない（中が軽い滴の 3 位置）", {S0L48: one("u", 320, 3e-13)}, lambda x: all(pw(x, f"S2_l_{p}_48-60") == (5, FU) and pw(x, f"S2_l_{p}_36-48") == NASHI and pw(x, f"S2_h_{p}_48-60") == NASHI for p in "123") and W(x) is None)
    case("S0 の 48 の歩 321 は F に入らない", {S0L48: one("u", 321, 3e-13)}, jou)
    case("S0 の 24 の値は、48→60 の F に入らない", {S0L24: one("u", 80, 1e-11)}, lambda x: pw(x, P36) == (5, FU) and pw(x) == NASHI)
    # S0 の格子 48 が読めない（格子 24 へ落とさない）、ほかの入力の欠け
    died = lambda s: dict(rows=lambda q: q[:300] + [dict(died=298, why="x")]); nodone = lambda s: dict(rows=lambda q: q[:-1])
    case("S0 の 48 が終わっていない → 48→60 は行 1。格子 24 の S0 へ落とさない", {S0L48: nodone}, lambda x: pw(x) == (1, FU) and S0L48 in x["jisuu"][P60]["state"] and "F" not in x["jisuu"][P60] and pw(x, P48) == (1, FU) and rw(x) == NASHI and W(x) is None)
    case("格子 48 の相手が died → 48→60 は行 1、格子 60 の走りは読む", {L48: died}, lambda x: pw(x) == (1, FU) and rw(x) == NASHI and rw(x, L48) == (1, FU) and W(x) is None)
    case("格子 36 が died → 48→60 は読める。紙の語は出ない", {S36: died}, lambda x: pw(x) == NASHI and pw(x, P36) == (1, FU) and pw(x, P48) == (1, FU) and W(x) is None)
    case("格子 48 の 1 本が線 7 の外 → 48→60 は読め、紙は未達", {L48: one("spd", 1000, 1.0)}, lambda x: pw(x) == NASHI and rw(x, L48) == (4, "未達") and W(x) == "未達")
    # 行 2 と、格子 24 の時刻の幅
    case("格子 24 が 1e-11 → 格子 60 の走りと 48→60 も行 2", {S24: zen(1e-11)}, lambda x: rw(x) == (2, FU) and pw(x) == (2, FU) and rw(x, H60) == NASHI and x["p_toukatsu_e"] == [] and W(x) is None)
    case("格子 24 が 1e-11 のすぐ上 → 行 2 でない", {S24: zen(up(1e-11))}, lambda x: rw(x) == NASHI and pw(x) == NASHI)
    case("格子 24 が時刻 .25 まででだけ 1e-11 以下 → 格子 60 の 1 本と 48→60 が INVALID の行 1、P 統括へ", {S24: mae_ato(1e-11, 4e-8)}, lambda x: rw(x) == (1, FU) and x["runs"][L60]["status"] == "INVALID" and "P 統括" in memo(x) and pw(x) == (1, FU) and "P 統括" in x["jisuu"][P60]["state"] and rw(x, H60) == NASHI and x["p_toukatsu_e"] == [S24] and W(x) is None and S24 in x["sheets"]["S"]["note"])
    case("格子 24 が時刻 .25 より後だけ 1e-11 以下 → 当たらない", {S24: mae_ato(4e-8, 1e-11)}, jou)
    case("格子 24 が 1e-11 でも、格子 60 の線の外は行 4 が先", {S24: zen(1e-11), L60: one("spd", 5, 1.0)}, lambda x: soto(["7"])(x) and pw(x) == (2, FU))
    case("格子 24 の INVALID でも、格子 60 の線の外は行 4 が先で、P 統括への字も残る", {S24: mae_ato(1e-11, 4e-8), L60: one("spd", 5, 1.0)}, lambda x: soto(["7"])(x) and "P 統括" in memo(x) and pw(x) == (1, FU))
    case("格子 24 の頭が違う → 格子 60 の 1 本と 48→60 が行 1、名を出す", {S24: theta}, lambda x: rw(x) == (1, FU) and pw(x) == (1, FU) and S24 in x["dan12_han"] and W(x) is None)
    case("格子 24 の頭が違っても、格子 60 の線の外は行 4", {S24: theta, L60: one("spd", 5, 1.0)}, lambda x: soto(["7"])(x) and "P 統括" in memo(x))
    # 有限でない数

    def afure(k):
        def f(rows): rows[2 + k]["rec"]["kn"]["dual_s"] = 1e308          # rows[2 + k] が歩 k
        return lambda s: dict(rows=f)

    for k in (126, 500): case(f"歩 {k} の Σe_n があふれる → 走りも 48→60 も行 10、note に書く", {L60: afure(k)}, lambda x: rw(x) == (10, FU) and pw(x) == (10, FU) and "Σe_n" in memo(x) and W(x) is None)
    case("Σe_n があふれ、線 7 も外 → 行 4", {L60: both(one("spd", 5, 1.0), afure(500))}, lambda x: soto(["7"])(x) and "Σe_n" in memo(x))
    case("記録の NaN：有限の歩が線 7 の外 → 行 4、欄と歩を書く。48→60 は行 1", {L60: many("u", {5: math.nan, 400: 1.0})}, lambda x: soto(["7"])(x) and "u_rho（歩 5）" in memo(x) and pw(x) == (1, FU))
    case("記録の NaN：有限の歩が全部内 → 行 1", {L60: many("u", {5: math.nan})}, lambda x: gyou1(x) and "u_rho（歩 5）" in memo(x))
    case("頭の数の欄が NaN で線の外が見える → 行 1、P 統括へ出す", {L60: both(one("spd", 5, 1.0), lambda s: dict(head=dict(CQ=math.nan)))}, lambda x: gyou1(x) and any(L60 in l and "8232694164" in l for l in x["p_toukatsu_hoka"]))

    def t_nan(d):
        for file in ("s_000.npz", "st_400.npz"):
            p = f"{d}/{file}"
            with np.load(p) as z: q = {i: np.array(z[i]) for i in z.files}
            q["t"] = np.array(np.nan); os.remove(p); np.savez(p, **q)          # 型の写しへの堅い結びを外してから書く

    def bn2(d):
        with open(d + "/bn.json", "a") as f: f.write("\n")

    case("状態の t だけが NaN → 読み、note と名の並びに書く", {L60: lambda s: dict(ato=t_nan)}, lambda x: jou(x) and "状態の t" in memo(x) and D.basho(L60) + "/st_400.npz" in x["jotai_t_nashi"])
    # 読めない・違う（行 1）
    for label, ed in (("終わりの行が無い", nodone), ("died", died), ("頭の名に歩の数が無い", lambda s: dict(head=dict(name=L60))), ("頭の時刻が 1", lambda s: dict(head=dict(T=1.0))), ("頭の歩の数が 2000", lambda s: dict(head=dict(M=2000))),
                      ("頭の theta.py が違う", theta5), ("頭の kotei980.py が段 4 の版の物", lambda s: dict(head=dict(sha256=dict(D.Y.FILES)))), ("B_N が合わない", lambda s: dict(bn="2e-6")), ("bn.json が 2 行", lambda s: dict(ato=bn2)),
                      ("歩の外の状態のファイル", lambda s: dict(ato=lambda d: os.link(d + "/s_500.npz", d + "/s_501.npz"))), ("状態が 1 つ欠け", lambda s: dict(ato=lambda d: os.remove(d + "/st_400.npz")))):
        case(f"格子 60 の 1 本：{label} → 行 1", {L60: ed}, lambda x: gyou1(x) and x["p_toukatsu_hoka"] == [])
    case("格子 48 の 1 本の頭の kotei980.py が段 5 の版の物 → 行 1（段 4 の照らしは元のまま）", {L48: lambda s: dict(head=dict(sha256=dict(D.Y60.FILES)))}, lambda x: rw(x, L48) == (1, FU) and pw(x) == (1, FU) and W(x) is None)
    # 段 5 の版（1 本だけ違う）
    for label, h in (("もう 1 つの段 5 の版", HB), ("段 4 の版", D.Y.HAN)):
        case(f"1 本の版が{label} → その 1 本と 48→60 だけ行 1、P 統括へ出す", {L60: lambda s, h=h: dict(dg=dict(commit=h))}, lambda x: gyou1(x) and len(x["p_toukatsu_hoka"]) == 1 and L60 in x["p_toukatsu_hoka"][0] and HA[:8] in memo(x))
    case("版が違う 1 本は、線の外が見えても行 1（内外は書かない。値は出す）", {L60: both(one("spd", 5, 1.0), lambda s: dict(dg=dict(commit=HB)))}, lambda x: gyou1(x) and x["runs"][L60]["lines"]["7"]["pass"] is None and x["runs"][L60]["lines"]["7"]["worst"] > 0)
    D.Y60.HAN = HB; d = f"{tmp}/ba/hb/{b60}"; mk5.write(d, b60, 4, mk5.base(b60)); a = D.yomu_5(d, L60); D.Y60.HAN = HA; b = D.yomu_5(d, L60); shutil.rmtree(f"{tmp}/ba/hb")
    check("GB 7 の版を渡せばその走りが読め、GB 5 の版を渡せば行 1 の側", a["status"] == "OK" and "han5" not in a and b["status"] == "INVALID" and "han5" in b, (a["why"], b["why"]))

    # --- 紙の語の関数 ---
    sw = lambda go=GO, runs=J["runs"], pairs=J["jisuu"], dasu=False: D.sheet_word(go, runs, pairs, dasu); nuku = lambda q, n: {k: v for k, v in q.items() if k != n}; w = lambda row, word: dict(row=row, word=word, state="")
    check("紙の語：全部そろえば条件付き。達成済みとは書かない", sw()["word"] == "条件付き" and "達成" not in sw()["note"], sw())
    check("紙の語：段 1〜3 の語に判定不能が在れば出ない", sw(go=dict(GO, **{S36: (5, FU)}))["word"] is None, "")
    check("紙の語：単位が 1 つ足りなければ出ない", all(v["word"] is None and n in v["note"] for v, n in ((sw(go=nuku(GO, "S1_l_24_1")), "S1_l_24_1"), (sw(runs=nuku(J["runs"], L60)), L60), (sw(pairs=nuku(J["jisuu"], P60)), P60))), "")
    check("紙の語：P 統括へ出す物が在れば出ない", sw(dasu=True)["word"] is None, "")
    x = sw(runs=dict(J["runs"], **{L60: w(4, "未達")}), pairs=dict(J["jisuu"], **{P60: w(1, FU)}), dasu=True); check("紙の語：未達が先", x["word"] == "未達" and x["units"] == [L60] and x["hantei_funou"] == [P60], x)
    check("紙の語：どの語でも G4 と項目 16 は判定不能と書く", all("G4 と項目 16 は判定不能" in v["note"] for v in (x, sw(), sw(dasu=True))), "")
    return owari()


if __name__ == "__main__":
    if len(sys.argv) != 4: raise SystemExit("使い方：tameshi_s5_a.py <一時の場所> <kotei980.json> <表 980_LINES.md>")
    sys.exit(main(*sys.argv[1:]))
