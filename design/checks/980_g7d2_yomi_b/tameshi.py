"""作った入力と偽の門だけの試し。本物の走り・本物の門は読まない。python tameshi.py 空の置き場"""
import builtins, json, math, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.abspath(HERE + "/../../.."))
import tools.ops.open_gate as OG
import yomi, dkyoku, tsukuru

# 本物の門は、呼ばれたら落ちる物に替える。台本の門は引数の偽物だけ
REAL = []


def real_gate(*a, **k):
    REAL.append(a)
    raise AssertionError("本物の門が呼ばれた")


OG.require_open = real_gate
GATE = []


def fake(ver, kumi):
    GATE.append((ver, kumi))
    return "nise"


NO, BAD = [0], []


def row(name, ok, more=""):
    NO[0] += 1
    print("ok " if ok else "BAD", NO[0], name, "" if ok else more, flush=True)
    ok or BAD.append(name)


def main(out):
    out = os.path.abspath(out)
    assert not os.path.exists(out) or not os.listdir(out), "空の置き場が要る"
    t0 = time.time()
    dk = dkyoku.Dkyoku(yomi.REPO)

    # 1. 門
    opened = []
    real_open, real_load = builtins.open, np.load

    def spy_open(f, *a, **k):
        opened.append(str(f))
        return real_open(f, *a, **k)

    def spy_load(f, *a, **k):
        opened.append(str(f))
        return real_load(f, *a, **k)

    def refuse(ver, kumi):
        raise OG.NotOpen("nise: 許しが無い")

    def refuse2(ver, kumi):
        if kumi.endswith("dan2"):
            raise OG.NotOpen("nise: 段 2 の許しが無い")

    m = tsukuru.Maker(out, "nise_", dk)
    for name in yomi.DAN[1] + yomi.DAN[2]:
        m.run(f"{out}/_moto/nise_{name}", name, {})
    m.case("mon", {})
    for label, gate, dan in (("許しが無い", refuse, 1), ("段 2 の許しだけ無い", refuse2, 2)):
        opened.clear()
        builtins.open, np.load = spy_open, spy_load
        try:
            yomi.yomu(out + "/mon", dan, gate, "nise_", dk)
            stopped = False
        except SystemExit:
            stopped = True
        finally:
            builtins.open, np.load = real_open, real_load
        row(f"偽の門：{label} → 走りの file を 1 つも開かない", stopped and not [f for f in opened if "/mon/" in f], opened[:3])
    opened.clear()
    builtins.open, np.load = spy_open, spy_load
    r = yomi.yomu(out + "/mon", 1, fake, "nise_", dk)
    builtins.open, np.load = real_open, real_load
    row("偽の門が使われ、本物は呼ばれない。組と版の字", GATE == [(yomi.HYOU_VER, "980-G7-256-dan1")] and not REAL, GATE)
    row("段 1 だけの読み：段 2 の走りの file を開かない", any("/mon/" in f for f in opened) and not [f for f in opened if "_36_" in f], [f for f in opened if "_36_" in f][:3])
    GATE.clear()
    yomi.yomu(out + "/mon", 2, fake, "nise_", dk)
    row("段 2 の読みは、両方の段の許しを先に見る", [g[1] for g in GATE] == ["980-G7-256-dan1", "980-G7-256-dan2"], GATE)

    # 2. D の式（手の値と）
    for n in (24, 36):
        c = tsukuru.circle(n)
        R = dk.R
        R.Space.PAD = 1
        S = R.Space(c, n, dict(L=0.01, H=0.01), ngc=dkyoku.NGC)
        T = dk.space(c, n)
        rng = np.random.default_rng(1)
        y = rng.standard_normal(S.ndof)
        same = T["ndof"] == S.ndof and all(T["off"][p] == S.off[p] and (T["lut"][p] == S.lut[p]).all() for p in "LH")
        diff = 0.0
        for p in "LH":
            x, z, _ = S.pts[p]
            u, v, cols = S.evalv(p, x, z)
            a, b = np.einsum("pi,pi->p", u, y[cols]), np.einsum("pi,pi->p", v, y[cols])
            q, s, bad = dk.vel(T, p, y, x, z, n)
            diff = max(diff, float(np.abs(q - a).max()), float(np.abs(s - b).max()))
            same = same and bad == 0 and (x == T["pts"][p][0]).all()
        row(f"格子 {n}：点・節点の並び・速さが r2space の組み立て（PAD=1）と同じ", same and diff < 1e-8, (T["ndof"], S.ndof, diff))
    n, c = 24, tsukuru.circle(24)
    zero = m.state(24, a=0.0)
    A = math.pi * 0.26 ** 2
    for drop, rho in (("l", 1.0), ("h", 1.0)):
        q = dk.one(zero, m.state(24, a=1e-3), 24, drop)
        want = 0.5 * rho * 1e-6 * (1 - A)
        row(f"D（{drop}）：外の一様な速さ 1e-3 → 1/2 rho_H a^2 (1 - A)", abs(q["D"] / want - 1) < 1e-3 and abs(q["D_sen"]) < 1e-20, (q, want))
    d = 1e-3
    got = dk.line(c, tsukuru.circle(24, 0.26 + d))
    want = -0.1 * math.pi * d * d / 0.26
    row("D の線：半径を d 増やす → -gamma pi d^2 / R", abs(got / want - 1) < 1e-2, (got, want))
    got = dk.line(c, c + d)
    row("D の線：d だけ平行に移す → 0（d^2 の桁より小さい）", abs(got) < 1e-2 * abs(want), got)
    base = dk.one(zero, m.state(24, a=1e-3), 24, "l")["D"]
    moved = dk.one(zero, m.state(24, a=1e-3, k=3), 24, "l")["D"]
    row("cells が違う 2 状態：cells/N を戻すと同じ D", abs(moved / base - 1) < 1e-9, (moved, base))
    f = out + "/_states/unshifted.npz"
    q = dict(np.load(m.state(24, a=1e-3)))
    q["cells"] = np.array([3, 0])
    np.savez(f, **q)
    try:
        w = dk.one(zero, f, 24, "l")["D"]
        row("同じ係数で cells だけ 3 ずれる → D は同じにならない（戻しが効いている）", abs(w / base - 1) > 1, w)
    except dkyoku.Dame:
        row("同じ係数で cells だけ 3 ずれる → D は同じにならない（戻しが効いている）", True)

    try:
        dk.one(zero, m.state(24, a=1e-3, r=0.36), 24, "l")
        row("D：乱れつきの相の空間に節点が無い点 → 0 で埋めず欠け", False)
    except dkyoku.Dame as e:
        row("D：乱れつきの相の空間に節点が無い点 → 0 で埋めず欠け", "節点" in str(e), str(e))
    bad0 = out + "/_states/nan0.npz"
    q = dict(np.load(zero))
    q["y1"] = q["y1"].copy()
    q["y1"][0] = np.nan
    np.savez(bad0, **q)
    for label, a, b, kind in (("無しの側", bad0, m.state(24, a=1e-3), dkyoku.Dame), ("乱れつきの側", zero, bad0, dkyoku.Yuugen)):
        try:
            dk.one(a, b, 24, "l")
            row(f"D：有限でない数が{label}", False)
        except (dkyoku.Dame, dkyoku.Yuugen) as e:
            row(f"D：有限でない数が{label} → {kind.__name__}", type(e) is kind, repr(e))

    # 3. 場合
    results = {}
    for cname, dan, ch, want, g in tsukuru.cases():
        m.case(cname, ch)
        res = yomi.yomu(f"{out}/{cname}", dan, fake, "nise_", dk)
        json.dumps(yomi.clean(res), ensure_ascii=False, allow_nan=False)
        results[cname] = res
        got = {n: r["fuda"] for n, r in res["hashiri"].items()}
        exp = {n: want.get(n, tsukuru.OK) for n in got}
        nk = len(yomi.DAN[1]) + (len(yomi.DAN[2]) if dan == 2 else 0)
        wrong = {n: (got[n], exp[n], res["hashiri"][n]["wake"]) for n in got if got[n] != exp[n]}
        row(f"場合 {cname}：札と G7 の語", not wrong and len(got) == nk and res["kami_no_go"]["G7"] == g, (wrong, res["kami_no_go"]["G7"]))

    # 4. 中身
    R = results
    ps = R["yoi_dan1"]["hashiri"]["PS_l_24_1"]
    row("yoi：𝓔′(0)・減り・継ぎ目・戻り・点の速さ", ps["atai"]["E0"] == tsukuru.E0 and abs(ps["kiroku"]["heri"]["saishou"] - 0.5) < 1e-12
        and abs(ps["kiroku"]["tsugime"]["wa"]) < 1e-20 and ps["kiroku"]["modori"]["sa"] < 0 and ps["kiroku"]["sokudo_no_sa"]["P0_hajime"] == 1e-12, ps["kiroku"].keys())
    D = ps["kiroku"]["D"]
    row("yoi：D(t)/D(0) の最大は 1、D(0) は手の値", abs(D["saidai_wari_D0"] - 1) < 1e-12 and abs(D["D0"] / (0.5e-6 * (1 - A)) - 1) < 1e-3 and len(D["D"]) == 321, D["D0"])
    e = np.array(ps["atai"]["E"])
    row("yoi：ΣK_n の手の式", abs(ps["atai"]["sumK"] / float(np.sum((e[:-1] + e[1:]) * (79000 + 1000) * 2.0 ** -53)) - 1) < 1e-12, ps["atai"]["sumK"])
    z = R["cells_zurashi"]["hashiri"]["PS_l_24_1"]["kiroku"]["D"]
    row("cells_zurashi：台本を通しても D(0) が同じ", abs(z["D0"] / D["D0"] - 1) < 1e-9, (z["D0"], D["D0"]))
    mo = R["modori_100bai"]["hashiri"]["PS_h_36_1"]
    row("modori：線 12 は内、戻りの欄に約 1e-4 𝓔′(0) と 100 倍が出る", mo["sen"]["12"]["ok"] and abs(mo["kiroku"]["modori"]["wari_E0"] / 9.9e-5 - 1) < 1e-2 and 90 < mo["kiroku"]["modori"]["wari_Ej"] < 100, mo["kiroku"]["modori"])
    s = R["sumk_soto"]["hashiri"]["PL_l_24_1"]["sen"]["行4"]
    s2 = R["sumk_uchi"]["hashiri"]["PL_l_24_1"]["sen"]["行4"]
    row("ΣK_n は線の 1.01 倍と 0.99 倍", abs(s["hi"] - 1.01) < 1e-9 and abs(s2["hi"] - 0.99) < 1e-9, (s["hi"], s2["hi"]))
    w = R["sen13_soto"]["hashiri"]["P0_l_24_1"]["sen"]["13"]
    row("線 13 の worst と歩", abs(w["worst"] / 1.01e-9 - 1) < 1e-9 and w["k"] == 7, w)
    w = R["died"]["kami_no_go"]
    row("died：行 2 で未達、残りを止める字", w["gyou2"] == ["PS_l_24_1"] and any("止める" in b for b in w["bun"]), w)
    row("died_ten64：P 統括へ", R["died_ten64"]["kami_no_go"]["P_toukatsu_e"] == ["PS_l_24_1"])
    row("yoi_dan2：14 本は全部線の内、B で判定不能", any("14 本は、全部線の内" in b for b in R["yoi_dan2"]["kami_no_go"]["bun"]))
    k = lambda c, n="PS_l_24_1": R[c]["hashiri"][n]
    row("切れた走りの超えは、歩・欄・値を並べる", [(x["sen"], x["k"], x["ran"]) for x in k("kire_stop")["koe"]] == [("停止の線", 9, "stop.solve")]
        and k("kire_soto_no_ten")["koe"][0]["sen"] == "外の点" and (k("kire_sen12")["koe"][0]["sen"], k("kire_sen12")["koe"][0]["k"]) == ("12", 20)
        and k("kire_sen13", "P0_l_24_1")["koe"][0]["sen"] == "13", k("kire_stop")["koe"])
    row("NOT RUN・INVALID の超え → 残りを新しく始めず P 統括へ", all(R[c]["kami_no_go"]["koe_no_aru_NOT_RUN_INVALID"] for c in ("kire_stop", "kake_to_stop", "kake_to_sen12"))
        and any("新しく始めず" in b for b in R["kake_to_stop"]["kami_no_go"]["bun"]))
    row("欠けと超え → INVALID のまま超えを並べる", k("kake_to_stop")["koe"][0]["k"] == 9 and k("kake_to_sen12")["koe"][0]["sen"] == "12")
    row("頭の設定の違いは並べて P 統括へ", all("muL" in R[c]["kami_no_go"]["settei_no_chigai"]["PS_l_24_1"][0] and "PS_l_24_1" in R[c]["kami_no_go"]["P_toukatsu_e"] for c in ("settei_muL", "settei_died")))
    row("線 15：stop・bad_w・lines が欠けたら pass でない", all(k(c)["sen"]["15"]["ok"] is False and k(c)["sen"]["15"]["sorou"] is False for c in ("kake_stop", "kake_bad_w", "kake_lines")))
    row("壊れた行の字を並べて P へ（欄が決まらない・線に使わない）", all(k(c)["kowareta_no_ji"] and "PS_l_24_1" in R[c]["kami_no_go"]["P_toukatsu_e"] for c in ("kire_kire_hashi", "kire_sen_de_nai", "owari_kire_hashi"))
        and not k("kire_kowareta_sen")["kowareta_no_ji"])
    row("kazu・theta・CQ・NTH の違いは settei に出る", all(R[c]["kami_no_go"]["settei_no_chigai"] for c in ("settei_kazu", "settei_theta", "settei_CQ", "settei_NTH")) and not R["ten64_NTH64"]["kami_no_go"]["settei_no_chigai"])
    row("K_n が欠けた後の線 12 の超えを並べ、始めないの印", all([(x["sen"], x["k"], x["K_n_no_kake"]) for x in k(c)["koe"]] == [("12", 100, True)] and k(c)["hajimenai"] and R[c]["kami_no_go"]["atarashiku_hajimenai"] for c in ("kake_K_ato_sen12", "kire_K_ato_sen12")),
        k("kake_K_ato_sen12")["koe"])
    row("超えも FAIL も無い走りには、始めないの印が無い", not R["yoi_dan1"]["kami_no_go"]["atarashiku_hajimenai"])
    for c, n in (("nashi_worksU_nan", "P0_l_24_1"), ("midare_worksU_nan", "PS_l_24_1")):
        w = " ".join(k(c, n)["wake"])
        row(f"{c}：有限でない数が出た（欄・歩・走り）。線 12 の外とは書かない", "有限でない数が出た" in w and n in w and "欄 work_s_U・歩 [5]" in w and "線 12" not in w
            and not [x for x in k(c, n)["koe"] if x["sen"] == "12"] and k(c, n)["sen"].get("12", {}).get("ok") is not False, (w, k(c, n)["sen"].get("12")))
    w = R["han_zenbu_onaji_de_Y_to_chigau"]["kami_no_go"]
    row("版：14 本がそろって違っても多数決せず、全部を並べる", sorted(w["han_no_chigai"]) == sorted(yomi.DAN[1] + yomi.DAN[2]) and all("run980.py" in v for v in w["han_no_chigai"].values()), w["han_no_chigai"])
    r = R["han_1hon"]
    row("版：1 本だけ違う → その走りだけを名指し、線の内外と SHA は出る", list(r["kami_no_go"]["han_no_chigai"]) == ["PS_h_36_1"] and r["kami_no_go"]["P_toukatsu_e"] == ["PS_h_36_1"]
        and r["hashiri"]["PS_h_36_1"]["sen"]["12"]["ok"] and len(r["hashiri_sha256"]) == 14 and r["hashiri_sha256"]["PS_h_36_1"]["run980.py"] == "0" * 64, r["kami_no_go"])
    w = R["han_to_fail_betsu"]["kami_no_go"]
    row("版：FAIL が在っても組の語は付けず、FAIL の名は並べる", w["FAIL"] == ["PS_l_24_1"] and w["G7"] == yomi.HAN_GO, w)
    w = R["atama_kowareta_died"]["kami_no_go"]
    row("頭が読めず died：FAIL → 未達、読めない事を書く", w["atama_yomenai"] == ["PS_h_36_1"] and "PS_h_36_1" in w["P_toukatsu_e"] and w["G7"] == "未達" and any("読めない" in b for b in w["bun"])
        and "頭の 1 行目が読めない" in R["atama_kowareta_died"]["hashiri"]["PS_h_36_1"]["wake"], w)
    w = R["atama_kowareta"]
    row("頭が読めず died 無し：語を付けず、読めない事を書く", w["kami_no_go"]["atama_yomenai"] == ["PS_h_36_1"] and "頭の 1 行目が読めない" in w["hashiri"]["PS_h_36_1"]["wake"], w["kami_no_go"])
    s = k("jun_wa")
    one = s["atai"]["sumK"]
    first = (s["atai"]["E"][0] + s["atai"]["E"][1]) * (79000 + 1000) * 2.0 ** -53 + 0.5
    row("ΣK_n は歩の順の足し算（丸めを補わない）", one == first and s["sen"]["行4"]["sumK"] == first and yomi.jun_wa([1.0, 2.0 ** -53, 2.0 ** -53]) == 1.0, (one, first))
    row("そろわない走りの線 12・13 は ok=None、超えは koe に残る", k("kire_sen12")["sen"]["12"]["ok"] is None and k("kire_sen13", "P0_l_24_1")["sen"]["13"]["ok"] is None
        and k("died")["sen"]["12"]["ok"] is None and k("kire_sen12")["koe"] and k("sen12_soto")["sen"]["12"]["ok"] is False and k("sen13_soto", "P0_l_24_1")["sen"]["13"]["ok"] is False)
    w = R["atama2_han_mae"]["kami_no_go"]
    row("頭 2 本：版は記録を作った側で照らす", not w["han_no_chigai"] and w["atama2"] == ["PS_l_24_1"] and R["atama2_han_ushiro"]["kami_no_go"]["han_no_chigai"], w)
    row("版：そろった記録では違いが空", not R["yoi_dan2"]["kami_no_go"]["han_no_chigai"] and not R["yoi_dan1"]["kami_no_go"]["han_no_chigai"])
    row("版：Y から作る鍵は 17 で、名の重なりが無い", len(yomi.han_sha256(yomi.REPO)) == len(yomi.HAN_FILES) == 17)
    row("本物の門は 1 度も呼ばれていない", not REAL)
    print(f"試し {NO[0]} 行、外れ {len(BAD)}、{time.time() - t0:.0f} s")
    return 1 if BAD else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
