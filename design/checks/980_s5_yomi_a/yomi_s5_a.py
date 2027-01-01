"""#980 段 5 の走りまでを読む台本（a）：止まった形 S の、S2 の格子 60 の 6 本（1 区間 64 点、500 歩、時刻 .25）と、線 6 の 48→60 の 6 組。段 1〜4 も読み直す。
yomi_s5_a.py <OUT1> <OUT2> <OUT3> <OUT4> <OUT5> <段 5 の流す版 40 桁> <段 4 の前の読みの語 json> <kotei980.json> <表 980_LINES.md> <out.json>
  OUT1〜OUT5：段 1〜5 の走りの置き場（走りは OUT1/dan1、OUT2/dan2、OUT3〜5/hon の下。格子 60 の走りの場所の名は S2_l_60_1_500 の形）。
  <段 5 の流す版>：流す許しの行に書いた 1 つ。下の HAN5 の 2 つのどちらかでなければ止まる。
  <段 4 の前の読みの語>：段 4 の読みの出力（yomi_s45_a.py の out.json）か、同じ形で語だけを書いた json（yomu_mae4）。無い・欠ける・読み直しと違う時は、段 5 の置き場を開かず、何も書かずに止まる。
根拠：固定の表 980_LINES.md（f3e581bf）、P 統括の決め 8278592726（段 5。値の前）と、それが段 5 にも当てると言う段 4 の決め 8216735454・8219544969・8232694164・8239566632・8241391478・8245320714。
段 4 までは、段 4 の台本 a（../980_s45_yomi_a/yomi_s45_a.py。SHA-256 を固定）の関数をそのまま呼ぶ。1 字も替えない。格子 60 も同じ字をもう 1 度読み込んだ物（Y60）で読み、そこでは次の 5 つだけを差し替える：
  版（HAN）、頭の sha256 の kotei980.py（段 5 の版で替わった 1 つ）、走りの定数（500 歩、時刻 .25、名の終わりの _500）、時刻 .25 までの最大と和の歩の数（格子 60 は 500 歩の全部。ほかは M/4）。
順：門（段 1〜5 の 5 つの組）→ 紙と数 → 段 4 の前の読みの語 → 段 1〜4 の置き場の記録 → 段 1〜3 の語の照らし → 段 4 の語の照らし → 段 5。どれかで違えば、その先を開かずに止まる。

数え方の単位：走り 12（格子 48 の 6、60 の 6）、次数 18 組。線・式・語の順は yomi_s45_a.py の頭のとおり。段 5 で決まった所：
  48→60 の F = Σ e_n（格子 60 の k = 1..500）＋ 10 ×〔同じ滴の S0 の格子 48 の |u|_rho の最大（時刻 .25 まで）〕。S0 の格子 48 が読めなければ行 1。格子 24 へ落とさない
  行 2 と、格子 24 の時刻 .25 までだけ 1e-11 以下の INVALID は、格子 60 の 1 本と 48→60 の組にも当てる
  版：OUT5/hajime.json が渡された版と違う（読めない時も）→ 6 本を開かずに行 1。走りの deguchi.json の版が違う → その走りを行 1。どちらも名を P 統括へ出す
  S の紙の語：未達が 1 つでも在れば「未達」。無くて、段 1〜5 の単位と 18 組の全部がそろって読め、P 統括へ出す行が無い時だけ「条件付き」（row は null）。それ以外は語を出さない（null）
  G4 と項目 16 は、どの時も「判定不能」（重い W の読みが終わるまで）。達成済みの語は出さない。"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import hashlib, importlib.util, json

HERE = os.path.dirname(os.path.abspath(__file__))
S45_PATH = os.path.join(HERE, "..", "980_s45_yomi_a", "yomi_s45_a.py")          # 段 4 の読みの台本 a（dee1a9bc）
S45_SHA = "8991c183f9136afd6618fcf828817827a4d71612287d31b6164075e8bbce5e6f"
HAN5 = {"396af7cabaabbac9051c0e50024ddc693c3e0e0d": "GB 5", "1c440730b26c86713e4a556187ad7f733bd50f0a": "GB 7"}          # 8278592726 の 2
KOTEI_PY_5 = "c1ab1ddbd1457ee54177a1cabbec627b2abc9e707e6b9809b78077152f211720"          # 段 5 の 2 つの版の kotei980.py（2 つで同じ）。ほかの 16 は段 4 の版と同じ
AYUMI60, JI60, SUB5 = 500, .25, "hon"
NASHI = (None, None)


def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


with open(S45_PATH, "rb") as _h:
    if hashlib.sha256(_h.read()).hexdigest() != S45_SHA: raise SystemExit("yomi_s45_a.py が固定した版と違う：何も読まない")
Y = _load(S45_PATH, "yomi_s45_a_dan4")          # 段 1〜4。差し替えない
Y60 = _load(S45_PATH, "yomi_s45_a_dan5")          # 格子 60 の読みと、格子 60 を使う語だけ

GROUPS = (*Y.GROUPS, "980-S-dan5")
NAMES5 = [f"S2_{d}_60_{p}" for d, p in Y.DP]          # 単位の名。走りの場所と頭の名は basho
KUMI4 = [f"S2_{d}_{p}_{k}" for d, p in Y.DP for k in ("24-36", "36-48")]
KUMI5 = [f"S2_{d}_{p}_48-60" for d, p in Y.DP]


# ---------------- Y60 の差し替え ----------------
def basho(name):
    """格子 60 の走りの場所と頭の名：名に歩の数が付く（run980.py は、名に 500 が無ければ時刻 1 の 2000 歩を流す）"""
    return f"{name}_{AYUMI60}"


def _consts_60(moto):
    def consts(name):
        a = name.split("_")
        if len(a) < 4 or a[2] != "60": return moto(name)
        n = "_".join(a[:4])
        if name not in (n, basho(n)): raise ValueError("格子 60 の走りの名")
        return dict(moto(n), name=basho(n), M=AYUMI60, T=JI60, tau=JI60 / AYUMI60)
    return consts


def made(C):
    """時刻 .25 の歩の番号：格子 60 は終わり（500）、ほかは M/4（80・180・320）"""
    return C["M"] if C["N"] == 60 else C["M"] // 4


def top(r, zenbu=False):
    s = r["data"]["state"]; return max(q["u"] for q in (s if zenbu else s[:made(r["C"]) + 1]))


_moto_yuka = Y60.yuka
Y60.A2.consts = _consts_60(Y60.A2.consts)
Y60.FILES = dict(Y.FILES, **{"kotei980.py": KOTEI_PY_5})
Y60.top = top
Y60.yuka = lambda data, C, upto: _moto_yuka(data, C, made(C))          # judge_run が渡す upto は M/4。格子 60 では .25 の歩でないので使わない
Y60.HAN = None          # main が、渡された版を入れる


# ---------------- 門と、段 4 の前の読みの語 ----------------
def gate():
    """許しが 1 つでも無ければ SystemExit。返すのは、組ごとの許しの commit"""
    mod = _load(os.path.join(HERE, "..", "..", "..", "tools", "ops", "open_gate.py"), "open_gate")
    return {g: mod.require_open(Y.HYOU, g) for g in GROUPS}


def yomu_mae4(path):
    """段 4 の前の読みの語：名 -> (行, 語)。6 本・12 組・紙（"S"。行は無いので None）の全部が要る。
    形：{"runs": {名: X}, "jisuu": {名: X}, "sheets": {"S": {"word": 語}}}。X は {"row": 行, "word": 語, …} か [行, 語]。段 4 の読みの out.json はこの形"""
    def go(v):
        if isinstance(v, dict): return v["row"], v["word"]
        if isinstance(v, list) and len(v) == 2: return v[0], v[1]
        raise TypeError
    try:
        with open(path, encoding="utf-8") as h: q = json.load(h)
        return {**{n: go(q["runs"][n]) for n in Y.NAMES}, **{k: go(q["jisuu"][k]) for k in KUMI4}, "S": (None, q["sheets"]["S"]["word"])}
    except (OSError, ValueError, KeyError, TypeError) as e:
        raise SystemExit(f"段 4 の前の読みの語が無いか、読めないか、欠ける（{type(e).__name__}）：段 5 の語は出さない")


def dan4_go(j4):
    return {**{n: (j4["runs"][n]["row"], j4["runs"][n]["word"]) for n in Y.NAMES}, **{k: (j4["jisuu"][k]["row"], j4["jisuu"][k]["word"]) for k in KUMI4}, "S": (None, j4["sheets"]["S"]["word"])}


def terasu4(go, mae):
    """前の読みの語と 1 つでも違えば止まる。名と行と語だけを出し、値は出さない"""
    chigau = [f"{n}（行 {go[n][0]}、{go[n][1]}。前は行 {mae[n][0]}、{mae[n][1]}）" for n in go if go[n] != mae[n]]
    if chigau: raise SystemExit("読み直した段 4 の語が前の読みと違う：段 5 の語は出さない。P 統括へ：" + "・".join(chigau))


def yomu_dan4(outs, kotei):
    """段 1〜4 を読み直す（yomi_s45_a.py の main の、書き出す前までと同じ順）。(段 1〜3 の語, 走りの読み, 段 4 の judge の返り)"""
    oki = Y.okiba(outs)
    go = Y.mae_go(outs, kotei); Y.terasu(go)          # 段 4 の走りを読む前
    reads = Y.load(outs, oki); j = Y.judge(reads, oki)
    for s, names in ((1, Y.A1.NAMES["S"]), (2, Y.A2.NAMES["S"])):
        for n in names:
            if n in Y.keys(): continue
            v = Y.han_miru(os.path.join(outs[s], Y.SUB[s], n), s) + ([oki["han"][s]] if s in oki["han"] else [])
            if v: j["dan12_han"][n] = v
    j["p_toukatsu_hoka"] += Y.han_gyou(j["dan12_han"])
    return go, reads, j


# ---------------- 段 5 の走りを読む ----------------
def okiba5(out5):
    """OUT5/hajime.json の照らし。違いの字（無ければ空）。止めない"""
    try:
        with open(os.path.join(out5, "hajime.json"), encoding="utf-8") as h: q = json.load(h)
    except (OSError, ValueError): q = None
    if not isinstance(q, dict): return "OUT5/hajime.json が読めないか形が違う"
    waru = []
    if q.get("dan") != 5: waru.append("段の番号が 5 でない")
    if q.get("commit") != Y60.HAN: waru.append(f"版が、流す許しの行の {Y60.HAN[:8]} でない")
    return "OUT5/hajime.json の" + "・".join(waru) if waru else ""


def han_chigau(d):
    """走りの deguchi.json の版が、渡された 1 つと違うか無い時の字。deguchi.json が読めない時は空（札の側が言う）"""
    try:
        with open(d + "/deguchi.json", encoding="utf-8") as h: q = json.load(h)
    except (OSError, ValueError): return ""
    if isinstance(q, dict) and q.get("commit") == Y60.HAN: return ""
    return f"deguchi.json の版が、流す許しの行の {Y60.HAN[:8]} と違うか無い"


def yomu_5(d, name):
    """格子 60 の 1 本。name は単位の名（S2_l_60_1）、d は走りの場所"""
    r = Y60.read_48(d, name); r = dict(r, why=r["why"].replace("518dbfa2", Y60.HAN[:8]))          # 元の字の中の段 4 の版を、照らした版に直す
    h = han_chigau(d); return dict(r, han5=h) if h else r


def load5(out5, hajime=""):
    """hajime：okiba5 の返り。空でなければ 6 本を開かずに行 1"""
    if hajime: return {n: dict(status="INVALID", why=hajime + "（開かずに行 1）", hyou_ok=False, data=None, C=Y60.A2.consts(n)) for n in NAMES5}
    return {n: yomu_5(os.path.join(out5, SUB5, basho(n)), n) for n in NAMES5}


# ---------------- 語 ----------------
def kumi60(d, p, reads):
    """次数の 48→60 の 1 組。形は yomi_s45_a.py の judge_pair と同じ"""
    need_ = [f"S2_{d}_48_{p}", f"S2_{d}_60_{p}", f"S2_{d}_24_{p}", f"S0_{d}_48_1"]
    nai = [f"{n}（{reads[n]['status']}）" for n in need_ if reads[n]["status"] != "OK"]
    if nai: return dict(row=1, word="判定不能", state="入力が無い：" + "・".join(nai))
    c, f, z, e = (reads[n] for n in need_); zan = Y60.yuka(f["data"], f["C"], made(f["C"])); ten = 10 * top(e); F = zan + ten
    o = Y60.pair_word(top(c), top(f), 48, 60, top(z), top(z, True), F, need_[2])
    return dict(o, F=Y.fin(F), sum_e_n=Y.fin(zan), S0_10bai=ten, S0=need_[3])


W_MADE = "重い W が読み終わるまで、G4 と項目 16 は判定不能"


def sheet_word(go, runs, pairs, dasu):
    """S の紙の語。go：段 1〜3 の語。dasu：P 統括へ出す物が在るか"""
    every = {**{n: dict(row=v[0], word=v[1]) for n, v in go.items()}, **runs, **pairs}; iru = [*Y.MAE_GO, *Y.NAMES, *NAMES5, *KUMI4, *KUMI5]
    hit = [n for n in every if every[n]["word"] == "未達"]; fu = [n for n in every if every[n]["word"] == "判定不能"]; kake = [n for n in iru if n not in every]
    o = dict(word=None, units=[], rows=[], hantei_funou=fu, note="")
    if hit: return dict(o, word="未達", units=hit, rows=sorted({every[n]["row"] for n in hit}), note=W_MADE)
    if fu or kake or dasu:
        why = (["判定不能の単位が在る"] if fu else []) + (["単位が足りない：" + "・".join(kake)] if kake else []) + (["P 統括へ出す物が在る"] if dasu else [])
        return dict(o, note="語は出ない。段 1〜5 の単位と次数の組が全部そろって読めてはいない（" + "、".join(why) + "）。" + W_MADE)
    maru = [n for n in pairs if pairs[n]["state"].startswith("丸めに届いた")]
    return dict(o, word="条件付き", note="段 1〜5 の単位は線の内で、次数の 18 組はどれも線 6 を通った。証 6（偽の速度の限り）が無いので「条件付き」まで。S3 は 256 点の設定。"
                + ("「丸めに届いた」で通した組：" + "・".join(maru) + "。" if maru else "") + W_MADE)


def judge5(go, j4, reads4, reads5, hajime=""):
    """段 1〜5 の全部の出力。j4（段 4 の judge の返り）の 6 本と 12 組は、そのまま写す"""
    reads = {**reads4, **reads5}
    runs = {**j4["runs"], **{n: Y60.judge_run(n, reads) for n in NAMES5}}
    pairs = {k: kumi60(*k.split("_")[1:3], reads) if k in KUMI5 else q for k, q in j4["jisuu"].items()}
    soto = [n for n, q in pairs.items() if q["row"] == 6]; yometa = all(q["word"] is None for q in pairs.values())
    line6 = {"pass": False if soto else True if yometa else None, "soto": soto}
    hoka = list(j4["p_toukatsu_hoka"])
    if hajime: hoka.append(f"段 5 の置き場の記録が違う（{hajime}）：6 本を行 1。読み直しの前に P 統括へ出す（8278592726 の 2）")
    hoka += [f"{n}：{reads5[n]['han5']}（行 1。8278592726 の 2）" for n in NAMES5 if reads5[n].get("han5")]
    for n in NAMES5:
        sen = Y60.nan_soto_ga_miru(reads5[n])
        if sen: hoka.append(f"{n}：有限の数で線 {'・'.join(sen)} の外が見えたが、行 1（頭の数の欄か log の cells が有限でない。8232694164 の 2）")
    he = j4["p_toukatsu_e"]; sheet = sheet_word(go, runs, pairs, bool(he or hoka or j4["dan12_han"]))
    if he: sheet["note"] += "。INVALID：P 統括へ出す（格子 24 が時刻 .25 まででだけ 1e-11 以下）：" + "・".join(he)
    if hajime: sheet["note"] += "。段 5 の置き場の記録が違う：読み直しの前に P 統括へ出す"
    t = sorted(os.path.basename(os.path.dirname(p)) + "/" + os.path.basename(p) for p in Y60.T_NASHI)
    return dict(runs=runs, jisuu=pairs, line6=line6, mae_no_dan=j4["mae_no_dan"], p_toukatsu_e=he, p_toukatsu_hoka=hoka, dan12_han=j4["dan12_han"], jotai_t_nashi=j4["jotai_t_nashi"] + t,
                sheets={"S": sheet}, G4="判定不能", koumoku_16="判定不能")


def main(out1, out2, out3, out4, out5, han, mae4_path, kotei_path, table_path, out):
    ok = gate()          # 走りの場所を見る前
    if han not in HAN5: raise SystemExit("渡された段 5 の版が、決めの 2 つのどちらでもない：何も読まない")
    if Y.sha_file(table_path) != Y.A2.HYOU_SHA: raise SystemExit("渡された表が、固定の表（f3e581bf）と違う：何も読まない")
    if Y.sha_file(kotei_path) != Y.KOTEI_SHA: raise SystemExit("渡された kotei980.json が、走りの版の物と違う：何も読まない")
    with open(kotei_path, encoding="utf-8") as h: kotei = json.load(h)
    Y.A2.check_kotei(kotei); Y60.HAN = han
    mae4 = yomu_mae4(mae4_path); mae4_sha = Y.sha_file(mae4_path)
    go, reads4, j4 = yomu_dan4({1: out1, 2: out2, 3: out3, 4: out4}, kotei)
    go4 = dan4_go(j4); terasu4(go4, mae4)          # 段 5 の置き場を開く前
    hajime = okiba5(out5); j = judge5(go, j4, reads4, load5(out5, hajime), hajime)
    q = dict(inputs=dict(hyou=Y.HYOU, hyou_sha256=Y.A2.HYOU_SHA, nagashita={**{str(i): Y.NAGASHITA[i] for i in (1, 2, 3)}, "4": Y.HAN, "5": han}, han5_GB=HAN5[han], kotei_sha256=Y.KOTEI_SHA, yurushi=ok, dan4_no_daihon_sha256=S45_SHA,
                         kime="8278592726・8216735454・8219544969・8232694164・8239566632・8241391478・8245320714", mae_no_yomi=["8142822134", "8162338497", "8216643985"], dan4_no_mae_no_go_sha256=mae4_sha),
             mae_no_go={n: list(v) for n, v in go.items()}, dan4_no_go={n: list(v) for n, v in go4.items()}, kekka_ni_utsusu=Y.kekka_gyou(go, j["jisuu"]), **j)
    s = json.dumps(q, ensure_ascii=False, indent=1, allow_nan=False)
    with open(out, "w", encoding="utf-8") as h: h.write(s + "\n")
    print("written")
    if q["p_toukatsu_e"]: print("P 統括へ出す（INVALID）：" + "・".join(q["p_toukatsu_e"]))
    for l in q["p_toukatsu_hoka"]: print("P 統括へ出す：" + l)
    for l in q["kekka_ni_utsusu"]: print("結果の投稿へ：" + l)


if __name__ == "__main__":
    if len(sys.argv) != 11: raise SystemExit("使い方：yomi_s5_a.py <OUT1> <OUT2> <OUT3> <OUT4> <OUT5> <段 5 の流す版 40 桁> <段 4 の前の読みの語 json> <kotei980.json> <表 980_LINES.md> <out.json>")
    main(*sys.argv[1:])
