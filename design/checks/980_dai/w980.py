"""波 W（中が軽い滴、W1・W2 の 14 本）の道具の走り・段 1・段 2 を、台帳を通して順に流す。固定の表：980_LINES_W_light_256.md（ec57618c。1 区間 256 点）と、替わらない行は元の 980_LINES_W.md（7ecab963）の 5 節。下の節の番号は元の表の物。形は g7980.py と同じで、違う所だけをここに書く。
  python w980.py OUT --ledger 台帳の入口 --naru 8170125442 --dan 0|1|2 [--kime P 統括の投稿（段 2）] [-j 本数] [--yotei]
  この台本が見ない物（表 ec57618c の 3・5 節。流す者がする）：道具の走りと段 1 の前の P 統括の 1 行、出力の場所の照らし（README）、段 2 の前の費用の門 C_W ≤ 100。
  python w980.py --ireru chi3 の出た字のファイル …：chi3（と chi3 --kari）の行を w_chi980.json へ入れる（同じ名と eps の行に重ねる）。--terasu chi の字 chi3 の字：A の差が 1e-6 以下か
まだ始まらない形は g7980 と同じ（ten.V・hyou.W・hyou_han.W。前の 64 点の表は hyou_64.W。点の数は ten.W）。
流す前（1 本ごと。g7980 の物に足す分）：w_chi980.json に、決まった eps・16 時刻で、W_l_24_1（段 0）、W_l_24_1・36_1・48_1・48_2・48_3（段 1 から）の chi の 3 つが全部 .1 以下、仮 7・8・17 が内（5.1 節の 4・5）。OUT/nami.txt に答えの分かる例 15 行が全部合った字（5.1 節の 3）。窓が 12.3 以上（2.4 節の 4）。
道具の走り：W_l_24_1 を足しの無し 64 歩 ＋ 有り 64 歩。ビットで同じ、stop が lines 以下、dual_s・dual_e が全部の歩に在る。died と有限でない数は「256 点の道具の走りで止まった」と名指す（表の 5 節。有限でない数は dougu980.g7 と同じ形）。外れたら 14 本の全部を流さず P 統括へ。費用は 31.7 x 比 を書くだけで、210 と比べない（5.1 節の 7）。
段：1 は W_l_24_1 が済んでから W_l_36_1（-j に依らず 1 本ずつ）。2 は 60 → 120 → 240 → 480 歩（それぞれ位置 1〜3）。
止める（5.4 節の 1・4）：1 本でも止まった（died）・欄が欠けた・cells が 0 でない → 新しく始めない。**流れている物は終わらせる**（G7 と違う）。OUT/TOMERU_W を人が置く → 同じ。どちらも、組・止まった本・始まらない本・渡し先の 1 行を出す（dan980.shiraseru）。止まった走りの語は INVALID（FAIL ではない）で、語は読みで付ける。
値（dG・dw_*・曲線・e_n・a）は、画面にも出口にも出さない。符号：0 済み、4 外れ（P 統括へ）、5 続きが在る。"""
import sys, os, json, math; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import g7980 as G, dan980 as DN, dougu980 as DG, kumu980 as KU, kotei980 as KO
KIROKU = HERE + "/w_chi980.json"; CHI = ["W_l_24_1", "W_l_36_1", "W_l_48_1", "W_l_48_2", "W_l_48_3"]; DN.SHIRUSHI["W"] = "W"
G.DOUGU = ["W_l_24_1"]; G.DAN = {1: ["W_l_24_1", "W_l_36_1"], 2: [f"W_l_48_{p}{s}" for s in ("_60", "_120", "_240", "") for p in "123"]}; G.ZENBU = G.DAN[1] + G.DAN[2]; G.BYOU = {("24", 1): (7.8, .6), ("36", 1): (20., 2.), ("48", 1): (52., 5.)}; G.GB = {"24": 2, "36": 3, "48": 5}; G.H_DOUGU = .6      # 1 歩の秒：表の 5.5 節の 6・15.5・40.5（門込み）の約 1.4 倍
def mado(eps, S0=1e-11): return 9.9e-6*eps*math.sqrt(8*math.pi*.1*.26)/(2.12e-9 + 10*S0)      # 3.3 節の式
def chi_mae(names, eps, f=KIROKU, kari=True):
    """5.1 節の 4・5。外れの訳（空なら通る）。kari=False：仮 7・8・17 を見ない（B）"""
    K = {(q["name"], q["eps"]): q for q in (json.load(open(f)) if os.path.exists(f) else [])}; o = []
    for n in names:
        q = K.get((n, eps))
        if not q or "chi" not in q or q["jikoku"] != 16: o.append(f"{n}：16 時刻の chi がまだ"); continue
        v = q.get("chi_marumenai", q["chi"])
        if not q["zenbu_uchi"] or not all(v[k] <= .1 for k in ("ari", "nokosu", "nashi")): o.append(f"{n}：chi が .1 を超えた（eps を下げ直さず P 統括へ）")
        if not kari: continue
        if "kari8_aida" not in q: o.append(f"{n}：仮 7・8・17 がまだ")
        elif not (q["kari7_kappaR_min"] > 0 and 2.346 <= q["kari8_aida"][0] and q["kari8_aida"][1] <= 3.066 and q["kari17_W_kappa"] < 1): o.append(f"{n}：仮 7・8・17 が外")
    return o
def g7(a, b):
    """道具の走りの照らし（5.1 節の 6・7）。読むのは、秒・メモリ・ビット一致・stop と lines・欄の有無だけ。有限でない数は、在る欄の名だけを返し、値は出さない"""
    h, r, e = KU.load(a); L = next(q["lines"] for q in map(json.loads, open(a + "/log")) if "lines" in q); c = DG.hiyou(a, b); q = (c["step_ari"] + .6)/6.
    fu = lambda R, k: set(DN.Dan.hoka(None, R)) & {*k}; nai = sorted(fu(r[:1], DN.Dan.YO) | fu(r[1:], DN.Dan.YO + DN.Dan.YO1))      # 線と床に使う欄の、有限でない物の名（dougu980.g7 と同じ形）
    return dict(steps=len(r) - 1, bit=not DG.hazure(a, b), yuugen_de_nai=nai, stop_koeta={k: sum(not x["stop"][k] <= L[k] for x in r[1:]) for k in ("curve", "solve", "theta", "map")}, dual_nai=sum(not {"dual_s", "dual_e"} <= set(x.get("kn", {})) for x in r[1:]), byou_ari=c["step_ari"], byou_nashi=c["step_nashi"], GB=c["peak_ari"], hi=q, hiyou_14=31.7*q, core_h=(c["cpu_ari"] + c["cpu_nashi"])/3600)
def hanji(o, name):
    w = [o["dame"]] if "dame" in o else ["256 点の道具の走りで止まった（有限でない数）"] if o.get("yuugen_de_nai") else [t for t, x in (("足しの有りと無しがビットで同じでない", not o["bit"]), (f"歩の数が {G.STEPS} でない", o["steps"] != G.STEPS), (f"stop が lines を超えた歩が在る {o['stop_koeta']}", any(o["stop_koeta"].values())), ("dual_s・dual_e の無い歩が在る", o["dual_nai"])) if x]; return (G.ZENBU if w else []), "・".join(w)
G.hanji = hanji; G.DG = type("DG", (), dict(g7=staticmethod(g7)))
class W(G.G7):
    FAIL_DIED, TOMERU_KOROSU = (), False      # 止まった走りは INVALID で FAIL ではない（4.2 節）。流れている物は終わらせる（5.4 節の 4）。Wh も同じ（980_LINES_WH.md の 5.4 節の 2）
    HY = TEN_ = "W"; HIYOU_SEN, OKIBA = None, False      # 費用は書くだけ（5.1 節の 7）。OUT には nami.txt を先に置く
    def __init__(s, o): super().__init__(o); o.dan == 1 and setattr(o, "j", 1)
    def mae(s, first=False):
        super().mae(); e = KO.Kazu().d["W", "eps"]; o = chi_mae(CHI[:1] if s.o.dan == 0 else CHI, e, s.o.chikiroku); f = s.out + "/nami.txt"
        if o: raise G.Tomeru("流す前の chi：" + "・".join(o))
        if not mado(e) >= 12.3: raise G.Tomeru(f"窓が足りない（{mado(e):.1f}）。eps を上げ戻さず P 統括へ")
        if not os.path.exists(f) or "15 rows, 0 bad" not in open(f).read(): raise G.Tomeru("OUT/nami.txt に、答えの分かる例 15 行が合った字が無い")
    def shirabe_(s, d, name):
        o = DN.Dan.shirabe_(s, d, name)
        if o and o[0].startswith("途中で止まった"): return o
        r = KU.load(d)[1]
        if not all({"dG", "dw_L", "dw_H", "mass_L"} <= set(a) for a in r): o.append("欄が欠けた（波）")
        if any(any(a.get("cells", [0, 0])) for a in r): o.append("cells が 0 でない歩が在る")
        return o
if __name__ == "__main__":
    a = sys.argv[1:]; gyou = lambda f: [json.loads(l) for l in open(f) if l.startswith('{"name"')]
    if a[:1] == ["--ireru"]:
        K = {(q["name"], q["eps"]): q for q in (json.load(open(KIROKU)) if os.path.exists(KIROKU) else [])}
        for f in a[1:]:
            for q in gyou(f): assert q["name"] in CHI and q["jikoku"] == 16 and isinstance(q.get("chi", {}), dict), (f, q["name"], q["jikoku"]); q.pop("secs", 0); q.pop("GB", 0); K.setdefault((q["name"], q["eps"]), {}).update(q)
        open(KIROKU, "w").write("[\n" + ",\n".join(json.dumps(K[k]) for k in sorted(K)) + "\n]\n"); e = KO.Kazu().d["W", "eps"]; print(f"eps = {e}、窓 {mado(e):.1f}（要る 12.3）", *(chi_mae(CHI, e) or ["5 つとも、流す前の条件の内"]), sep="\n"); sys.exit()
    if a[:1] == ["--terasu"]:
        p, q = gyou(a[1])[0], gyou(a[2])[0]; assert p["name"] == q["name"] and p["eps"] == q["eps"] and p["jikoku"] == q["jikoku"]; d = abs(p["chi"] - q["chi_marumenai"]["ari"]); print(f"A の差 {d:.1e}：" + ("1e-6 以下" if d <= 1e-6 else "外れ")); sys.exit(not d <= 1e-6)
    if "--chikiroku" in a and "--shiken" not in a: sys.exit("--chikiroku は試し（--shiken）だけ")
    G.yobu(W, lambda p: p.add_argument("--chikiroku", default=KIROKU))
