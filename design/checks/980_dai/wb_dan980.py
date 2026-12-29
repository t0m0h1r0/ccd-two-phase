"""中が重い滴の波（W3・W4 の 12 本。Wh）と、流れに乗せた波（B の 2 本。B）の、道具の走りから段 2 までを、台帳を通して順に流す。
固定の表：Wh は 980_LINES_Wh_256.md、B は 980_LINES_B_256.md（どちらも f02234a8。1 区間 256 点）と、替わらない行は元の 980_LINES_WH.md（8ac83410）・980_LINES_B.md（2032a2a4）の 5 節。下の節の番号は元の表の物。形は g7980.py・w980.py と同じ。別の木、別の OUT で流す。
  python wb_dan980.py Wh OUT --ledger 台帳の入口 --naru 8170295794 --dan 0|1|2 [--karui W（軽い滴）の OUT] [--kime P 統括の投稿（段 2）] [--s0 S0_h の読み] [-j 本数] [--yotei]
  python wb_dan980.py B OUT --ledger 台帳の入口 --naru 8170295794 --dan 0|1 [--karui W（軽い滴）の OUT] [--omoi Wh の OUT] [--kime P 統括の投稿（段 1）] [-j 本数] [--yotei]
  この台本が見ない物（表 f02234a8 の 3・5 節。流す者がする）：P 統括の 1 行（番号を求めるのは Wh の段 2 と B の段 1 の --kime だけ）、出力の場所の照らし（WB_JOUKEN.md の basho）、費用の門（Wh の段 1 の前 C₁ ≤ 33、段 2 の前 C_Wh ≤ 99、B の本の前の滴ごとの C_B ≤ 17.5）。
  python wb_dan980.py --ireru chi3 の出た字のファイル …：W_h_*・B_* の行を、出たまま w_chi980.json へ入れ、流す前の条件の今を出す
まだ始まらない形は g7980 と同じ（ten.V と、Wh・B それぞれの hyou・hyou_han。前の 64 点の表は hyou_64。点の数は ten.W・ten.B）。
流す前（1 本ごと。g7980 の物に足す分）。OUT/tameshi.txt は、答えの分かる例の出た字（tameshi_omoi980 の 25 行と tameshi_wb980 の 4 行。B の軽い滴は tameshi980 --nami の 15 行も）：
  Wh 道具の走り：tameshi.txt、W_h_24_1 の chi が T 理論の 3 つの数と 1e-5 以下で同じ（5.1 節の 2〜4）。段 1 から：W_h_24_1・36_1・48_1・48_2・48_3 の chi が全部 .1 以下、仮 7・8・17、軽い滴の W の段 1 の 2 本が済み（--karui）、窓 12.3 以上（5・6・8・10）。外れたら 12 本の全部
  B 滴ごと：tameshi.txt（道具の走りから）。段 1 から：同じ滴の W の chi、B の置き場の chi が全部 .1 以下、同じ滴の W_*_48_1 が済み（2・5・7）。片方の足りない物で、もう片方を止めない。--kime（8）
道具の走り：Wh は W_h_24_1 を終わりまで（無し 120 歩 ＋ 有り 120 歩）、B は B_l_24_1・B_h_24_1 を 64 歩 ＋ 64 歩。ビットで同じ、stop が lines 以下、dual_s・dual_e が全部の歩に在る。B は cells が 0 でない歩が在る事も。died と有限でない数は「256 点の道具の走りで止まった」と名指し（w980.g7・w980.hanji）、Wh は 12 本の全部、B はその滴だけを流さない。
段：Wh の 1 は W_h_48_1_60 が済んでから 120・240・480 歩、2 は位置 2・3 を 60 → 120 → 240 → 480 歩（--kime が要る）。B は段 1 の 2 本だけ（順は問わない）。
止める：Wh は、1 本でも止まった・欄が欠けた・cells が 0 でない → 新しく始めず、**流れている物は終わらせる**（語は INVALID）。B は、died → 残りを始めず、**流れている物も PID で止める**（G7 の表と同じ。語は FAIL）。OUT/TOMERU_Wh・OUT/TOMERU_B を人が置く → それぞれ同じ。OUT/HAJIMENAI_B → B を新しく始めないだけ（P の組で FAIL が読まれた時）。止まった・始まらない時は、組・止まった本（止めた本を含む）・始まらない本・渡し先の 1 行を出す（dan980.shiraseru）。
値（a・dG・dw_*・曲線・e_n）は、画面にも出口にも出さない。符号：0 済み、4 外れ（P 統括へ）、5 続きが在る。"""
import sys, os, re, json, math; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import wb980, w980 as WL; G, DN, KU, KO = WL.G, WL.DN, WL.KU, WL.KO; Tomeru = G.Tomeru; g7 = WL.g7      # wb980：数の紙 kotei_wb980.json と B の名を KO に足す
KIROKU = WL.KIROKU; CHIH = ["W_h_24_1", "W_h_36_1", "W_h_48_1", "W_h_48_2", "W_h_48_3"]; T_CHI = dict(ari=.08498211, nokosu=.09167500, nashi=.09300768)      # 980_LINES_WH.md 2.3 節
DN.SHIRUSHI["B"] = "B"; DN.KEISAN = DN.KEISAN + ["design/checks/980_dai/" + f for f in ("wb980.py", "nami_omoi980.py", "kotei_wb980.json", "gowb980.sh")]
BYOU48, KOMI = 88., 1.2      # 格子 48 の 1 歩の秒（門込み）の見込みの上。道具の走りの後は 40.5 x 比 x KOMI
def mado(eps, S0=1e-11): return 1.59e-5*eps*math.sqrt(8*math.pi*.1*.26)/(2.12e-9 + 10*S0)      # 980_LINES_WH.md 3.3 節の式
def tameshi(out, need):
    """OUT/tameshi.txt に無い行の数"""
    f = out + "/tameshi.txt"; t = open(f).read() if os.path.exists(f) else ""; n = [int(v) for v in re.findall(r"^(\d+) rows, 0 bad", t, re.M)]; return [f"tameshi.txt に、答えの分かる例 {k} 行が合った字が無い" for k in need if k not in n] + (["tameshi.txt に外れが在る"] if re.search(r"^\d+ rows, [1-9]\d* bad", t, re.M) else [])
def chi_T(f):
    """W_h_24_1 の記録が、T 理論の数と 1e-5 以下で同じか（5.1 節の 3。Minor 1）"""
    q = next((q for q in (json.load(open(f)) if os.path.exists(f) else []) if (q["name"], q["eps"]) == ("W_h_24_1", KO.Kazu().d["W", "epsh"])), None)
    if not q or "chi" not in q or q["jikoku"] != 16: return ["W_h_24_1：16 時刻の chi がまだ"]
    v = q.get("chi_marumenai", q["chi"]); return [] if all(abs(v[k] - T_CHI[k]) <= 1e-5 for k in T_CHI) else ["W_h_24_1：chi が T 理論の数と 1e-5 より違う"]
class Kyotsu:
    """2 つに共通：入口を gowb980.sh に、見積もりを道具の走りの比から"""
    def hajime(s):
        s.mada = {}
        if s.go == HERE + "/go980.sh": s.go = HERE + "/gowb980.sh"
        os.environ["GO980"] = HERE + "/gowb980.sh"      # dougu980.sh が読む
    def mit(s, name):
        f = f"{s.out}/dougu/{name[:4]}24_1/kekka.json"; o = json.load(open(f)) if os.path.exists(f) else {}; t = 40.5*o["hi"]*KOMI if "hi" in o else BYOU48*G.bairitsu(name); return .9*t, .1*t, KO.Kazu().bussei(name)["M"]
class Wh(Kyotsu, WL.W):
    HY, TEN_, SAKI = "Wh", "W", "W_h_48_1_60"
    def __init__(s, o): G.G7.__init__(s, o); s.hajime()
    def mae(s, first=False):
        G.G7.mae(s); e = KO.Kazu().d["W", "epsh"]; w = tameshi(s.out, (25, 4)) + chi_T(s.o.chikiroku)
        if s.o.dan: w += WL.chi_mae(CHIH, e, s.o.chikiroku) + s.karui()
        if not mado(e, s.o.s0) >= 12.3: w.append(f"窓が足りない（{mado(e, s.o.s0):.1f}）。eps を上げ戻さず P 統括へ")
        if w: raise Tomeru("流す前の条件：" + "・".join(w))
    def karui(s):
        f = (s.o.karui or "") + "/deguchi_1.json"; q = json.load(open(f)) if s.o.karui and os.path.exists(f) else {}; return [] if q.get("hyou") == KO.Kazu().d["hyou", "W"] and {"W_l_24_1", "W_l_36_1"} <= set(q["sumi"]) and not q["hazure"] and not q["tometa"] else ["軽い滴の W の段 1 が、止まらずに済んだ記録が無い（--karui）"]
class B(Kyotsu, G.G7):
    FAIL_DIED, TOMERU_KOROSU = ("B",), True      # died は FAIL（4.2 節の行 2）→ もう片方も止める（5.4 節の 2）。止められるのは、この台本が起こした B の 2 本だけ。P の 14 本（同じ G7 の 1 枚）は g7980.py の側
    HY, TEN_, SAKI, HIYOU_SEN, OKIBA = "B", "B", None, None, False
    def __init__(s, o): super().__init__(o); s.hajime()
    def jouken(s, name):
        """滴ごとの流す前の条件。(まだの訳, 外の訳)"""
        d = name[2]; k = KO.Kazu().d; w = tameshi(s.out, (25, 4, 15) if d == "l" else (25, 4))
        if s.o.dan:
            e = k["W", "eps" if d == "l" else "epsh"]; w += WL.chi_mae(WL.CHI if d == "l" else CHIH, e, s.o.chikiroku) + WL.chi_mae([f"B_{d}_48_1"], e, s.o.chikiroku, False); m = s.o.karui if d == "l" else s.o.omoi
            if not m or not os.path.exists(f"{m}/hon/W_{d}_48_1/deguchi.json"): w.append(f"W_{d}_48_1 が済んだ記録がまだ（--{'karui' if d == 'l' else 'omoi'}）")
            if os.path.exists(s.out + "/HAJIMENAI_B"): w.append("HAJIMENAI_B が在る（まだ始めない）")
        x = [q for q in w if "超えた" in q or "が外" in q or "に外れ" in q]; return [q for q in w if q not in x], x
    def tomaru(s, name):
        """始めないなら True。もう片方の滴は止めない"""
        m, x = s.jouken(name); w = "・".join(x + m); (s.nuki if x else s.mada).update({n: w for n in (name, f"B_{name[2]}_48_1") if n in G.ZENBU} if w else {}); w and s.write(nani=s.NANI if s.o.dan else "道具の走り", name=name, kekka="始めない", wake=w); w and s.shiraseru(hajimenai=[name, "道具 " + name]); return bool(w)
    def dougu(s, name): os.path.exists(f"{s.out}/dougu/{name}/kekka.json") or s.tomaru(name) or super().dougu(name)
    def ippon(s, name): name in s.nuki or name in s.mada or not os.path.exists(f"{s.out}/hon/{name}/deguchi.json") and s.tomaru(name) or super().ippon(name)
    def yomu_dougu(s, kaku=False):
        """道具の走りがまだの滴は、その滴だけを待つ"""
        a = G.DOUGU; G.DOUGU = [n for n in a if os.path.exists(f"{s.out}/dougu/{n}/kekka.json")]
        try: super().yomu_dougu(kaku)
        finally: q, G.DOUGU = G.DOUGU, a
        [s.mada.setdefault(f"B_{n[2]}_48_1", f"道具の走り {n} がまだ") for n in a if n not in q]
    def shirabe_(s, d, name):
        o = DN.Dan.shirabe_(s, d, name)
        if o and o[0].startswith("途中で止まった"): return o
        r = KU.load(d)[1]
        if not all({"dG", "mass_L"} <= set(a) for a in r) or not all({"cells", "bad_w"} <= set(a) for a in r[1:]): o.append("欄が欠けた（波・cells・bad_w）")
        return o
    def matome(s): s.wait = s.wait or "・".join(f"{n}：{w}" for n, w in s.mada.items() if n not in s.nuki) or None; return super().matome()
def soroeru(kumi):
    """g7980 の一覧を、この組の物にする"""
    if kumi == "Wh": G.DOUGU, G.STEPS, G.H_DOUGU, n = ["W_h_24_1"], 120, 1.4, 12; G.DAN = {1: [f"W_h_48_1{q}" for q in ("_60", "_120", "_240", "")], 2: [f"W_h_48_{p}{q}" for q in ("_60", "_120", "_240", "") for p in "23"]}
    else: G.DOUGU, G.STEPS, G.H_DOUGU, n = ["B_l_24_1", "B_h_24_1"], 64, .8, 1; G.DAN = {1: ["B_l_48_1", "B_h_48_1"], 2: []}
    G.ZENBU = G.DAN[1] + G.DAN[2]; G.OWARI = ('"paused"', '"done"'); G.BYOU = {("24", 1): (13., 1.)}; G.GB = {"24": 2, "48": 5}
    def g(a, b): o = g7(a, b); del o["hiyou_14"]; o["hiyou_12" if n == 12 else "hiyou_1"] = (30.4 if n == 12 else 5.4)*o["hi"]; n == 1 and o.update(cells_ugoku_ho=sum(any(x["cells"]) for x in KU.load(a)[1][1:])); return o
    def hanji(o, name):
        _, w = WL.hanji(o, name)
        if "dame" not in o and o.get("cells_ugoku_ho", 1) == 0: w = "・".join(filter(None, [w, "cells が全部 0（home が働いていない）"]))
        return ([x for x in G.ZENBU if n == 12 or x[2] == name[2]] if w else []), w
    G.DG = type("DG", (), dict(g7=staticmethod(g))); G.hanji = hanji
if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["--ireru"]:
        K = {(q["name"], q["eps"]): q for q in (json.load(open(KIROKU)) if os.path.exists(KIROKU) else [])}; k = KO.Kazu().d; ok = CHIH + ["B_l_48_1", "B_h_48_1"]
        for f in a[1:]:
            for l in open(f):
                if l.startswith('{"name"'): q = json.loads(l); assert q["name"] in ok and q["jikoku"] == 16 and isinstance(q.get("chi", {}), dict), (f, q["name"], q["jikoku"]); K.setdefault((q["name"], q["eps"]), {}).update(q)
        open(KIROKU, "w").write("[\n" + ",\n".join(json.dumps(K[q]) for q in sorted(K)) + "\n]\n"); print(f"重い滴：eps = {k['W', 'epsh']}、窓 {mado(k['W', 'epsh']):.0f}（要る 12.3）", *(chi_T(KIROKU) or ["W_h_24_1 は T 理論の数と 1e-5 以下で同じ"]), *(WL.chi_mae(CHIH, k["W", "epsh"]) or ["W_h の 5 つとも、流す前の条件の内"]), *(WL.chi_mae(["B_l_48_1"], k["W", "eps"], kari=False) + WL.chi_mae(["B_h_48_1"], k["W", "epsh"], kari=False) or ["B の 2 つとも .1 以下"]), sep="\n"); sys.exit()
    if a[:1] not in (["Wh"], ["B"]): sys.exit("Wh | B | --ireru")
    if "--chikiroku" in a and "--shiken" not in a: sys.exit("--chikiroku は試し（--shiken）だけ")
    kumi = sys.argv.pop(1); soroeru(kumi)
    if kumi == "B" and "--dan" in a and a[a.index("--dan") + 1] == "2": sys.exit("B に段 2 は無い")
    if kumi == "B" and "--dan" in a and a[a.index("--dan") + 1] == "1" and not {"--kime", "--yotei"} & set(a): sys.exit("B は、P 統括の 1 行（--kime 投稿の番号）が要る（5.1 節の 8）")
    G.yobu(dict(Wh=Wh, B=B)[kumi], lambda p: (p.add_argument("--chikiroku", default=KIROKU), p.add_argument("--karui", help="軽い滴の W（w980.py）の OUT"), p.add_argument("--omoi", help="重い滴の W（この台本の Wh）の OUT"), p.add_argument("--s0", type=float, default=1e-11, help="S0_h の読みが在れば、その値で窓を見る")))
