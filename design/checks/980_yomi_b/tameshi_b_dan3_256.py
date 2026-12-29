"""読みの台本 yomi_b_dan3_256.py（段 3）の試し。作った入力と、偽の門だけ。実の走りの物・本物の門・git・網は使わない。
python -I -B tameshi_b_dan3_256.py <moto> <kotei980.json> <980_LINES_M4_256.md> <空の置き場>
moto と作り方は tsukuri_b_dan2_256.py（替えない）。作る走りは格子 48 の 2 本だけ（節点 32・歩 7）。格子 36・24・60 と S は、読んではいけない走りとして置く（中身は読めない字）。"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["PATH"] = "/nai"                      # git も gh も見つからない形にする
import sys, json, math, shutil, hashlib, subprocess, importlib.util
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tsukuri_b_dan2_256 as TS

A, B = "MA_l_48_1", "MA_h_48_1"                  # 台本の一覧の順
TS.HOKA = TS.HOKA + TS.KUMI["MA"]                # 段 2 の 8 本も、読んではいけない側
TS.NA_M = [A, B]
NAMAE = "yomi_b_dan3_256.py"
NISE_MON = '''"""偽の門（試しだけ）。隣の yurushi.json に在る組だけを許し、聞かれた順を kiroku.txt に書く。git は呼ばない"""
import json, os
NISE = True
D = os.path.dirname(os.path.abspath(__file__))
def require_open(han, kumi):
    open(D + "/kiroku.txt", "a").write(han + " " + kumi + "\\n")
    if [han, kumi] not in json.load(open(D + "/yurushi.json")):
        raise SystemExit("偽の門：許さない " + kumi)
    return "0" * 40
'''
HAN = "cda161667c80a5208f7cf85c57c653155624541b"
G3 = "980-M4abc-256-dan3"
MAE = [["f3e581bf41e6be8f880993bbf08a49eeed3b9954", G3]] + [[HAN, x] for x in ("980-M4abc-256-dan1", "980-M4abc-256-dan2", "980-M4abc-dan3", "980-S-dan3")]      # 前の表の版と、ほかの段・名の違う許し
OK, NG = [], []


def miru(na, t, to=""):
    (OK if t else NG).append(na)
    print(("合う  " if t else "外れ  ") + na + (f"  {to}" if to else ""), flush=True)


# ---- 場合（歩の数 M が 7 でも同じ意味になる作り）。BAAI[名] = (替え方, {走り: (外の線, 行, 語, complete)}, (行, 語))
BAAI = {}


def baai(na, kae=None, ki=None, kami=(None, None)):
    BAAI[na] = (kae or {}, ki or {}, kami)


oku, jk, kw, rec, V, K = TS.oku, TS.jk, TS.kw, TS.rec, TS.V, TS.K
FAIL = (5, "未達")
kae1 = lambda x, i, v: [v if j == i else w for j, w in enumerate(x)]
f4 = lambda q: 4 / len(q.s)                      # 段 2 の試し（4 歩）の量を、歩の数に合わせる
kake = lambda *n: {k: ("", None, None, False) for k in n}
shinu = lambda J: J[:4] + [dict(died=2, why="RuntimeError: stop line not reached")]
hd = lambda **k: lambda q: q.h.update(**k)


def ryou(*f):
    return lambda q: [g(q) for g in f] and None


def soto(na, t, kae, sen, gyou=5, go="未達"):
    baai(na, {t: kae}, {t: (sen, gyou, go, True)}, (gyou, go))


baai("zenbu")                                                    # 「それ以外」：全部内。語はまだ出ない
soto("sen1", B, oku(s=lambda q: kae1(q.s, 1, 5e-4 * V(q)), Phi=lambda q: kae1(q.Phi, 1, 0.)), "1")
soto("sen1a", A, oku(yohaku=lambda q: kae1(q.yohaku, 1, 5e-4 * V(q)), Phi=lambda q: kae1(q.Phi, 1, 1e-3 * V(q))), "1a")
soto("sen2", A, oku(ws=lambda q: [-1.18e-5 * f4(q) * V(q)] * len(q.s), s=lambda q: [2.375e-4 * f4(q) * V(q)] * len(q.s)), "2")
soto("sen3", B, oku(drop=lambda q: kae1(q.drop, 2, .02 * V(q))), "3")
soto("sen4", A, oku(s=lambda q: [-1.5e-3 * V(q), 1.5e-3 * V(q)] + [0.] * (len(q.s) - 2)), "4")
soto("gyou3_phi", A, oku(Phi=lambda q: [1e-4] * len(q.s), s=lambda q: kae1(q.s, 1, .11 * V(q))), "1 2 4", 3, "判定不能")      # 測りが何もしなかった：散逸が無い
soto("gyou3_E", B, oku(Phi=lambda q: [.005 * f4(q)] * len(q.s), P=lambda q: [.0048 * f4(q)] * len(q.s)), "", 3, "判定不能")      # 測りが何もしなかった：E が動かない
soto("gyou4", B, oku(we=lambda q: [6e-5 * V(q)] * len(q.s)), "", 4, "判定不能")
soto("kikime_2V", A, oku(s=lambda q: kae1(q.s, 1, 2e-3 * V(q)), yohaku=lambda q: kae1(q.yohaku, 2, -2e-3 * V(q))), "2 4")
soto("kikime_1a", B, oku(yohaku=lambda q: kae1(q.yohaku, 1, q.Phi[1] / 2)), "1a 2")
baai("kikime_K2", {A: oku(s=lambda q: kae1(q.s, 1, K(q, 1) / 2))})
baai("sen1_uchi", {B: oku(Phi=lambda q: kae1(q.Phi, 1, 0.), s=lambda q: kae1(q.s, 1, K(q, 1) / 2))})
baai("sen1a_uchi", {A: oku(yohaku=lambda q: kae1(q.yohaku, 1, K(q, 1) / 2))})
baai("sen2_uchi", {A: oku(ws=lambda q: [-1.18e-5 * f4(q) * V(q)] * len(q.s), s=lambda q: [2.2e-4 * f4(q) * V(q)] * len(q.s))})
baai("sen3_uchi", {B: oku(drop=lambda q: kae1(q.drop, 2, .0099 * V(q)))})
baai("sen4_uchi", {A: oku(s=lambda q: [-.99e-3 * V(q), .99e-3 * V(q)] + [0.] * (len(q.s) - 2))})
baai("gyou4_uchi", {B: oku(we=lambda q: [2.4e-5 * f4(q) * V(q)] * len(q.s))})
baai("tsuzuki", {A: jk(lambda J: J.insert(5, dict(paused=2))), B: jk(lambda J: J.insert(5, dict(resumed=2)))})      # 切れて続けた走り
baai("nan_hoka", {B: jk(lambda J: rec(J, 0).update(e_L=math.nan, sat=math.inf))})
baai("hajime_chigau", {A: jk(lambda J: J[0]["head"].update(start_sha256="0" * 64))})      # 始めの状態の違いは、注だけ（表に字が無い）
baai("cells", {A: oku(cells=lambda q: [[0, 0]] * 3 + [[3, 0]] * (len(q.s) - 2))})

# ---- 欠け。その走りは complete = false、語は出さない。訳の字も見る
RIYUU = {}


def kakeru(na, kae, riyuu, *n):
    n = n or tuple(kae)
    baai(na, kae, kake(*n))
    RIYUU[na] = (riyuu, n)


kakeru("ho_kake", {B: jk(lambda J: [q for q in J if q.get("rec", {}).get("k") != 2])}, "歩が欠けた")
kakeru("ho_tarinai", {A: jk(lambda J: J[:-2] + J[-1:])}, "歩が欠けた")
kakeru("ran_kake", {B: jk(lambda J: rec(J, 3)["kn"].pop("dual_s") and None)}, "欄が欠けた")
kakeru("nan_M", {A: jk(lambda J: rec(J, 1)["kn"].update(work_s=math.nan))}, "有限でない数")
kakeru("owari_nai", {B: jk(lambda J: J[:-1])}, "done")
kakeru("E_next_nai", {A: jk(lambda J: J[-1].pop("E_next") and None)}, "E_next")
kakeru("s_nai", {A: kw(lambda d: os.remove(d + "/s_002.npz"))}, "ファイルが無い")
kakeru("st_nai", {B: kw(lambda d: os.remove(d + "/st_003.npz"))}, "ファイルが無い")
kakeru("mon_nai", {B: kw(lambda d: os.remove(d + "/gate.jsonl"))}, "gate.jsonl")
kakeru("log_kae", {B: kw(TS.log_kaeru)}, "log の SHA-256")
kakeru("hosuu_36", {B: lambda q: q.h.update(M=4, tau=q.h["T"] / 4)}, "head の M ")
kakeru("koushi_36", {A: hd(N=36, Nc=24)}, "head の N ")
kakeru("nensei_A100", {A: hd(muL=1e-4)}, "head の muL ")
kakeru("kotei_sha", {B: lambda q: q.h["sha256"].update({"kotei980.json": "0" * 64})}, "sha256")
kakeru("namae", {A: hd(name="MA_l_36_1")}, "head の name")
kakeru("area", {A: jk(lambda J: rec(J, 2).update(area=rec(J, 2)["area"] * (1 + 2e-9)))}, "area")
kakeru("tomatta", {A: jk(shinu)}, "で止まった")
kakeru("zenchou", {}, "head の M ", A)      # 格子 48 の本の走りと同じ 1280 歩（B）を読み通す。A は 7 歩のままで欠け
# 測りが何もしなかった：走りの置き場が無い（流していない、を台本は決めない）
kakeru("nai_ryouhou", {n: kw(lambda d: os.rename(d, d + ".doko")) for n in (A, B)}, "ファイルが無い：log")
kakeru("nai_katahou", {B: kw(lambda d: os.rename(d, d + ".doko"))}, "ファイルが無い：log")
baai("kake_to_FAIL", {B: jk(lambda J: J[:-1]), A: BAAI["sen4"][0][A]}, {**kake(B), A: ("4", *FAIL, True)})

# ---- 版（hyou）と設定（ten）の照らし。INVALID が died より先
SOTO = "INVALID（この組の走りではない"
TERASU = {}


def mon_terasu(na, kae, *n):
    n = n or tuple(kae)
    baai(na, kae, kake(*n))
    TERASU[na] = n


mon_terasu("ten_64", {A: hd(ten=64)})
mon_terasu("ten_nai", {B: lambda q: q.h.pop("ten")})
mon_terasu("ten_ji", {B: hd(ten="256")})
mon_terasu("ten_died", {A: ryou(hd(ten=64), jk(shinu))})
mon_terasu("hyou_mae", {B: hd(hyou=TS.HYOU_SM)})
mon_terasu("hyou_nai", {A: lambda q: q.h.pop("hyou")})
mon_terasu("hyou_died", {B: ryou(hd(hyou=TS.HYOU_SM), jk(shinu))})
mon_terasu("ten_hyou_died", {A: ryou(hd(ten=64, hyou=TS.HYOU_SM), jk(shinu))})
baai("ten_to_FAIL", {A: hd(ten=64), B: oku(s=lambda q: [-1.5e-3 * V(q), 1.5e-3 * V(q)] + [0.] * (len(q.s) - 2))}, {**kake(A), B: ("4", *FAIL, True)})
TERASU["ten_to_FAIL"] = (A,)
baai("ten_to_died", {A: hd(ten=64), B: jk(shinu)}, kake(A, B))
TERASU["ten_to_died"] = (A,)
TS.BAAI.update({na: (v[0], v[1], {}) for na, v in BAAI.items()})


def sen_te(q):
    """線 1〜4 の worst の手の数"""
    n_ = len(q.Phi)
    d, Vk, R, S, w = [q.d(n) for n in range(n_)], [q.mae(k + 1) for k in range(n_)], 0., 0., {k: -1e9 for k in ("1", "1a", "2", "3", "4")}
    for n in range(n_):
        Kn = K(q, n); R += d[n] + q.s[n]; S += max(q.s[n], 0)
        for k, x in (("1", d[n] + q.s[n] - q.Phi[n] - Kn), ("1a", d[n] - Kn), ("2", R - Vk[n] / 1000), ("3", -Vk[n] / 100 - R), ("4", S - Vk[n] / 1000)):
            w[k] = max(w[k], x)
    return w


def main(moto, kotei, hyou, oki):
    oki = os.path.abspath(oki); kotei, hyou = map(os.path.abspath, (kotei, hyou))
    assert not os.path.exists(oki), "空の置き場を渡す"
    ki = oki + "/ki"; ops = ki + "/tools/ops"; doc = ki + "/design/checks/980_yomi_b"
    os.makedirs(ops); os.makedirs(doc); shutil.copy(HERE + "/" + NAMAE, doc)
    open(ops + "/open_gate.py", "w").write(NISE_MON)
    yurusu = lambda *g: (json.dump([[HAN, x] if isinstance(x, str) else x for x in g], open(ops + "/yurushi.json", "w")), open(ops + "/kiroku.txt", "w").close())
    s = importlib.util.spec_from_file_location("yomi_b_utsushi", doc + "/" + NAMAE); Y = importlib.util.module_from_spec(s); s.loader.exec_module(Y)
    # ---- 偽物が使われている事を、先に確かめる
    yurusu(); f = Y.mon()
    ok = f.__code__.co_filename == ops + "/open_gate.py" and f.__globals__.get("NISE") is True and Y.ROOT == ki
    try:
        subprocess.run(["git", "--version"]); ok = False
    except OSError:
        pass
    miru("偽の門が使われ、git は呼べない", ok)
    if not ok:
        sys.exit("本物の門に届き得る：流さない")
    TS.moto(os.path.abspath(moto)); hs = hashlib.sha256(open(hyou, "rb").read()).hexdigest()
    hiraita, kiku = [], [False]

    def hook(ev, a):
        if kiku[0] and ev in ("open", "os.listdir", "os.scandir") and a and isinstance(a[0], (str, bytes)):
            hiraita.append(os.fsdecode(a[0]))
    sys.addaudithook(hook)

    def yomu(dan1, out, hy=hyou):
        hiraita.clear(); kiku[0] = True
        try:
            Y.main(dan1, os.path.dirname(dan1) + "/kotei980.json", hy, out)
        finally:
            kiku[0] = False
        return json.load(open(out)), json.load(open(out + ".shousai.json"))
    yurusu(G3); yomanai = []
    kara = lambda d: all(v == {"pass": None, "worst": None} for v in d["lines"].values()) and d["F"] is d["ident_dn_max"] is d["p_RA_max"] is d["p_nominalR_max"] is None
    for na, (_, kitai, kami) in BAAI.items():
        G = TS.tsukuru(na, hs, kotei, oki); o, sai = yomu(f"{oki}/{na}/dan1", f"{oki}/{na}/out.json"); w = []
        if sorted(o["runs"]) != sorted((A, B)) or list(o["sheets"]) != ["MA48"]:
            w.append("走りの名・紙の名")
        yomanai += [x for x in hiraita if x.startswith(f"{oki}/{na}/dan1") and x[len(f"{oki}/{na}/dan1/"):].split("/")[0] not in (A, B)]
        sh = o["sheets"]["MA48"]; note = sh["note"]
        if not ("段 3 の 2 本だけの読み" in note or "語を出さない" in note):
            w.append("段の字")
        if any(x in json.dumps([o, sai], ensure_ascii=False) for x in ("事後", "段 1", "段 2")):
            w.append("段 1・2 の字が在る")
        for n, q in o["runs"].items():
            sen, gy, go, comp = kitai.get(n, ("", None, None, True)); L = q["lines"]
            if q["complete"] != comp or (sai[n]["row"], sai[n]["word"]) != (gy, go):
                w.append(f"{n}：complete {q['complete']} 行 {sai[n]['row']} 語 {sai[n]['word']}")
            if not comp:
                iv = n in TERASU.get(na, ()); y = (sai[n]["wake"] or [""])[0]
                if not kara(q) or y.startswith(SOTO) != iv or (iv and ("で止まった" in y or ("ten が" in y) != ("ten" in na) or ("hyou が" in y) != ("hyou" in na))):
                    w.append(f"{n}：欠け・INVALID の形 {y}")
                continue
            if {x for x, v in L.items() if v["pass"] is False} != set(sen.split()) or {x for x, v in L.items() if v["pass"] is None} != {"5", "6", "7", "8"}:
                w.append(f"{n}：線 {[x for x, v in L.items() if v['pass'] is False]}")
            if any((v["worst"] <= 0) != v["pass"] for v in L.values() if v["pass"] is not None):
                w.append(f"{n}：worst の符号")
            steps = len(G[n].Phi); TS.M = steps; t = sen_te(G[n]); TS.M = 4; haba = 2e-16 * max(1, steps / 4)
            w += [f"{n}：線 {x} の値 {L[x]['worst']} {t[x]}" for x in t if abs(t[x] - L[x]["worst"]) > haba]
            if abs(q["ident_dn_max"] - max(abs(v) for v in G[n].yohaku)) > haba or q["F"] is not None or q["p_RA_max"] is not None:
                w.append(f"{n}：恒等式・F")
        if (sh["row"], sh["word"]) != tuple(kami):
            w.append(f"紙：行 {sh['row']} 語 {sh['word']}")
        if kami == (None, None) and all(q["complete"] for q in o["runs"].values()) and "語はまだ出ない" not in note:
            w.append("「語はまだ出ない」が無い")
        if ("FAIL → 未達" in note) != (na == "tomatta" or na == "ten_to_died"):
            w.append("止まった走りの、行 2 の字")
        if na in RIYUU:
            riyuu, ns = RIYUU[na]
            if not all(riyuu in sai[n]["wake"][0] for n in ns):
                w.append(f"欠けの訳 {[sai[n]['wake'] for n in ns]}")
        if na == "cells" and "替わった歩：3" not in note:
            w.append("cells の字")
        if na == "hajime_chigau" and "始めの曲線が" not in note:
            w.append("始めの曲線の注")
        miru("場合 " + na, not w, "／".join(w))
        if na != "zenbu":
            shutil.rmtree(f"{oki}/{na}")
    miru("読まない走り（段 1・2、S、格子 60）を、開いても一覧しても いない", not yomanai and all(os.path.exists(f"{oki}/zenbu/dan1/{x}/log") for x in TS.HOKA), str(yomanai[:3]))
    # ---- 表の食い違い、門
    yurusu(G3); h2 = oki + "/hyou2.md"; open(h2, "wb").write(open(hyou, "rb").read() + b"\n"); o, _ = yomu(oki + "/zenbu/dan1", oki + "/o_hyou.json", h2)
    miru("表の字が 1 字違う：全部 hyou_ok = false、語なし", all(not q["hyou_ok"] and not q["complete"] and kara(q) for q in o["runs"].values()) and o["sheets"]["MA48"]["word"] is None and "語を出さない" in o["sheets"]["MA48"]["note"])
    d = oki + "/zenbu/dan1/"; kiroku = ops + "/kiroku.txt"
    yurusu(G3); yomu(d[:-1], oki + "/o_mon.json"); i = [j for j, x in enumerate(hiraita) if x == kiroku]; j = [j for j, x in enumerate(hiraita) if x.startswith((d[:-1], hyou, oki + "/zenbu/kotei"))]
    miru("門が先：聞くのは新しい表の版と段 3 の組の 1 つだけで、走り・表・数の紙を開く前", len(i) == 1 and len(j) > 0 and max(i) < min(j) and open(kiroku).read() == f"{HAN} {G3}\n")
    for na, g in (("前の表の版と、ほかの段・名の違う許しだけ", MAE), ("許しが無い", [])):
        yurusu(*g); p = oki + "/o_nashi.json"
        try:
            yomu(d[:-1], p); t = False
        except SystemExit:
            t = True
        miru(na + "：何も開かず、出力も無い", t and not any(x.startswith((d[:-1], hyou)) for x in hiraita) and not os.path.exists(p))
    yurusu(G3); k2 = oki + "/zenbu/kotei980.json"
    c = lambda *a: subprocess.run([sys.executable, "-I", "-B", doc + "/" + NAMAE, *a], capture_output=True, text=True)
    q = c(d[:-1], k2, hyou, oki + "/o_cli.json")
    miru("命令で流しても同じ出力。画面は written だけ", q.returncode == 0 and q.stdout == "written\n" and json.load(open(oki + "/o_cli.json")) == json.load(open(oki + "/o_mon.json")))
    yurusu(); q = c(d[:-1], k2, hyou, oki + "/o_cli2.json"); miru("命令、許し無し：符号 1", q.returncode == 1 and not os.path.exists(oki + "/o_cli2.json"))
    print(f"合う {len(OK)}・外れ {len(NG)}（場合 {len(BAAI)}）"); return 1 if NG else 0


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
