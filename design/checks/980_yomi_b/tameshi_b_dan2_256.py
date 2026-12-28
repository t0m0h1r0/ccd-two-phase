"""読みの台本 yomi_b_dan2_256.py の試し。作った入力と、偽の門だけ。実の走りの物・本物の門・git・網は使わない。
python -I tameshi_b_dan2_256.py <moto> <kotei980.json> <980_LINES_M4_256.md> <空の置き場>
置き場の下に、隔離した木（その写しと、偽の tools/ops/open_gate.py）を作り、偽物が使われている事を先に確かめてから流す。"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["PATH"] = "/nai"                      # git も gh も見つからない形にする
import sys, json, math, shutil, hashlib, subprocess, importlib.util
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tsukuri_b_dan2_256 as TS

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
GM, G3 = "980-M4abc-256-dan2", "980-M4abc-256-dan3"
MAE = [["f3e581bf41e6be8f880993bbf08a49eeed3b9954", x] for x in ("980-S-dan1", "980-S-dan2", "980-M4abc-dan2", "980-M4abc-256-dan2", "980-M4abc-256-dan3")] + [[HAN, x] for x in ("980-M4abc-dan2", "980-S-dan2", "980-M4abc-256-dan1", "980-M4abc-dan3")]      # 前の表の許しと、名の違う許し
OK, NG = [], []


def miru(na, t, to=""):
    (OK if t else NG).append(na)
    print(("合う  " if t else "外れ  ") + na + (f"  {to}" if to else ""), flush=True)


# ---- read145.py（1d9f1128）の area の写し。読みの台本の式と、別の道具（t4.Op）で照らす
def area(c):
    o = TS.MO["Op"](c)
    return .5 * float(o.W @ (o.X * o.Nv).sum(1))


def sen_te(q):
    """線 1〜4 の worst の手の数（MA）"""
    d, V, R, S, w = [q.d(n) for n in range(len(q.Phi))], [q.mae(k + 1) for k in range(len(q.Phi))], 0., 0., {k: -1e9 for k in ("1", "1a", "2", "3", "4")}
    for n in range(len(q.Phi)):
        K = TS.K(q, n); R += d[n] + q.s[n]; S += max(q.s[n], 0)
        for k, x in (("1", d[n] + q.s[n] - q.Phi[n] - K), ("1a", d[n] - K), ("2", R - V[n] / 1000), ("3", -V[n] / 100 - R), ("4", S - V[n] / 1000)): w[k] = max(w[k], x)
    return w


def main(moto, kotei, hyou, oki):
    oki = os.path.abspath(oki); kotei, hyou = map(os.path.abspath, (kotei, hyou))
    assert not os.path.exists(oki), "空の置き場を渡す"
    ki = oki + "/ki"; ops = ki + "/tools/ops"; doc = ki + "/design/checks/980_yomi_b"
    os.makedirs(ops); os.makedirs(doc); shutil.copy(HERE + "/yomi_b_dan2_256.py", doc)
    open(ops + "/open_gate.py", "w").write(NISE_MON)
    yurusu = lambda *g: (json.dump([[HAN, x] if isinstance(x, str) else x for x in g], open(ops + "/yurushi.json", "w")), open(ops + "/kiroku.txt", "w").close())
    s = importlib.util.spec_from_file_location("yomi_b_utsushi", doc + "/yomi_b_dan2_256.py"); Y = importlib.util.module_from_spec(s); s.loader.exec_module(Y)
    # ---- 偽物が使われている事を、先に確かめる
    yurusu(); f = Y.mon()
    ok = f.__code__.co_filename == ops + "/open_gate.py" and f.__globals__.get("NISE") is True and Y.ROOT == ki
    try: subprocess.run(["git", "--version"]); ok = False
    except OSError: pass
    miru("偽の門が使われ、git は呼べない", ok)
    if not ok: sys.exit("本物の門に届き得る：流さない")
    TS.moto(os.path.abspath(moto)); hs = hashlib.sha256(open(hyou, "rb").read()).hexdigest()
    # ---- 道具：曲線の基底、面積の式を、別の台本の道具と照らす
    jet = [[float(Y.KI[a][0]), float(Y.KI[a][1]), 2 * float(Y.KI[a][2])] for a in range(5)]      # 節点での値・1 階・2 階（c_{j-2}..c_{j+2}）
    te = [[1/90, -1/20, 11/60], [2/9, -2/5, 4/15], [8/15, 0, -9/10], [2/9, 2/5, 4/15], [1/90, 1/20, 11/60]]
    miru("基底の節点の値・1 階・2 階が、CCD の記号からの手の数と合う", np.abs(np.array(jet) - te).max() < 1e-14)
    c = TS.marui(.5 + .5j, yama=.05, m=2)
    miru("面積の式が、read145.py（1d9f1128）の area と合う", abs(Y.menseki(c) / area(c) - 1) < 5e-14)
    # ---- 開いた物の記録
    hiraita, kiku = [], [False]
    def hook(ev, a):
        if kiku[0] and ev in ("open", "os.listdir", "os.scandir") and a and isinstance(a[0], (str, bytes)): hiraita.append(os.fsdecode(a[0]))
    sys.addaudithook(hook)
    def yomu(dan1, out, hy=hyou):
        hiraita.clear(); kiku[0] = True
        try: Y.main(dan1, os.path.dirname(dan1) + "/kotei980.json", hy, out)
        finally: kiku[0] = False
        return json.load(open(out)), json.load(open(out + ".shousai.json"))
    # ---- 場合ごと
    yurusu(GM, G3); yomanai = []; kake = lambda d: all(v == {"pass": None, "worst": None} for v in d["lines"].values()) and d["F"] is d["ident_dn_max"] is d["p_RA_max"] is d["p_nominalR_max"] is None
    aru = {"MA": {"1", "1a", "2", "3", "4"}}
    HK, SOTO = {"hyou_head", "hyou_mae", "hyou_nai", "hyou_died", "ten_hyou_died"}, "INVALID（この組の走りではない"
    for na, (_, kitai, ka) in TS.BAAI.items():
        G = TS.tsukuru(na, hs, kotei, oki); o, sai = yomu(f"{oki}/{na}/dan1", f"{oki}/{na}/out.json"); w = []
        if sorted(o["runs"]) != sorted(TS.NA_M) or list(o["sheets"]) != ["MA", "MA48"]: w.append("走りの名・紙の名")
        yomanai += [x for x in hiraita if x.startswith(f"{oki}/{na}/dan1") and x[len(f"{oki}/{na}/dan1/"):].split("/")[0] not in TS.NA_M]
        note = o["sheets"]["MA"]["note"] + "／" + o["sheets"]["MA48"]["note"]
        if not all(f"段 {k} の {m} 本だけの読み" in q["note"] or "語を出さない" in q["note"] for k, m, q in ((2, 8, o["sheets"]["MA"]), (3, 2, o["sheets"]["MA48"]))): w.append("段の字")
        if "事後" in json.dumps([o, sai], ensure_ascii=False): w.append("「事後」の字が在る")
        for n, q in o["runs"].items():
            soto, gy, go, comp = kitai.get(n, ("", None, None, True)); k = "MA"; L = q["lines"]
            if q["complete"] != comp or (sai[n]["row"], sai[n]["word"]) != (gy, go): w.append(f"{n}：complete {q['complete']} 行 {sai[n]['row']} 語 {sai[n]['word']}")
            if not comp:
                if not kake(q) or q["hyou_ok"] != (na not in HK and (na not in ("dir_nai", "log_kire", "nai_48"))): w.append(f"{n}：欠けの形")
                iv = n in TS.TERASU.get(na, ()); y = (sai[n]["wake"] or [""])[0]
                if y.startswith(SOTO) != iv or iv and ("で止まった" in "".join(sai[n]["wake"]) or ("ten が" in y) != ("ten" in na) or ("hyou が" in y) != ("hyou" in na)): w.append(f"{n}：INVALID の訳 {y}")
                continue
            if {x for x, v in L.items() if v["pass"] is False} != set(soto.split()) or {x for x, v in L.items() if v["pass"] is None} != set(L) - aru[k]: w.append(f"{n}：線 {[x for x, v in L.items() if v['pass'] is False]}")
            if any((v["worst"] <= 0) != v["pass"] for v in L.values() if v["pass"] is not None): w.append(f"{n}：worst の符号")
            if k == "MA":
                TS.M = len(G[n].Phi); t = sen_te(G[n]); haba = 2e-16 * max(1, TS.M / 4); TS.M = 4; w += [f"{n}：線 {x} の値 {L[x]['worst']} {t[x]}" for x in t if abs(t[x] - L[x]["worst"]) > haba]
                if abs(q["ident_dn_max"] - max(abs(v) for v in G[n].yohaku)) > haba or q["F"] is not None or q["p_RA_max"] is not None: w.append(f"{n}：恒等式・F")
        for x, v in ka.items():
            q = o["sheets"][x]
            if (q["row"], q["word"]) != tuple(v): w.append(f"紙 {x}：行 {q['row']} 語 {q['word']}")
            if v == (None, None) and all(o["runs"][n]["complete"] for n in TS.KUMI[x]) and "語はまだ出ない" not in q["note"]: w.append(f"紙 {x}：語はまだ出ない、が無い")
        if ("FAIL → 未達" in note) != (na in ("tomatta", "tomatta_C", "tomatta_Cl", "tomatta_48", "ten_to_died", "hajime_died")): w.append("止まった走りの、行 2 の字")
        if na == "ten_to_FAIL" and not (TS.B + " 行 5 未達（線 4 の外）" in note and SOTO in note): w.append("INVALID と FAIL の並び")
        riyuu = {"hosuu_720": "head の M ", "zenchou": "head の M ", "hosuu_24": "head の M ", "koushi_24": "head の N ", "nensei_C1": "head の muH ", "nensei_C_gyaku": "head の muL ", "nensei_A100": "head の muL ", "nensei_C10": "head の muH ", "hosuu_48": "head の M ", "ho_tarinai": "歩が欠けた", "nai_48": "ファイルが無い：log", "hosuu": "head の M ", "tau": "head の tau ", "T": "head の T ", "kotei_sha": "sha256", "kotei_sha_nai": "sha256", "area_kuichigai_S": "歩 2 の記録の area", "area_kuichigai_M": "歩 0 の記録の area", "log_kae": "log の SHA-256", "bussei": "head の rL "}.get(na)
        if riyuu and not all(riyuu in sai[n]["wake"][0] for n in kitai): w.append(f"欠けの訳 {[sai[n]['wake'] for n in kitai]}")
        if na == "cells":
            if "替わった歩：3" not in note: w.append("cells の字")
        miru("場合 " + na, not w, "／".join(w))
        if na != "zenbu": shutil.rmtree(f"{oki}/{na}")
    miru("読まない走り（S、格子 24・60）を、開いても一覧しても いない", not yomanai and all(os.path.exists(f"{oki}/zenbu/dan1/{x}/log") for x in TS.HOKA), str(yomanai[:3]))
    # ---- 表の食い違い、門
    yurusu(GM, G3); h2 = oki + "/hyou2.md"; open(h2, "wb").write(open(hyou, "rb").read() + b"\n"); o, _ = yomu(oki + "/zenbu/dan1", oki + "/o_hyou.json", h2)
    miru("表の字が 1 字違う：全部 hyou_ok = false、語なし", all(not q["hyou_ok"] and not q["complete"] and kake(q) for q in o["runs"].values()) and all(q["word"] is None and "語を出さない" in q["note"] for q in o["sheets"].values()))
    # 表・数の紙・頭の 3 つが互いに同じでも、固定した SHA-256 でなければ INVALID
    G = oki + "/zure"; h3 = hashlib.sha256(open(h2, "rb").read()).hexdigest(); q = json.load(open(kotei)); q["hyou"]["M4"]["v"] = h3; os.makedirs(G); json.dump(q, open(G + "/moto.json", "w")); TS.tsukuru("zenbu", h3, G + "/moto.json", G); o, _ = yomu(G + "/zenbu/dan1", oki + "/o_zure.json", h2)
    miru("表・数の紙・頭が、そろって別の表の SHA-256：全部 hyou_ok = false", all(not q["hyou_ok"] and kake(q) for q in o["runs"].values()))
    d = oki + "/zenbu/dan1/"; mon = ops + "/kiroku.txt"
    yurusu(GM, G3); yomu(d[:-1], oki + "/o_mon.json"); i = [j for j, x in enumerate(hiraita) if x == mon]; j = [j for j, x in enumerate(hiraita) if x.startswith((d[:-1], hyou, oki + "/zenbu/kotei"))]
    miru("門が先：聞くのは新しい表の版と、段 2・段 3 の組の 2 つだけで、走り・表・数の紙を開く前", len(i) == 2 and len(j) > 0 and max(i) < min(j) and open(mon).read() == f"{HAN} {GM}\n{HAN} {G3}\n")
    zen = json.load(open(oki + "/zenbu/out.json"))
    for g, mise, nai in ((GM, "MA", "MA48"), (G3, "MA48", "MA")):
        yurusu(g); o, _ = yomu(d[:-1], oki + "/o_kata.json"); a = {x[len(d):].split("/")[0] for x in hiraita if x.startswith(d)}
        miru(f"許しが {g} だけ：ほかの段は開かず、許された段の出力は、両方の時と同じ", a == set(TS.KUMI[mise]) and o["runs"] == {n: zen["runs"][n] for n in o["runs"]} and set(o["runs"]) == a and o["sheets"][mise] == zen["sheets"][mise] and "許しが無い" in o["sheets"][nai]["note"])
    yurusu(*MAE); p = oki + "/o_mae.json"
    try: yomu(d[:-1], p); t = False
    except SystemExit: t = True
    miru("前の表の許しと、名の違う許しだけ：何も開かず、出力も無い", t and not any(x.startswith((d[:-1], hyou)) for x in hiraita) and not os.path.exists(p))
    yurusu(); p = oki + "/o_nashi.json"
    try: yomu(d[:-1], p); t = False
    except SystemExit: t = True
    miru("許しが無い：何も開かず、出力も無い", t and not any(x.startswith(d[:-1]) for x in hiraita) and not os.path.exists(p))
    yurusu(GM, G3); kotei = oki + "/zenbu/kotei980.json"; c = lambda *a: subprocess.run([sys.executable, "-I", doc + "/yomi_b_dan2_256.py", *a], capture_output=True, text=True); q = c(d[:-1], kotei, hyou, oki + "/o_cli.json")
    miru("命令で流しても同じ出力。画面は written だけ", q.returncode == 0 and q.stdout == "written\n" and json.load(open(oki + "/o_cli.json")) == json.load(open(oki + "/zenbu/out.json")))
    yurusu(); q = c(d[:-1], kotei, hyou, oki + "/o_cli2.json"); miru("命令、許し無し：符号 1", q.returncode == 1 and not os.path.exists(oki + "/o_cli2.json"))
    print(f"合う {len(OK)}・外れ {len(NG)}（場合 {len(TS.BAAI)}）"); return 1 if NG else 0


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
