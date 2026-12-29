"""読みの台本 yomi_md_b.py の試し。作った入力と、偽の門だけ。実の走りの物・本物の門・git・網は使わない。
python -I tameshi_md_b.py <moto> <kotei980.json（36db540）> <980_LINES_M4_d.md（5085c57b）> <空の置き場>
置き場の下に、隔離した木（台本の写しと、偽の tools/ops/open_gate.py）を作り、偽物が使われている事を先に確かめてから流す。
写しは、数の紙の固定の SHA-256（KOTEI_SHA の 1 行）だけを、歩 4 の写しの物に替える。"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["PATH"] = "/nai"                      # git も gh も見つからない形にする
import sys, json, shutil, hashlib, subprocess, importlib.util, re
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tsukuri_md_b as T
TS = T.TS

NISE_MON = '''"""偽の門（試しだけ）。git は呼ばない"""
import json, os
NISE = True
D = os.path.dirname(os.path.abspath(__file__))
def require_open(han, kumi):
    open(D + "/kiroku.txt", "a").write(han + " " + kumi + "\\n")
    if [han, kumi] not in json.load(open(D + "/yurushi.json")):
        raise SystemExit("偽の門：許さない " + kumi)
    return "0" * 40
'''
HAN, KUMI = "5085c57baeff86bb292e09b184e67c7971ea7cf8", "980-M4d-256"
OK, NG = [], []


def miru(na, t, to=""):
    (OK if t else NG).append(na)
    print(("合う  " if t else "外れ  ") + na + (f"  {to}" if to and not t else ""), flush=True)


def sen_te(q):
    """線 1〜4 の worst と V の手の数"""
    d, V, R, S, w = [q.d(n) for n in range(T.M)], [q.mae(k + 1) for k in range(T.M)], 0., 0., {k: -1e9 for k in ("1", "1a", "2", "3", "4")}
    for n in range(T.M):
        K = T.K(q, n); R += d[n] + q.s[n]; S += max(q.s[n], 0)
        for k, x in (("1", d[n] + q.s[n] - q.Phi[n] - K), ("1a", d[n] - K), ("2", R - V[n] / 1000), ("3", -V[n] / 100 - R), ("4", S - V[n] / 1000)):
            w[k] = max(w[k], x)
    return w, V[-1]


def main(moto, kotei, hyou, oki, kowashi=None):
    oki = os.path.abspath(oki); kotei, hyou = map(os.path.abspath, (kotei, hyou))
    assert not os.path.exists(oki), "空の置き場を渡す"
    ki = oki + "/ki"; ops = ki + "/tools/ops"; doc = ki + "/design/checks/980_md_yomi_b"
    os.makedirs(ops); os.makedirs(doc)
    TS.moto(os.path.abspath(moto))
    os.makedirs(oki + "/mae")
    ks, _ = TS.kotei_utsushi(kotei, oki + "/mae/kotei980.json", T=T.M * TS.TAU)
    src = open(HERE + "/yomi_md_b.py", encoding="utf-8").read()
    src, n = re.subn(r'KOTEI_SHA = "[0-9a-f]{64}"', f'KOTEI_SHA = "{ks}"', src); assert n == 1
    if kowashi:                                  # 効く事を見る：台本の写しをわざと壊す
        a, b = kowashi; assert src.count(a) == 1, a; src = src.replace(a, b)
    daihon = doc + "/yomi_md_b.py"
    open(daihon, "w", encoding="utf-8").write(src)
    open(ops + "/open_gate.py", "w").write(NISE_MON)
    yurusu = lambda *g: (json.dump([list(x) for x in g], open(ops + "/yurushi.json", "w")), open(ops + "/kiroku.txt", "w").close())
    s = importlib.util.spec_from_file_location("yomi_md_b_utsushi", daihon); Y = importlib.util.module_from_spec(s); s.loader.exec_module(Y)
    yurusu(); f = Y.mon()
    ok = f.__code__.co_filename == ops + "/open_gate.py" and f.__globals__.get("NISE") is True and Y.ROOT == ki
    try: subprocess.run(["git", "--version"]); ok = False
    except OSError: pass
    miru("偽の門が使われ、git は呼べない", ok)
    if not ok: sys.exit("本物の門に届き得る：流さない")
    hiraita, kiku = [], [False]
    def hook(ev, a):
        if kiku[0] and ev in ("open", "os.listdir", "os.scandir") and a and isinstance(a[0], (str, bytes)): hiraita.append(os.fsdecode(a[0]))
    sys.addaudithook(hook)
    def yomu(na, out, kz=None, hy=hyou):
        hiraita.clear(); kiku[0] = True
        try: Y.main(f"{oki}/{na}/hon", kz or f"{oki}/{na}/kotei980.json", hy, out)
        finally: kiku[0] = False
        return json.load(open(out)), json.load(open(out + ".shousai.json"))
    yurusu((HAN, KUMI)); yomanai = []
    for na, (_, ki_, kami) in T.BAAI.items():
        G = T.tsukuru(na, kotei, oki)
        try:
            o, sai = yomu(na, f"{oki}/{na}/out.json")
        except Exception as e:
            miru("場合 " + na, False, repr(e)); continue
        w = []
        yomanai += [x for x in hiraita if x.startswith(f"{oki}/{na}/hon/") and x[len(f"{oki}/{na}/hon/"):].split("/")[0] not in T.NA]
        for n, q in o["runs"].items():
            fuda, row, soto = ki_.get(n, ("線の内", None, ""))
            if (q["fuda"], q["row"]) != (fuda, row): w.append(f"{n}：札 {q['fuda']} 行 {q['row']} {sai[n]['wake']}")
            out_ = {x for x, v in q["lines"].items() if v["pass"] is False}
            if q["complete"]:
                if out_ != set(soto.split()) and (fuda != "判定不能" or soto): w.append(f"{n}：外の線 {sorted(out_)}")
                if {x for x, v in q["lines"].items() if v["pass"] is None} != {"5", "6", "7", "8"}: w.append(f"{n}：線の無い欄")
                if na not in ("work_otosu", "work_gyaku", "area_uchi"):
                    t, v = sen_te(G[n])
                    w += [f"{n}：線 {x} {q['lines'][x]['worst']} {t[x]}" for x in t if abs(t[x] - q["lines"][x]["worst"]) > 3e-16]
                    if abs(q["ident_dn_max"] - max(abs(y) for y in G[n].yohaku)) > 3e-16: w.append(f"{n}：両辺の差 {q['ident_dn_max']}")
                    if abs(sai[n]["V"] - v) > 3e-16: w.append(f"{n}：V")
            elif out_ or q["ident_dn_max"] is not None: w.append(f"{n}：読み切らないのに値が在る")
        s_ = o["sheets"]["MD"]
        if (s_["row"], s_["word"]) != kami: w.append(f"紙：行 {s_['row']} 語 {s_['word']}")
        nt = s_["note"]
        if na in ("work_otosu", "work_gyaku") and not o["runs"][T.A]["ident_dn_max"] > .002: w.append("両辺が合ってしまう")
        if na == "zenbu" and "条件付きか達成済みか" not in nt: w.append("人が付ける字")
        if na.startswith("set_") and fuda_nai(nt): w.append("違う欄が並ばない")
        if na == "nan_hi" and "並べるだけ" not in nt: w.append("比の欄が並ばない")
        if na.startswith("hassan_") and "発散" not in nt: w.append("発散の字")
        if na in ("kire_koe", "kake_koe", "ten_koe") and "超え（参考。札も語も替えない）：線 " not in nt: w.append("超えが並ばない")
        if na == "ryouhou_nai" and "2 本とも記録が無い" not in nt: w.append("流していないの字")
        if na == "cells" and "替わった歩：3" not in nt: w.append("cells の字")
        if na.startswith(("ten_", "hyou_")) and ("で止まった" in nt or "INVALID（この組の走りではない" not in nt): w.append("INVALID の字")
        miru("場合 " + na, not w, "／".join(w))
        if na != "zenbu": shutil.rmtree(f"{oki}/{na}")
    miru("読まない走り（道具・a〜c・位置 2）を開かない", not yomanai, str(yomanai[:3]))
    d = f"{oki}/zenbu/hon/"; mon = ops + "/kiroku.txt"
    yurusu((HAN, KUMI)); yomu("zenbu", oki + "/o_mon.json")
    i = [j for j, x in enumerate(hiraita) if x == mon]; j = [j for j, x in enumerate(hiraita) if x.startswith((d, hyou, oki + "/zenbu/kotei"))]
    miru("門が先：聞くのは d の表の版と 980-M4d-256 の 1 組で、走り・表・数の紙を開く前", bool(i and j) and max(i) < min(j) and open(mon).read() == f"{HAN} {KUMI}\n")
    for na, g in (("許しが無い", []), ("a〜c の許し・名や版の違う許しだけ", [("cda161667c80a5208f7cf85c57c653155624541b", "980-M4abc-256-dan2"), ("cda161667c80a5208f7cf85c57c653155624541b", KUMI), (HAN, "980-M4abc-256-dan2"), (HAN, "980-M4d-256-dan2")])):
        yurusu(*g); p = oki + "/o_x.json"
        try: yomu("zenbu", p); t = False
        except SystemExit: t = True
        miru(na + "：何も開かず、出力も無い", t and not any(x.startswith((d, hyou)) for x in hiraita) and not os.path.exists(p))
    yurusu((HAN, KUMI)); h2 = oki + "/hyou2.md"; open(h2, "wb").write(open(hyou, "rb").read() + b"\n")
    for na, a in (("表の字が 1 字違う", dict(hy=h2)), ("数の紙が固定の版でない", dict(kz=kotei))):
        p = oki + "/o_y.json"
        try: yomu("zenbu", p, **a); t = False
        except SystemExit: t = True
        miru(na + "：走りを開かず止まる", t and not any(x.startswith(d) for x in hiraita) and not os.path.exists(p))
    yurusu((HAN, KUMI)); c = lambda *a: subprocess.run([sys.executable, "-I", daihon, *a], capture_output=True, text=True)
    q = c(d[:-1], oki + "/zenbu/kotei980.json", hyou, oki + "/o_cli.json")
    miru("命令で流しても同じ出力。画面は written だけ", q.returncode == 0 and q.stdout == "written\n" and json.load(open(oki + "/o_cli.json")) == json.load(open(oki + "/zenbu/out.json")), q.stderr[-300:])
    yurusu(); q = c(d[:-1], oki + "/zenbu/kotei980.json", hyou, oki + "/o_cli2.json")
    miru("命令、許し無し：符号 1", q.returncode == 1 and not os.path.exists(oki + "/o_cli2.json"))
    print(f"合う {len(OK)}・外れ {len(NG)}（場合 {len(T.BAAI)}）"); return 1 if NG else 0


def fuda_nai(nt):
    return "頭の設定" not in nt


KOWASHI = {      # 壊した写し。試しが外れを出す事を見る
    "end_V": ('o["V"].append(Vk)', 'o["V"].append(Vk); o["V"][:] = [Vk] * len(o["V"])'),
    "ten_minai": ("if hs and not (s.hyou_ok and ten_ok):", "if hs and not s.hyou_ok:"),
    "chigai_fail": ('q.fuda == "FAIL" and not q.chigai', 'q.fuda == "FAIL"'),
    "kowareta_minai": ('for i, l in bad for m in kowareta_hiyuugen(l)', 'for i, l in bad for m in []'),
    "died_saki": ("if hs and not (s.hyou_ok and ten_ok):", 'if hs and not (s.hyou_ok and ten_ok) and not any("died" in q for q in L):'),
    "fu_minai": ('("負の仕事の和", "fu_no_shigoto")', '("負の仕事の和", "sumPhi")'),
}

if __name__ == "__main__":
    k = sys.argv[5] if len(sys.argv) > 5 else None
    sys.exit(main(*sys.argv[1:5], KOWASHI[k] if k else None))
