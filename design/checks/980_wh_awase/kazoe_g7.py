"""#980：G7（P・Pε・Pμ の 14 本）の突き合わせの作り物の入力の、全部の組（746）に見張りを当て、きれいな組の a・b の割れを数える。
  python -I -B kazoe_g7.py [N]      N を書くと、始めの N 組と照らし用の 3 組だけの試し（判定はしない）。書くのは、この横の out/（終わりに消す）と kazoe_g7.json だけ（試しは json も書かない）。
作り・読ませ・比べは f0b28249 の 980_g7d2_awase2/ の台本の字を使い、足し方は kazoe_tomo.py の頭。1 組ごとに、作る → 元の形と完成した形を a・b に読ませる → 見張る → 消す。
a と b は同じ名の部品を書き換えるので、1 つずつ別の過程（この台本の「ko a W」「ko b W」）に置く。
終わりの値：0 満ちた、1 満たしていない、2 完成させた無傷がきれいにならず始めない、3 自己の照らしの外れ。"""
import sys, os, json, math, time, shutil, atexit, collections, resource, subprocess, traceback
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import kazoe_tomo as T

DAIHON, KEKKA = "f0b28249c3b3d7ba58a976f8a109ea80a4c7e14e", "657a0ae80209fee17c5d53cdbbcff60ffeb194b6"      # 突き合わせの台本と、その結果
A, B, A1 = "b4f7e1e65b65ec5ca7ab9bf6a924d822538df306", "da29840ceb2846487a37934b4fe5b717e00ccadc", "791bedceef2a6ce7de33dc721487521ea79ec13e"      # 読む台本 a・b、a の段 1
YV = "1ac5b3661cbaa6545c041132f07030537a9f6276"      # 走りの版
AW = "design/checks/980_g7d2_awase2"
GO = ("G7", "riyuu", "juuyon", "hajimenai", "tomeru", "han", "atama")
OUT, W = HERE + "/out", HERE + "/out/g7"


# ==================== 子：1 本の台本に、言われた組を読ませる ====================
class Semai(dict):
    """4 つまでの覚え（無しの走りの点は大きい）"""
    def __setitem__(s, k, v):
        while len(s) >= 4:
            s.pop(next(iter(s)))
        super().__setitem__(k, v)


def ko(which, w):
    kotae = os.fdopen(os.dup(1), "w", encoding="utf-8")
    os.dup2(2, 1)
    f = f"{w}/awase2/{AW}/nagasu.py"
    s = open(f, encoding="utf-8").read()
    kire, na = "\none = a_runner() if which", "cells0, cc, NA, DC = DG.cells, {}, {}, {}"
    assert s.count(kire) == 1 and s.count(na) == 1
    s = s[:s.index(kire)]
    assert s.count('"nise_"') == 3
    s = s.replace('"nise_"', "NISE").replace(na, "cells0, cc, NA, DC = DG.cells, {}, SEMAI(), {}")
    sys.argv = [f, which, w]
    yomu = {}
    for t, nise in (("moto", "nise_"), ("kan", "")):
        g = {"__name__": "nagasu_" + t, "__file__": f, "NISE": nise, "SEMAI": Semai}
        exec(compile(s, f, "exec"), g)
        yomu[t] = g[which + "_runner"]()
        g["W"] = f"{w}/{t}"      # 読む入力の置き場
    # 替えの無い走りの log は、1 度だけ読む（同じ中身。oboe = 偽なら毎回読む）
    M, na = ((__import__("yomu_g7d2a"), "Kiroku") if which == "a" else (__import__("yomi"), "read_log"))
    moto, memo, oboe = getattr(M, na), {}, [True]

    def yomu1(p):
        q = os.path.realpath(p)
        if not oboe[0] or "/in/_moto/" not in q:
            return moto(p)
        if q not in memo:
            memo[q] = moto(p)
        return memo[q]
    setattr(M, na, yomu1)
    for l in sys.stdin:
        c = json.loads(l)
        oboe[0] = c["oboe"]
        try:
            r = yomu[c["t"]](c)
        except BaseException as e:
            r = dict(reigai=type(e).__name__ + ": " + str(e)[:200], tb=traceback.format_exc()[-600:])
        kotae.write(json.dumps(r, ensure_ascii=False, default=str) + "\n")
        kotae.flush()


if len(sys.argv) > 1 and sys.argv[1] == "ko":
    ko(sys.argv[2], sys.argv[3])
    sys.exit(0)

# ==================== 親：版を取り出す ====================
T0 = time.time()
TAMESHI = int(sys.argv[1]) if len(sys.argv) > 1 else None
_g = resource.getrlimit(resource.RLIMIT_AS)[1]
_g = 4 << 30 if _g == resource.RLIM_INFINITY else min(4 << 30, _g)
resource.setrlimit(resource.RLIMIT_AS, (_g, _g))      # 子も同じ上限を受け継ぐ
np.seterr(all="ignore")
if os.path.basename(HERE) != "980_wh_awase":
    raise SystemExit("止まる：置き場の名が違う")
if os.path.islink(OUT) or (os.path.exists(OUT) and os.listdir(OUT)):
    raise SystemExit("止まる：out が空でない（kazoe_wh.py か awase_wh.py が流れているか、前の回が切れた。中身を見てから手で消す）")
os.makedirs(W + "/tmp")
atexit.register(shutil.rmtree, OUT, True)
os.environ.update(TMPDIR=W + "/tmp", GIT_DIR=T.git("rev-parse", "--absolute-git-dir").decode().strip(), GIT_ALLOW_PROTOCOL="none", GIT_TERMINAL_PROMPT="0", GIT_NO_LAZY_FETCH="1", GIT_OPTIONAL_LOCKS="0")
for d, v, p in (("a", A, ["design/checks/980_g7d2_yomi_a", "tools/ops", "crest/step"]), ("a", A1, ["design/checks/980_g7_yomi_a"]), ("b", B, ["design/checks/980_g7d2_yomi_b", "tools/ops", "crest/step"]), ("awase2", DAIHON, [AW])):
    os.makedirs(f"{W}/{d}", exist_ok=True)
    subprocess.run(["tar", "-x", "-C", f"{W}/{d}"], input=T.git("archive", "--format=tar", v, "--", *p), check=True)
with open(W + "/cases.json", "w") as f:
    f.write("[]")
for t in ("moto", "kan"):
    os.makedirs(f"{W}/{t}/in")

# ==================== 作り物の作り手と、場合の全部 ====================
s = open(f"{W}/awase2/{AW}/tsukuru_awase.py", encoding="utf-8").read().rstrip()
assert s.endswith("\n\n\nmain()")
TS = {"__name__": "tsukuru_awase", "__file__": f"{W}/awase2/{AW}/tsukuru_awase.py"}
argv, sys.argv = sys.argv, [TS["__file__"], W]
exec(compile(s[:-len("main()")], "tsukuru_awase.py", "exec"), TS)
sys.argv = argv
yomi, tsukuru = TS["yomi"], TS["tsukuru"]
TS["sakai"](); TS["han"](); TS["hashiri_no_katachi"]()
sys.path.insert(0, f"{W}/awase2/{AW}")
import sai_bamen, dan1_ten_hyou
sai_bamen.sai(TS["add"], TS["ins"], TS["post_two_heads"], TS["E0"], yomi)
dan1_ten_hyou.tasu(TS["add"], TS["post_two_heads"], TS["E0"], yomi)
CASES = [("b:" + c[0], c[2]) for c in tsukuru.cases()] + [(n, ch) for n, _, ch in TS["NEW"]]
CASES = [(f"c{i:03d}", n, ch) for i, (n, ch) in enumerate(CASES)]
NA14 = yomi.DAN[1] + yomi.DAN[2]
MOTO, KAN = W + "/moto/in", W + "/kan/in"
MK = TS["Maker"](MOTO, "nise_", TS["dkyoku"].Dkyoku(yomi.REPO))
MH = T.mihari()
BAN = T.ban_of(MH, YV)

# ==================== 完成させる ====================
LIM = dict(curve=2.6e-14, solve=1e-11, theta=3e-11, map=8.9e-16)      # 元の作り物の停止の線
NOZOKU = {"surf_U", "umax_L", "dumax_L", "dumax_H", "cells", "dsurf", "bad_w", "E_step", "stop", "kn"}      # 元の作り手が書く欄：無ければ崩し
NOZOKU_KN = {"before_U", "after_U", "work_s_U", "work_e_U", "n_pts", "n_curve", "sg", "mu", "dA", "L0", "L1", "dual_s", "dual_e"}
NOZOKU_STOP = {"curve", "solve", "theta", "map", "curve_it"}
STM, ND = {}, {}


def conv(q, v, li):
    """停止の線と、その相手の値を、線との比を保って式の線に移す。丁度・すぐ上は、丁度・すぐ上のまま"""
    if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
        return v
    if v == LIM[q]:
        return li[q]
    if v == math.nextafter(LIM[q], math.inf):
        return math.nextafter(li[q], math.inf)
    return v/LIM[q]*li[q]


def wakeru(c, n):
    """終わりに飛ぶ c セルを、1 歩 N/8 セル以上の数歩に分ける"""
    q = math.ceil(c/{24: 5, 36: 7}[n])
    b, r = divmod(c, q)
    o = [b + 1]*r + [b]*(q - r)
    assert sum(o) == c and min(o) >= n//8
    return o


def kansei(src, dst, name, spec):
    """作り物の走り 1 本 src を、崩しをそのままに、全部の形にして dst に置く。戻り：中身の印"""
    n = int(name.split("_")[2])
    M, nashi = yomi.STEPS[n], yomi.is_nashi(name)
    os.makedirs(dst)
    for f in os.listdir(src):
        if f.startswith("s_"):
            os.link(f"{src}/{f}", f"{dst}/{f}")
    st = spec.get("state", {})
    a, r, shift, c = 0. if nashi else st.get("a", 1e-3), st.get("r", .26), st.get("k", 0), st.get("cross")
    c = tsukuru.CROSS[n] if c is None else c
    mid = MK.state(n, r=r, a=a, k=shift)
    if n not in ND:
        with np.load(mid) as z:
            ND[n] = int(z["y1"].size)
        STM[n] = T.st_moto(f"{W}/st{n}.npz", 2*n//3, 900)
    ino, w, acc, cel = os.stat(mid).st_ino, wakeru(c, n), 0, {}
    for i, j in enumerate(w):      # 歩 k の状態は、重心が j セル出た形。次の歩の始めに j セル戻る
        k = M - len(w) + i
        f = f"{dst}/s_{k:03d}.npz"
        if os.path.exists(f) and os.stat(f).st_ino == ino:
            os.remove(f)
            os.link(MK.state(n, r=r, a=a, k=shift - j, cells=(acc + j, 0)), f)
            cel[k] = acc
        acc += j
    ji = b""
    if os.path.exists(src + "/log"):
        li = T.sen(1/M, n)
        sha0 = None
        if os.path.exists(dst + "/s_000.npz"):
            with np.load(dst + "/s_000.npz") as z:
                sha0 = T.sha(np.asarray(z["c1"]).tobytes())
        with open(src + "/log", encoding="utf-8", newline="") as h:
            L = h.read().split("\n")
        for i, l in enumerate(L):
            try:
                q = json.loads(l)
            except ValueError:
                continue      # 壊れた行・空の行は、そのまま
            if not isinstance(q, dict):
                continue
            h = q.get("head")
            if isinstance(h, dict):
                if isinstance(h.get("name"), str) and h["name"].startswith("nise_"):
                    h["name"] = h["name"][5:]
                h.setdefault("notes", {})
                if sha0:
                    h.setdefault("start_sha256", sha0)
            if isinstance(q.get("lines"), dict):
                q["lines"] = {k: conv(k, v, li) if k in LIM else v for k, v in q["lines"].items()}
            b = q.get("rec")
            if isinstance(b, dict):
                if isinstance(b.get("stop"), dict):
                    b["stop"] = {k: conv(k, v, li) if k in LIM else v for k, v in b["stop"].items()}
                if cel.get(b.get("k")) and b.get("cells") == [shift, 0]:
                    b["cells"] = [shift + cel[b["k"]], 0]
                T.tasu_rec(MH, b, False, True, [900, ND[n]], NOZOKU, NOZOKU_KN, NOZOKU_STOP)
            if "done" in q:
                T.tasu_owari(q)      # E_next は元の作り手が書く：無ければ崩し
            L[i] = json.dumps(q)
        ji = "\n".join(L).encode()
        with open(dst + "/log", "wb") as h:
            h.write(ji)
    T.st_oku(dst, M, STM[n])
    T.mon(dst, M)
    return T.sha(ji + json.dumps([[f, os.stat(f"{dst}/{f}").st_ino] for f in sorted(os.listdir(dst)) if f.startswith("s_")]).encode())


def kumi(d, ch):
    """1 組を、元の形と完成した形で置く。戻り：中身の印"""
    MK.case(d, ch)
    hon = f"{KAN}/{d}/hon"
    os.makedirs(hon)
    sig = []
    for n in NA14:
        if n not in ch:
            os.symlink(os.path.relpath(f"{KAN}/_moto/{n}", hon), f"{hon}/{n}")
        elif ch[n] is not None:
            sig.append([n, kansei(f"{MOTO}/{d}/hon/nise_{n}", f"{hon}/{n}", n, ch[n])])
        else:
            sig.append([n, "無い"])
    return T.sha(json.dumps(sig).encode())


def miharu(d, ch):
    return {n: MUKIZU[n] if n not in ch else MH.miru(f"{KAN}/{d}/hon/{n}", n, BAN) for n in NA14}


def kesu(d):
    assert d and "/" not in d and not d.startswith("_")
    for t in (MOTO, KAN):
        shutil.rmtree(f"{t}/{d}")


print(f"# 1. 無傷の 14 本を作って完成させる（{time.time() - T0:.0f} 秒）", flush=True)
MUKIZU = {}
for n in NA14:
    MK.run(f"{MOTO}/_moto/nise_{n}", n, {})
    kansei(f"{MOTO}/_moto/nise_{n}", f"{KAN}/_moto/{n}", n, {})
    MUKIZU[n] = MH.miru(f"{KAN}/_moto/{n}", n, BAN)
    T.jiko(f"完成させた無傷の {n} がきれい", not MUKIZU[n], f"項 {sorted(MUKIZU[n])}")
if any(MUKIZU.values()):
    print("手がかり（項 1）：", T.ban_no_kizu(MH, BAN, dict(MK.han)))
    n = next(x for x in NA14 if MUKIZU[x])
    print(f"手がかり（項 2・3、{n}。kn の余りに U と _U の 6 つが出るのは、流れの在る走りでは正しい）：", T.kizu(MH, f"{KAN}/_moto/{n}", n))
    sys.exit(2)
han = [x for f in T.KAKUSU for x in ("--sha", f"{f}={BAN.sha(f)}")]


def main_to_kuraberu(d, ch, what):
    c, got = T.main_ni_kiku(MH, ["--kumi", "G7", "--oki", f"{KAN}/{d}", "--ban", YV, "--repo", T.TOP, *han])
    want = {n: ",".join(map(str, sorted(v))) or "きれい" for n, v in miharu(d, ch).items()}
    T.jiko(f"見張りの main の答えと同じ（{what}）", got == want and c == (4 if set(want.values()) != {"きれい"} else 0), f"符号 {c}、違い {[(n, got.get(n), v) for n, v in want.items() if got.get(n) != v]}")


kumi("shiken0", {})
main_to_kuraberu("shiken0", {}, "無傷")
kesu("shiken0")
for n in ("PS_l_24_1", "PS_h_36_1"):
    kumi("shiken1", {n: {}})
    d = f"{KAN}/shiken1/hon/{n}"
    MH.np.oboeru = False
    v = MH.miru(d, n, BAN)
    MH.np.oboeru = True
    T.jiko(f"load の覚えの有る無しで、見張りの答えが同じ（{n}）", v == MH.miru(d, n, BAN) == set())
    for t, f, k in (("s_100 を消す", "s_100.npz", 4), ("st_100 を消す", "st_100.npz", 4), ("門の記録を消す", "gate.jsonl", 3)):
        os.rename(f"{d}/{f}", W + "/yoke")
        T.jiko(f"{n}：{t}ときれいでない", k in MH.miru(d, n, BAN))
        if f == "s_100.npz":
            main_to_kuraberu("shiken1", {n: {}}, f"{n} の状態を 1 つ消した組")
        os.rename(W + "/yoke", f"{d}/{f}")
    kesu("shiken1")

# ==================== 全部の組 ====================
KO = {}
for t in "ab":
    KO[t] = subprocess.Popen([sys.executable, "-I", "-B", os.path.abspath(__file__), "ko", t, W], stdin=subprocess.PIPE, stdout=subprocess.PIPE, encoding="utf-8")


def owaraseru():
    for p in KO.values():
        if p.poll() is None:
            p.kill()      # 自分が起こした子だけ
            p.wait()


atexit.register(owaraseru)


def tanomu(d, ch, oboe=True):
    for t in "ab":
        for m in ("moto", "kan"):
            KO[t].stdin.write(json.dumps(dict(t=m, dir=d, kae=sorted(ch), oboe=oboe)) + "\n")
        KO[t].stdin.flush()


def uketoru():
    o = {}
    for t in "ab":
        for m in ("moto", "kan"):
            l = KO[t].stdout.readline()
            if not l:
                raise SystemExit(f"止まる：台本 {t} を読ませる子が終わった（終わりの値 {KO[t].poll()}。メモリの上限か、読み込みの失敗。上の字を見る）")
            o[m, t] = json.loads(l)
    return o


def chigai(a, b):
    """kuraberu.py と同じ比べ方。行の番号は比べない"""
    d = {}
    for h in sorted(set(a["runs"]) | set(b["runs"])):
        x, y = a["runs"].get(h), b["runs"].get(h)
        if x is None or y is None or x["fuda"] != y["fuda"]:
            d.setdefault("fuda", {})[h] = [x and x["fuda"], y and y["fuda"]]
            continue
        for s in ("12", "13", "15"):
            p, q = x["sen"].get(s), y["sen"].get(s)
            if p is not None and q is not None and p != q:
                d.setdefault("sen", {})[f"{h}:{s}"] = [p, q]
    d.update({k: [a[k], b[k]] for k in GO if a[k] != b[k]})
    return d


def kawatta(t, a, b):
    """同じ台本の、元の形と完成した形の語の違い"""
    o = [f"{t}:{h}:札" for h in sorted(set(a["runs"]) | set(b["runs"])) if a["runs"].get(h, {}).get("fuda") != b["runs"].get(h, {}).get("fuda")]
    o += [f"{t}:{h}:線" for h in sorted(set(a["runs"]) & set(b["runs"])) if a["runs"][h]["sen"] != b["runs"][h]["sen"]]
    return o + [f"{t}:{k}" for k in GO if a[k] != b[k]]


def rui(a, b):
    f = [h["fuda"] for q in (a, b) for h in q["runs"].values()]
    s = [v for q in (a, b) for h in q["runs"].values() for k, v in h["sen"].items() if k in ("12", "13", "15")]
    o = (["FAIL"] if "FAIL" in f else []) + (["外"] if any(v is False for v in s) else [])
    return o or (["内"] if all(q["juuyon"] in ("全部線の内", "条件付き") for q in (a, b)) else [])


TOKU = ("atama2_onaji_l_24_1", "atama2_onaji_h_36_1", "b:kake_joutai")      # 照らしに使う組
NAGASU = [c for i, c in enumerate(CASES) if TAMESHI is None or i < TAMESHI or c[1] in TOKU]
print(f"# 2. 組 {len(NAGASU)}（全部で {len(CASES)}）（{time.time() - T0:.0f} 秒）", flush=True)
KIROKU, MAE, GOI = [], {}, collections.Counter()
for i, (d, name, ch) in enumerate(NAGASU):
    sig = kumi(d, ch)
    tanomu(d, ch)
    ban = miharu(d, ch)
    r = uketoru()
    if i == 0:
        tanomu(d, ch, False)
        T.jiko("log の覚えの有る無しで、2 本の答えが同じ（始めの組）", uketoru() == r)
        ng = {k: v for k, v in r.items() if "reigai" in v}
        if ng:
            raise SystemExit(f"止まる：始めの組で読む台本が落ちた：{ng}")
    kesu(d)
    soto = {n: sorted(v) for n, v in ban.items() if v}
    o = dict(kumi="G7", men="組", what=name, kirei=not soto, soto=soto, tasenai=[], ochi=False, ware=[], naigai=[], hoka=[], rui=[], go=True, sig=sig)
    KIROKU.append(o)
    ma, mb, ka, kb = (r[k] for k in (("moto", "a"), ("moto", "b"), ("kan", "a"), ("kan", "b")))
    if "reigai" not in ma and "reigai" not in mb:
        q = chigai(ma, mb)
        if q:
            MAE[f"{d} {name}"] = [sorted(q), sorted(q.get("fuda", {}))]
    if any("reigai" in q for q in r.values()):
        o["ochi"] = True
        print("  落ちた：", name, {k: v["reigai"] for k, v in r.items() if "reigai" in v}, flush=True)
    else:
        o["tasenai"] = kawatta("a", ma, ka) + kawatta("b", mb, kb)
        q = chigai(ka, kb)
        o["ware"] = [f"札 {h}（a {v[0]}／b {v[1]}）" for h, v in q.get("fuda", {}).items()] + [f"{k}（a {q[k][0]}／b {q[k][1]}）" for k in ("G7", "juuyon") if k in q]
        o["naigai"] = [f"線の内外 {k}" for k in q.get("sen", {})]
        o["hoka"] = [k for k in GO if k in q and k not in ("G7", "juuyon")]
        o["rui"] = rui(ka, kb)
        if o["kirei"] and not o["tasenai"]:
            GOI[f"14 本の語 a {ka['juuyon']}／b {kb['juuyon']}、G7 の語 a {ka['G7']}／b {kb['G7']}"] += 1
    if i % 25 == 0:
        print(f"  {i + 1}/{len(NAGASU)}（{time.time() - T0:.0f} 秒）", flush=True)
for p in KO.values():
    p.stdin.close()
    p.wait()

# ==================== 照らしと結果 ====================
print(f"\n# 3. 数えた後の照らし（{time.time() - T0:.0f} 秒）", flush=True)
Z = json.loads(T.git("show", f"{KEKKA}:{AW}/awase2.json"))
naga = {c[0] for c in NAGASU}
T.jiko("場合の数が、結果の版の 746 と同じ", len(CASES) == Z["kazu"]["cases"] == 746, str(len(CASES)))
Z = {f"{r['dir']} {r['name']}": [sorted(r["chigai"]), sorted(r["chigai"].get("fuda", {}))] for r in Z["rows"] if r["dir"] in naga}
T.jiko(f"元の形の割れ {len(MAE)} 組が、結果の版の awase2.json と、組の名・割れた項目・走りまで同じ", MAE == Z, f"{[k for k in {**MAE, **Z} if MAE.get(k) != Z.get(k)][:8]}")
q = {r["what"]: r["soto"] for r in KIROKU}
T.jiko("段 1 の同じ頭 2 本は、その走りだけが項 1", q[TOKU[0]] == {"PS_l_24_1": [1]}, str(q[TOKU[0]]))
T.jiko("段 2 の同じ頭 2 本はきれい", q[TOKU[1]] == {}, str(q[TOKU[1]]))
T.jiko("状態の欠けた組は項 4", 4 in q[TOKU[2]].get("PS_l_24_1", []), str(q[TOKU[2]]))
OK = T.matome("G7（14 本）" + ("。試し：始めの組だけなので、この判定は使わない" if TAMESHI is not None else ""), KIROKU)
print("きれいな組の語：")
for k, v in GOI.most_common():
    print(f"  {v}：{k}")
print("きれいな組の名：" + T.namae((r["what"] for r in KIROKU if r["kirei"]), 80))
gb = lambda w: resource.getrusage(w).ru_maxrss/2**20
print(f"\n{time.time() - T0:.0f} 秒、メモリの最大：親 {gb(resource.RUSAGE_SELF):.2f} GB、子の大きいほう {gb(resource.RUSAGE_CHILDREN):.2f} GB（同時に 3 つの過程）")
if TAMESHI is not None:
    sys.exit(0 if all(ok for _, ok in T.JIKO) else 3)
sys.exit(T.owari("kazoe_g7", KIROKU, OK, {}))
