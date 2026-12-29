"""yomi_b_s45.py の試し。作った入力と偽の門だけ。実の走りの物・本物の門・git・網は使わない。
python -I -B tameshi_b_s45.py <moto> <kotei980.json> <980_LINES.md> <空の置き場>
moto：版 518dbfa2 から取り出した ba.py・a14.py・curve.py・t4.py（crest/step/）と bn980.py（980_dai/）を置いた所。
格子 24・36・48 の歩は 4・9・16（数の紙は T と tau_h2 だけを替えた写し）。全部の走りを 1 度作り、場合ごとに写して、替える走りだけ作り直す。
head の sha256 と commit は走りの版の値（写しの数の紙の SHA だけは、試しの側で定数を差し替える）。本の歩の数（320・720・1280）の形は、この試しでは流さない。"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["PATH"] = "/nai"                      # git も gh も見つからない形にする
import sys, json, math, shutil, hashlib, subprocess, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__))
MOTO_B = os.path.join(HERE, "..", "980_s48_yomi_b")
sys.path.insert(0, MOTO_B)
import tsukuri_b as TS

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
HAN = "f3e581bf41e6be8f880993bbf08a49eeed3b9954"
KUMI = ["980-S-dan%d" % i for i in (1, 2, 3, 4)]
OK, NG = [], []


def miru(na, t, to=""):
    (OK if t else NG).append(na)
    print(("合う  " if t else "外れ  ") + na + ("" if t or not to else f"  {to}"), flush=True)


def main(moto, kotei, hyou, oki):
    oki = os.path.abspath(oki); kotei, hyou = map(os.path.abspath, (kotei, hyou))
    assert not os.path.exists(oki), "空の置き場を渡す"
    ki = oki + "/ki"; ops = ki + "/tools/ops"; checks = ki + "/design/checks"
    os.makedirs(ops)
    for d, f in (("980_s48_yomi_b", ("yomi_b.py", "yomi_b_dan2.py", "yomi_b_s48.py")), ("980_s45_yomi_b", ("yomi_b_s45.py",))):
        os.makedirs(f"{checks}/{d}")
        for x in f:
            shutil.copy(os.path.join(HERE, "..", d, x), f"{checks}/{d}")
    open(ops + "/open_gate.py", "w").write(NISE_MON)

    def yurusu(*g):
        json.dump([[h, x] for h, x in g], open(ops + "/yurushi.json", "w")); open(ops + "/kiroku.txt", "w").close()

    spec = importlib.util.spec_from_file_location("yomi_b_s45_utsushi", checks + "/980_s45_yomi_b/yomi_b_s45.py")
    V = importlib.util.module_from_spec(spec); spec.loader.exec_module(V)
    S, D, Y = V.S, V.D, V.Y
    yurusu(); f = Y.mon()
    ok = f.__code__.co_filename == ops + "/open_gate.py" and f.__globals__.get("NISE") is True and Y.ROOT == ki
    try:
        subprocess.run(["git", "--version"]); ok = False
    except OSError:
        pass
    miru("偽の門が使われ、git は呼べない", ok)
    if not ok:
        sys.exit("本物の門に届き得る：流さない")
    TS.moto(os.path.abspath(moto))
    hs = hashlib.sha256(open(hyou, "rb").read()).hexdigest()
    sha_hon = dict(S.SHA17)

    def kami(na, T, tau_h2):
        saki = f"{oki}/kotei_{na}.json"
        ks, _ = TS.kotei_utsushi(kotei, saki, T=T, tau_h2=tau_h2)
        return dict(path=saki, ks=ks, T=T, tau_h2=tau_h2, kz=json.load(open(saki, encoding="utf-8")))

    A0 = kami("a", .0125, 1.8)                   # 歩 4・9・16（全部が時刻 .25 まで）
    A1 = kami("b", .4, 57.6)                     # 歩 4・9・16。格子 48 は歩 10、36 は歩 5、24 は歩 2 までが時刻 .25 まで

    # 名 -> (段, 置き場の道)
    NAMES = [(1, n) for n in Y.KAMI["S"][1]] + [(2, n) for n in D.S_NA] + [(3, n) for n in S.NA] + [(4, n) for n in V.NA4]
    MICHI = {1: "o1/dan1", 2: "o2/dan2", 3: "o3/hon", 4: "o4/hon"}

    def amp(n):
        """S2 の u_rho の大きさ（格子の 3 乗で減る）。S0・S1・S3 は丸めの大きさ"""
        return 5e-10 * (24 / int(n.split("_")[2]))**3 if n.startswith("S2") else 1e-14

    def kaki(M, commit):
        def f(d):
            open(d + "/gate.jsonl", "w").writelines(json.dumps(dict(k=k, q=1e-15, qend=1e-15)) + "\n" for k in [1, *range(10, M + 1, 10)])
            q = json.load(open(d + "/deguchi.json"))
            q.update(gate_sha256=hashlib.sha256(open(d + "/gate.jsonl", "rb").read()).hexdigest())
            if commit:
                q["commit"] = commit
            json.dump(q, open(d + "/deguchi.json", "w"))
        return f

    def tsukuru(root, dan, name, K, kae=None):
        N = int(name.split("_")[2])
        M = round(K["T"] * N * N / K["tau_h2"])
        TS.N, TS.NC, TS.M = N, 2 * N // 3, M
        q = TS.Moto(name, hs, K["ks"], K["T"])
        q.u = [amp(name)] * (M + 1)
        q.um = [10 * v for v in q.u]
        q.h.update(tau=K["T"] / M)
        if name.startswith("S3"):
            h = D.kazu_no_hyou(K["kz"], name)
            q.h.update({k: h[k] for k in ("muL", "muH", "ten", "NTH")})
            q.c = [TS.marui(q.ctr, fukintou=True)] * (M + 1)
        if dan >= 3:
            q.h.update(sha256=dict(S.SHA17))
        q.kowasu.append(kaki(M, {3: S.NAGASHITA, 4: V.NAGASHITA4}.get(dan)))
        if kae:
            kae(q)
        d = f"{root}/{MICHI[dan]}/{name}"
        shutil.rmtree(d, ignore_errors=True)
        q.write(d)

    def moto_tsukuru(na, K):
        root = f"{oki}/{na}"
        S.SHA17["kotei980.json"] = K["ks"]
        for dan, n in NAMES:
            tsukuru(root, dan, n, K)
        json.dump(dict(commit=V.NAGASHITA4, dan=4, mita="0" * 10), open(root + "/o4/hajime.json", "w"))
        return root

    moto_a, moto_b = moto_tsukuru("moto_a", A0), moto_tsukuru("moto_b", A1)

    def hiraku(root, K):
        yurusu(*[(HAN, g) for g in KUMI])
        S.SHA17["kotei980.json"] = K["ks"]
        V.main(*[f"{root}/{MICHI[i]}" for i in (1, 2, 3, 4)], K["path"], hyou, root + "/out.json")
        return json.load(open(root + "/out.json")), json.load(open(root + "/out.json.shousai.json"))

    def nagasu(na, kae=None, ato=None, K=A0):
        """kae：{(段, 名): 関数}。ato：作った後に置き場を触る関数"""
        root = f"{oki}/{na}"
        shutil.copytree(moto_a if K is A0 else moto_b, root)
        S.SHA17["kotei980.json"] = K["ks"]
        for (dan, n), g in (kae or {}).items():
            tsukuru(root, dan, n, K, g)
        if ato:
            ato(root)
        o = hiraku(root, K)
        shutil.rmtree(root)
        return o

    def U(v):
        def f(q):
            q.u = [v] * len(q.u)
            q.um = [10 * v] * len(q.u)
        return f

    t48, t36, t24 = "S2_l_48_1", "S2_l_36_1", "S2_l_24_1"
    gyou = lambda sa, n: (sa[n]["row"], sa[n]["word"])
    kami_go = lambda o: (o["sheets"]["S"]["row"], o["sheets"]["S"]["word"])
    MI = (None, None)
    HF = "判定不能"

    o, sa = nagasu("zenbu")
    miru("全部内：語はまだ出ない", kami_go(o) == MI and all(gyou(sa, n) == MI and o["runs"][n]["complete"] for _, n in NAMES),
         str([(n, sa[n]["row"], sa[n]["wake"]) for _, n in NAMES if sa[n]["row"] or sa[n]["wake"]]))
    miru("組の並び：24→36 が 6、36→48 が 6、48→60 が 6（流していない）", len(o["pairs"]) == 18 and sum(v["kumi"] == "流していない" for v in o["pairs"].values()) == 6
         and all(abs(o["pairs"][f"{d}_{p}_{g}"]["katamuki"] - 3) < 1e-6 for d in "lh" for p in "123" for g in ("24_36", "36_48")), str(o["pairs"]))

    # 線 6：36→48 の傾き
    fine = lambda p: amp(t36) * (36 / 48)**p
    o, sa = nagasu("katamuki_shita", {(4, t48): U(fine(1.79))})
    miru("傾き 1.79：行 6 未達", gyou(sa, t48) == (6, "未達") and kami_go(o) == (6, "未達") and o["runs"][t48]["lines"]["6"]["pass"] is False, str(sa[t48]))
    o, sa = nagasu("katamuki_ue", {(4, t48): U(fine(1.81))})
    miru("傾き 1.81：内", gyou(sa, t48) == MI and kami_go(o) == MI, str(sa[t48]))
    o, sa = nagasu("marume", {(4, t48): U(9e-12), (2, t36): U(9e-12), (1, t24): U(2e-11)})
    miru("細かい方が 1e-11 以下：傾き 0 でも通す", sa[t48]["sen6"]["kumi"].startswith("丸め") and gyou(sa, t48) == MI, str(sa[t48]))
    o, sa = nagasu("yomenai", {(4, t48): lambda q: setattr(q, "de", [1e-12] * len(q.de))})
    miru("細かい方が 100F より小さい：行 5", gyou(sa, t48) == (5, HF) and kami_go(o) == (5, HF), str(sa[t48]))
    o, sa = nagasu("gyou2", {(1, t24): U(5e-12)})
    miru("格子 24 が 1e-11 以下：同じ滴と位置の 48 は行 2", gyou(sa, t48) == (2, HF) and gyou(sa, "S2_l_48_2") == MI, str(sa[t48]))
    o, sa = nagasu("sen7", {(4, t48): lambda q: setattr(q, "um", [1e-3] * len(q.um))})
    miru("格子 48 の速さが U_σ/1000 の外：行 4", gyou(sa, t48) == (4, "未達") and kami_go(o) == (4, "未達"), str(sa[t48]))
    o, sa = nagasu("mae_no_dan", {(1, "S0_l_24_1"): U(2e-9)})
    miru("段 1 の走りの未達は、紙の未達", kami_go(o)[1] == "未達", str(o["sheets"]["S"]))

    # 時刻 .25 より後は、線 6 に入らない
    def ato25(q):
        q.u = [v if k <= 10 else 5 * v for k, v in enumerate(q.u)]
        q.um = [10 * v for v in q.u]
    o, sa = nagasu("jikoku25", {(4, t48): ato25}, K=A1)
    miru("時刻 .25 より後の大きい値は、傾きに入らない", abs(o["pairs"]["l_1_36_48"]["katamuki"] - 3) < 1e-6, str(o["pairs"]["l_1_36_48"]))

    # 門：版・段の番号・始めの状態・相手の欠け
    dame = lambda o, sa, names: all(gyou(sa, n) == (1, HF) and not o["runs"][n]["complete"] for n in names)

    def hajime(**k):
        def f(root):
            p = root + "/o4/hajime.json"
            q = json.load(open(p)); q.update(k); json.dump(q, open(p, "w"))
        return f
    for na, k in (("dan", dict(dan=5)), ("dan_ji", dict(dan="4")), ("commit", dict(commit="1" * 40))):
        o, sa = nagasu("hajime_" + na, ato=hajime(**k))
        miru("hajime.json の " + na + " の違い：段 4 の 6 本が行 1", dame(o, sa, V.NA4) and kami_go(o) == (1, HF), str(sa[t48]["wake"]))
    o, sa = nagasu("hajime_nashi", ato=lambda r: os.remove(r + "/o4/hajime.json"))
    miru("hajime.json が無い：行 1", dame(o, sa, V.NA4), str(sa[t48]["wake"]))

    def commit(q):
        q.kowasu.append(kaki(16, "1" * 40))
    o, sa = nagasu("commit", {(4, t48): commit})
    miru("出口の記録の版の違い：行 1", dame(o, sa, [t48]) and gyou(sa, "S2_h_48_1") == MI, str(sa[t48]["wake"]))
    o, sa = nagasu("sha17", {(4, t48): lambda q: q.h["sha256"].update({"theta.py": "0" * 64})})
    miru("head の設定（sha256）の違い：行 1", dame(o, sa, [t48]), str(sa[t48]["wake"]))
    o, sa = nagasu("hajime_katachi", {(4, t48): lambda q: setattr(q, "c", [TS.marui(q.ctr)] * len(q.c))})
    miru("始めの状態が表の形でない：行 1", dame(o, sa, [t48]), str(sa[t48]["wake"]))
    o, sa = nagasu("died", {(4, t48): lambda q: q.ato.append(lambda J: J[:5] + [dict(died=3, why="RuntimeError: stop")])})
    miru("途中で止まった：行 1", dame(o, sa, [t48]) and "途中で止まった" in o["sheets"]["S"]["note"], str(sa[t48]["wake"]))
    o, sa = nagasu("s0_nashi", ato=lambda r: shutil.rmtree(r + "/o3/hon/S0_l_48_1"))
    miru("格子 48 の S0 が無い：同じ滴の段 4 が行 1、床は出ない", dame(o, sa, [n for n in V.NA4 if "_l_" in n]) and o["runs"][t48]["F"] is None and gyou(sa, "S2_h_48_1") == MI, str(sa[t48]))
    o, sa = nagasu("c36_nashi", ato=lambda r: shutil.rmtree(r + "/o2/dan2/" + t36))
    miru("格子 36 の相手が無い：行 1", dame(o, sa, [t48]) and gyou(sa, "S2_l_48_2") == MI, str(sa[t48]))

    # 門（許し）
    root = oki + "/mon"
    shutil.copytree(moto_a, root)
    yomareta, kiku = [], [False]

    def hook(ev, a):
        if kiku[0] and ev in ("open", "os.listdir", "os.scandir") and a and isinstance(a[0], (str, bytes)):
            yomareta.append(os.fsdecode(a[0]))
    sys.addaudithook(hook)
    for i, g in enumerate(KUMI):
        yurusu(*[(HAN, x) for x in KUMI if x != g]); yomareta.clear(); kiku[0] = True
        try:
            V.main(*[f"{root}/{MICHI[j]}" for j in (1, 2, 3, 4)], A0["path"], hyou, root + "/out.json"); e = None
        except SystemExit as x:
            e = str(x)
        finally:
            kiku[0] = False
        miru(f"許し {g} が無い：何も開かない", e is not None and not any(p.startswith((root + "/", A0["path"], hyou)) for p in yomareta) and not os.path.exists(root + "/out.json"))
    shutil.rmtree(root)
    S.SHA17.update(sha_hon)
    print(f"合う {len(OK)}・外れ {len(NG)}")
    sys.exit(1 if NG else 0)


if __name__ == "__main__":
    main(*sys.argv[1:])
