"""yomi_b_s45.py の試し。作った入力と偽の門だけ。実の走りの物・本物の門・git・網は使わない。
python -I -B tameshi_b_s45.py <moto> <kotei980.json> <980_LINES.md> <空の置き場>
moto：版 518dbfa2 から取り出した ba.py・a14.py・curve.py・t4.py（crest/step/）と bn980.py（980_dai/）を置いた所。
格子 24・36・48 の歩は 4・9・16（数の紙は T と tau_h2 だけを替えた写し）。全部の走りを 1 度作り、場合ごとに写して、替える走りだけ作り直す。
head の sha256 と commit は走りの版の値（写しの数の紙の SHA だけは、試しの側で定数を差し替える）。本の歩の数（320・720・1280）の形は、この試しでは流さない。
段 1〜3 の照らし（terashi）で止まる形の場合のうち、段 4 の側を見る物だけは、照らしを空に差し替えて流す（tooshi=True）。
段 1〜3 の置き場の記録（o1・o2・o3 の deguchi.json の commit と hyou）も作る。"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["PATH"] = "/nai"                      # git も gh も見つからない形にする
import sys, json, math, shutil, hashlib, subprocess, importlib.util
import numpy as np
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
        for dan, c in ((1, "0" * 40), (2, "0" * 40), (3, S.NAGASHITA)):      # 段の置き場の記録。段 1・2 の版は、hiraku の BAN12 の値
            json.dump(dict(commit=c, hyou=hs), open(f"{root}/o{dan}/deguchi.json", "w"))
        return root

    moto_a, moto_b = moto_tsukuru("moto_a", A0), moto_tsukuru("moto_b", A1)

    def hiraku(root, K):
        yurusu(*[(HAN, g) for g in KUMI])
        S.SHA17["kotei980.json"] = K["ks"]
        # 段 1・2 の版の定数は、作った走りの値に差し替える（本物は主が入れる）
        sha12 = {**{x: "0" * 64 for x in TS.DAIHON}, "kotei980.json": K["ks"]}
        V.BAN12 = {d: dict(commit="0" * 40, sha17=sha12) for d in (1, 2)}
        V.main(*[f"{root}/{MICHI[i]}" for i in (1, 2, 3, 4)], K["path"], hyou, root + "/out.json")
        return json.load(open(root + "/out.json")), json.load(open(root + "/out.json.shousai.json"))

    def nagasu(na, kae=None, ato=None, K=A0, tooshi=False):
        """kae：{(段, 名): 関数}。ato：作った後に置き場を触る関数。tooshi：段 1〜3 の照らしを通す"""
        root = f"{oki}/{na}"
        shutil.copytree(moto_a if K is A0 else moto_b, root)
        S.SHA17["kotei980.json"] = K["ks"]
        for (dan, n), g in (kae or {}).items():
            tsukuru(root, dan, n, K, g)
        if ato:
            ato(root)
        moto_terashi = V.terashi
        if tooshi:
            V.terashi = lambda *a: []
        try:
            o = hiraku(root, K)
        finally:
            V.terashi = moto_terashi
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
    miru("全部内：格子 36 の行 5 の行と、恒等式の字は出ない", "格子 36 の行 5" not in o["sheets"]["S"]["note"] and "恒等式の差が有限でない" not in o["sheets"]["S"]["note"])
    miru("全部内：語はまだ出ない", kami_go(o) == MI and all(gyou(sa, n) == MI and o["runs"][n]["complete"] for _, n in NAMES),
         str([(n, sa[n]["row"], sa[n]["wake"]) for _, n in NAMES if sa[n]["row"] or sa[n]["wake"]]))
    miru("段の置き場の記録が合う：版の違う走りの字は無い", "置き場の記録" not in o["sheets"]["S"]["note"] and "版の違う走り" not in o["sheets"]["S"]["note"])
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
    miru("細かい方が 100F より小さい：行 5、紙の語は出ない", gyou(sa, t48) == (5, HF) and kami_go(o) == MI and "語はまだ出ない。48→60 の組が無い" in o["sheets"]["S"]["note"], str(sa[t48]))
    o, sa = nagasu("gyou2", {(1, t24): U(5e-12)}, tooshi=True)
    miru("格子 24 が 1e-11 以下：同じ滴と位置の 48 は行 2、紙の語は出ない", gyou(sa, t48) == (2, HF) and gyou(sa, "S2_l_48_2") == MI and kami_go(o) == MI, str(sa[t48]))
    o, sa = nagasu("sen7", {(4, t48): lambda q: setattr(q, "um", [1e-3] * len(q.um))})
    miru("格子 48 の速さが U_σ/1000 の外：行 4", gyou(sa, t48) == (4, "未達") and kami_go(o) == (4, "未達"), str(sa[t48]))
    o, sa = nagasu("mae_no_dan", {(1, "S0_l_24_1"): U(2e-9)}, tooshi=True)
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
        miru("hajime.json の " + na + " の違い：段 4 の 6 本が行 1、出力は出て、P 統括へと分かる", dame(o, sa, V.NA4) and kami_go(o) == MI and all("読み直しの前に P 統括へ" in "、".join(sa[n]["wake"]) for n in V.NA4), str(sa[t48]["wake"]))
    o, sa = nagasu("hajime_nashi", ato=lambda r: os.remove(r + "/o4/hajime.json"))
    miru("hajime.json が無い：行 1", dame(o, sa, V.NA4) and "読み直しの前に P 統括へ" in "、".join(sa[t48]["wake"]), str(sa[t48]["wake"]))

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
    s0_kesu = lambda r: shutil.rmtree(r + "/o3/hon/S0_l_48_1")
    o, sa = nagasu("s0_nashi", ato=s0_kesu, tooshi=True)
    miru("格子 48 の S0 が無い：同じ滴の段 4 が行 1、床は出ない", dame(o, sa, [n for n in V.NA4 if "_l_" in n]) and o["runs"][t48]["F"] is None and gyou(sa, "S2_h_48_1") == MI, str(sa[t48]))
    o, sa = nagasu("c36_nashi", ato=lambda r: shutil.rmtree(r + "/o2/dan2/" + t36), tooshi=True)
    miru("格子 36 の相手が無い：行 1", dame(o, sa, [t48]) and gyou(sa, "S2_l_48_2") == MI, str(sa[t48]))

    # 段 1〜3 の照らし：投稿で決まらない行 5 は通す
    o, sa = nagasu("terashi_gyou5", {(2, t36): lambda q: setattr(q, "de", [1e-12] * len(q.de))})
    miru("格子 36 の行 5 は照らしで止めない。名と、前の投稿に無い事を note に出す", gyou(sa, t36) == (5, HF) and kami_go(o) == MI and "格子 36 の行 5「次数は読めない」" in o["sheets"]["S"]["note"] and "8162338497" in o["sheets"]["S"]["note"]
         and o["pairs"]["l_1_24_36"]["kumi"].startswith("行 5「次数は読めない」") and t36 in o["sheets"]["S"]["note"], str(sa[t36]))

    # 有限でない数（8216735454 の 2、8219544969 の 1）
    def awase(*g):
        return lambda q: [f(q) for f in g]

    def log_kae(f):
        return lambda q: q.ato.append(f)

    def npz_nan(fname, key):
        def f(q):
            def g(d):
                with np.load(f"{d}/{fname}") as z:
                    a = {k: z[k] for k in z.files}
                a[key] = np.full_like(a[key], np.nan)
                np.savez(f"{d}/{fname}", **a)
            q.kowasu.append(g)
        return f

    def haya_soto(q):
        q.um = [1e-3 if k == 5 else v for k, v in enumerate(q.um)]

    def futoi(q):
        q.c = [q.ctr + (c - q.ctr) * (1 + 1e-10) if k == 3 else c for k, c in enumerate(q.c)]

    nan_u = log_kae(lambda J: TS.rec(J, 3).update(u_rho=math.nan))
    nan_dual = log_kae(lambda J: TS.rec(J, 2)["kn"].update(dual_s=math.nan))
    ran_kesu = log_kae(lambda J: TS.rec(J, 4)["kn"].pop("dual_e") and None)
    sha_chigau = lambda q: q.h["sha256"].update({"theta.py": "0" * 64})
    nan_hoka = log_kae(lambda J: TS.rec(J, 3).update(e_L=math.nan))
    kaku = lambda sa, ji: ji in "、".join(sa[t48]["chui"])

    def nan_baai(na, ta, k, ji, g):
        o, sa = nagasu(na, {(4, t48): g})
        yoi = gyou(sa, t48) == k and not o["runs"][t48]["complete"] and kaku(sa, ji) and ji in o["sheets"]["S"]["note"]
        miru(ta, yoi and kami_go(o) == ((4, "未達") if k[1] == "未達" else MI), str(sa[t48]))

    nan_baai("nan_uchi", "log の NaN、有限の歩は内：行 1", (1, HF), "歩 3 の u_rho", nan_u)
    nan_baai("nan_soto", "log の NaN と有限の速さの外：行 4", (4, "未達"), "歩 3 の u_rho", awase(nan_u, haya_soto))
    nan_baai("nan_dual_uchi", "床の欄の NaN、内：行 1", (1, HF), "歩 2 の kn.dual_s", nan_dual)
    nan_baai("nan_dual_soto", "床の欄の NaN と線 7 の外：行 4", (4, "未達"), "歩 2 の kn.dual_s", awase(nan_dual, haya_soto))
    nan_baai("nan_y1_uchi", "状態の NaN、内：行 1", (1, HF), "s_002.npz の y1", npz_nan("s_002.npz", "y1"))
    nan_baai("nan_c1_soto", "状態の NaN と線 7 の外：行 4", (4, "未達"), "s_002.npz の c1", awase(npz_nan("s_002.npz", "c1"), haya_soto))
    nan_baai("nan_sen8", "NaN と、有限の歩の線 8（面積）の外：行 4", (4, "未達"), "歩 1 の u_rho", awase(log_kae(lambda J: TS.rec(J, 1).update(u_rho=math.nan)), futoi))
    nan_baai("nan_kake", "NaN と欄の欠けと線 7 の外：行 1", (1, HF), "歩 3 の u_rho", awase(nan_u, ran_kesu, haya_soto))
    nan_baai("nan_atama", "NaN と頭の違いと線 7 の外：行 1", (1, HF), "歩 3 の u_rho", awase(nan_u, sha_chigau, haya_soto))
    for na, g in (("nan_tsukawanai", nan_hoka), ("nan_t", npz_nan("st_002.npz", "t"))):
        o, sa = nagasu(na, {(4, t48): g})
        yoi = gyou(sa, t48) == MI and o["runs"][t48]["complete"] and not kaku(sa, "有限でない数（NaN・inf）の欄と歩")
        miru("使わない欄・配列の NaN（" + na + "）：読める。t は note に書く", yoi and kaku(sa, "状態の t に有限でない数") == (na == "nan_t"), str(sa[t48]))

    # Σe_n だけが有限でない（記録は有限）
    def ookii(q):
        q.th = q.mp_ = [1.7e308] * len(q.th)
    o, sa = nagasu("sigma_uchi", {(4, t48): ookii})
    miru("Σe_n が有限でない、内：行 10。線 7・8 の欄は値", gyou(sa, t48) == (10, HF) and kami_go(o) == MI and o["runs"][t48]["F"] is None and kaku(sa, "有限でない")
         and all(o["runs"][t48]["lines"][k]["worst"] is not None and o["runs"][t48]["lines"][k]["pass"] is None for k in ("7", "8")), str(sa[t48]))
    o, sa = nagasu("sigma_soto", {(4, t48): awase(ookii, haya_soto)})
    miru("Σe_n が有限でない、線 7 の外：行 4", gyou(sa, t48) == (4, "未達") and kami_go(o) == (4, "未達") and o["runs"][t48]["lines"]["7"]["pass"] is False, str(sa[t48]))

    # 行 4 は行 2 より先。S0 が無くても線 7 の外は行 4
    o, sa = nagasu("gyou2_soto", {(1, t24): U(5e-12), (4, t48): haya_soto}, tooshi=True)
    miru("線 7 の外は行 2 より先", gyou(sa, t48) == (4, "未達"), str(sa[t48]))
    o, sa = nagasu("s0_nashi_soto", {(4, t48): haya_soto}, ato=s0_kesu, tooshi=True)
    miru("S0 が無くても線 7 の外は行 4", gyou(sa, t48) == (4, "未達") and o["runs"][t48]["F"] is None, str(sa[t48]))

    # 決め 3：格子 24 が、時刻 .25 まででだけ 1e-11 以下（格子 24 は歩 2 までが時刻 .25 まで）
    def mae_hikui(v):
        def f(q):
            q.u = [v if k <= 2 else 5e-10 for k in range(len(q.u))]
            q.um = [10 * x for x in q.u]
        return f
    iv = lambda o, g: o["pairs"][f"l_1_{g}"]["kumi"].startswith("INVALID")
    teru = {(1, t24): mae_hikui(5e-12), (2, t36): U(9e-12), (4, t48): U(9e-12)}
    o, sa = nagasu("invalid", teru, K=A1)
    miru("時刻 .25 まででだけ 1e-11 以下：48 と 2 組が INVALID", gyou(sa, t48) == (1, HF) and not o["runs"][t48]["complete"] and iv(o, "24_36") and iv(o, "36_48")
         and gyou(sa, t24) == MI and o["runs"][t24]["complete"] and gyou(sa, "S2_l_48_2") == MI and not o["pairs"]["l_2_36_48"]["kumi"].startswith("INVALID") and kami_go(o) == MI, str((sa[t48], o["pairs"]["l_1_24_36"])))
    o, sa = nagasu("invalid_nashi", {**teru, (1, t24): mae_hikui(2e-11)}, K=A1)
    miru("時刻 .25 まで 1e-11 より大きい：INVALID にしない", gyou(sa, t48) == MI and not iv(o, "24_36") and not iv(o, "36_48"), str(sa[t48]))

    def soto_a1(q):
        U(9e-12)(q)
        haya_soto(q)
    o, sa = nagasu("invalid_soto", {**teru, (4, t48): soto_a1}, K=A1)
    miru("INVALID でも線 7 の外は行 4", gyou(sa, t48) == (4, "未達") and not o["runs"][t48]["complete"] and iv(o, "36_48"), str(sa[t48]))

    # ---- 8232694164 の 0〜7 の直しの当たる場合と当たらない場合
    atsui = lambda o, sa, n: o["runs"][n]["lines"]["7"]["worst"] is not None and o["runs"][n]["lines"]["8"]["worst"] is not None
    note = lambda o: o["sheets"]["S"]["note"]
    wake = lambda sa, n: "、".join(sa[n]["wake"])

    # 0：時刻 .25 より後の歩だけであふれる残りは、和に入れない（格子 48 は歩 10 まで）
    def ato_ookii(q):
        q.ds = [v if n < 10 else 1.7e308 for n, v in enumerate(q.ds)]
    o, sa = nagasu("wa25", {(4, t48): ato_ookii}, K=A1)
    miru("時刻 .25 より後だけで和があふれる残り：F は有限、行は無し", gyou(sa, t48) == MI and o["runs"][t48]["F"] is not None and math.isfinite(o["runs"][t48]["F"]), str(sa[t48]))

    # 2：頭の数の欄・log の cells の NaN は、線の外が在っても行 1。見えた事は note に書く
    nan_mu = log_kae(lambda J: J[0]["head"].update(muL=math.nan))
    nan_cells = log_kae(lambda J: TS.rec(J, 3).update(cells=[math.nan, 0]))
    mieta = "有限の数で線 7・8 の外が見えた。行 1 のまま。P 統括へ"
    for na, g in (("atama_nan", nan_mu), ("cells_nan", nan_cells)):
        o, sa = nagasu(na + "_soto", {(4, t48): awase(g, haya_soto)})
        miru(na + "、線 7 の外：行 1 で note に書く", gyou(sa, t48) == (1, HF) and kami_go(o) == MI and mieta in note(o) and o["runs"][t48]["lines"]["7"]["pass"] is False, str(sa[t48]))
        o, sa = nagasu(na + "_uchi", {(4, t48): g})
        miru(na + "、線の内：行 1、外が見えた字は無い", gyou(sa, t48) == (1, HF) and mieta not in note(o), str(sa[t48]))

    # 4：歩の並びの外の状態のファイル、bn.json の 2 行
    def yobun(f):
        return lambda q: q.kowasu.append(lambda d: shutil.copy(d + "/s_000.npz", d + "/" + f))

    def bn_2gyou(q):
        q.kowasu.append(lambda d: open(d + "/bn.json", "a").write("\n{}"))
    for na, g in (("yobun_s", yobun("s_017.npz")), ("yobun_st", yobun("st_000.npz"))):
        o, sa = nagasu(na, {(4, t48): g})
        miru("歩の並びの外の状態のファイル（" + na + "）：行 1", gyou(sa, t48) == (1, HF) and "歩の並びの外" in wake(sa, t48) and gyou(sa, "S2_l_48_2") == MI, str(sa[t48]))
    o, sa = nagasu("yobun_nan", {(4, t48): awase(yobun("s_017.npz"), nan_u, haya_soto)})
    miru("並びの外のファイルと NaN と線 7 の外：行 1", gyou(sa, t48) == (1, HF), str(sa[t48]))
    o, sa = nagasu("bn_2gyou", {(4, t48): bn_2gyou})
    miru("bn.json が 2 行：行 1", gyou(sa, t48) == (1, HF) and "bn.json" in wake(sa, t48), str(sa[t48]))

    # 5：段 1・2 の頭の 17 ファイルと版。全部は止めず、使う単位だけ行 1
    def han1(q):
        q.kowasu.append(kaki(4, "1" * 40))
    ichi = lambda sa, *n: all(gyou(sa, x) == (1, HF) for x in n)
    o, sa = nagasu("han_36", {(2, t36): lambda q: q.h["sha256"].update({"theta.py": "1" * 64})})
    miru("格子 36 の 17 ファイルの違い：36 と 48 の 1 本ずつが行 1", ichi(sa, t36, t48) and gyou(sa, t24) == MI and gyou(sa, "S2_l_48_2") == MI and t36 in note(o)
         and o["pairs"]["l_1_24_36"]["kumi"].startswith("当てていない") and "l_1_36_48" not in o["pairs"] and not o["runs"][t48]["complete"], str((sa[t36], sa[t48])))
    miru("格子 36 の版の違い：36 の note に 24→36 の語は残らない", "1.8 以上" not in "、".join(sa[t36]["chui"]) and "24→36 の組は当てていない" in "、".join(sa[t36]["chui"]), str(sa[t36]["chui"]))
    o, sa = nagasu("han_24", {(1, t24): han1})
    miru("格子 24 の版の違い：24・36・48 の 1 本ずつが行 1", ichi(sa, t24, t36, t48) and gyou(sa, "S2_l_48_2") == MI and kaku(sa, t24), str((sa[t24], sa[t48])))
    kumi_nai = lambda o, sa: (o["pairs"]["l_1_24_36"]["kumi"].startswith("当てていない") and "l_1_36_48" not in o["pairs"]
                              and "1.8 " not in "、".join(sa[t36]["chui"] + sa[t48]["chui"]) and o["runs"][t48]["lines"]["6"]["pass"] is None)
    miru("格子 24 の版の違い：24→36 も 36→48 も組の語を出さない。ほかの位置の組は出る", kumi_nai(o, sa) and "1.8 以上" in o["pairs"]["l_2_36_48"]["kumi"], str(o["pairs"]))
    o, sa = nagasu("han_s0", {(1, "S0_l_24_1"): han1})
    miru("格子 24 の S0 の版の違い：それを床に使う 36 の 3 本が行 1、48 は行なし", ichi(sa, "S0_l_24_1", "S2_l_36_1", "S2_l_36_2", "S2_l_36_3") and gyou(sa, t48) == MI and gyou(sa, "S2_h_36_1") == MI, str(sa[t36]))
    o, sa = nagasu("han_soto", {(1, t24): han1, (4, t48): haya_soto})
    miru("版の違う相手でも、48 の線 7 の外は行 4", gyou(sa, t48) == (4, "未達"), str(sa[t48]))

    # 8241391478：版の違う S2 を使う次数の組は、外れも読めないも出さない
    o, sa = nagasu("han_24_soto6", {(1, t24): han1, (4, t48): U(fine(1.79))})
    miru("格子 24 の版の違いと 36→48 の傾き 1.79：48 は行 1（行 6 にしない）", gyou(sa, t48) == (1, HF) and kami_go(o) == MI and kumi_nai(o, sa), str(sa[t48]))
    o, sa = nagasu("han_24_yomenai", {(1, t24): han1, (4, t48): lambda q: setattr(q, "de", [1e-12] * len(q.de))})
    miru("格子 24 の版の違いと 36→48 の読めない形：48 は行 1（行 5 にしない）", gyou(sa, t48) == (1, HF) and kami_go(o) == MI and kumi_nai(o, sa), str(sa[t48]))
    soto36 = U(amp(t24) * (24 / 36)**1.79)
    o, sa = nagasu("soto36", {(2, t36): soto36}, tooshi=True)
    miru("版が合う時の 24→36 の傾き 1.79：36 は行 6 未達", gyou(sa, t36) == (6, "未達") and "1.8 より小さい" in o["pairs"]["l_1_24_36"]["kumi"], str(sa[t36]))
    o, sa = nagasu("soto36_han_24", {(1, t24): han1, (2, t36): soto36}, tooshi=True)
    miru("格子 24 の版の違いと 24→36 の傾き 1.79：36 は行 1、語を出さない", gyou(sa, t36) == (1, HF) and kami_go(o) == MI and o["runs"][t36]["lines"]["6"]["pass"] is None
         and o["pairs"]["l_1_24_36"]["kumi"].startswith("当てていない") and "1.8 " not in "、".join(sa[t36]["chui"]), str(sa[t36]))

    # 読めない格子 24 の走り：版の違いが読めれば組を出さない。版が合えば今のまま（36→48 は出る）
    sha1 = lambda q: q.h["sha256"].update({"theta.py": "1" * 64})

    def s_kesu(q):
        q.kowasu.append(lambda d: os.remove(d + "/s_002.npz"))
    o, sa = nagasu("yomezu_24_han", {(1, t24): awase(sha1, s_kesu)}, tooshi=True)
    miru("読めない格子 24 の走りの 17 ファイルが違う：組を出さない", ichi(sa, t24, t36, t48) and kumi_nai(o, sa), str((sa[t24], o["pairs"])))
    o, sa = nagasu("yomezu_24", {(1, t24): s_kesu}, tooshi=True)
    miru("読めない格子 24 の走りで版は合う：36→48 の組は出る", gyou(sa, t24) == (1, HF) and gyou(sa, t48) == MI and "l_1_36_48" in o["pairs"], str((sa[t24], sa[t48])))

    # 段の置き場の記録の版（段 1・2）：その段の走りの全部が版の違う走り。止めない
    def oki_kae(dan, nuku=(), **k):
        def f(root):
            p = f"{root}/o{dan}/deguchi.json"
            q = json.load(open(p)); q.update(k)
            for x in nuku:
                del q[x]
            json.dump(q, open(p, "w"))
        return f
    s2_36 = [f"S2_{d}_36_{p}" for d in "lh" for p in "123"]
    kumi_zenbu_nai = lambda o: (not any(k.endswith("_36_48") for k in o["pairs"]) and all(o["pairs"][f"{d}_{p}_24_36"]["kumi"].startswith("当てていない") for d in "lh" for p in "123"))
    o, sa = nagasu("oki_dan1", ato=oki_kae(1, commit="1" * 40))
    miru("段 1 の置き場の版の違い：段 1 の全部と 36・48 の S2 が行 1、組は出ない、段と訳が出る", ichi(sa, *Y.KAMI["S"][1], *s2_36, *V.NA4) and kumi_zenbu_nai(o) and kami_go(o) == MI
         and all(gyou(sa, n) == MI for n in ("S3_l_36_1", "S3_h_36_1", *S.NA)) and "段 1 の置き場の記録の commit" in note(o), str(o["sheets"]["S"]))
    o, sa = nagasu("oki_dan2", ato=oki_kae(2, nuku=("commit",)))
    miru("段 2 の置き場の版が無い：段 2 の全部と 48 が行 1、段 1 は今のまま", ichi(sa, *D.S_NA, *V.NA4) and kumi_zenbu_nai(o) and kami_go(o) == MI
         and all(gyou(sa, n) == MI for n in (*Y.KAMI["S"][1], *S.NA)) and "段 2 の置き場の記録の commit" in note(o) and "段 1 の置き場の記録" not in note(o), str(o["sheets"]["S"]))
    o, sa = nagasu("oki_dan1_soto", {(4, t48): haya_soto}, ato=oki_kae(1, commit="1" * 40))
    miru("段 1 の置き場の版が違っても、48 の線 7 の外は行 4", gyou(sa, t48) == (4, "未達") and kami_go(o) == (4, "未達"), str(sa[t48]))

    # 7 の①：線 7・8 の欄。NaN の在る線は null、もう 1 つは値
    o, sa = nagasu("ran_nan", {(4, t48): nan_u})
    miru("u_rho の NaN（内）：線 7 の欄は null、線 8 は値", o["runs"][t48]["lines"]["7"] == {"pass": None, "worst": None} and o["runs"][t48]["lines"]["8"]["worst"] is not None, str(o["runs"][t48]["lines"]))
    o, sa = nagasu("ran_gyou1", {(4, t48): sha_chigau})
    miru("行 1 でも、有限な線 7・8 の欄は値（pass は null）", gyou(sa, t48) == (1, HF) and atsui(o, sa, t48) and o["runs"][t48]["lines"]["7"]["pass"] is None, str(o["runs"][t48]["lines"]))

    # 7 の②：量 − 線 <= 0。ちょうどは内、1 つ上の数は外
    def sakai(ue):
        def f(q):
            v = 1.02 * float(V.Y.BN(q.c[0].astype(complex), q.h["SGM"])[0])
            q.u[5] = float(np.nextafter(v, math.inf)) if ue else v
        return f
    o, sa = nagasu("sakai_uchi", {(4, t48): sakai(False)})
    miru("u_rho がちょうど 1.02 B_N：線 7 は内", o["runs"][t48]["lines"]["7"] == {"pass": True, "worst": 0.0}, str(o["runs"][t48]["lines"]["7"]))
    o, sa = nagasu("sakai_soto", {(4, t48): sakai(True)})
    miru("u_rho が 1 つ上の数：線 7 は外、行 4", o["runs"][t48]["lines"]["7"]["pass"] is False and gyou(sa, t48) == (4, "未達"), str(o["runs"][t48]["lines"]["7"]))

    # 7 の③：途中の歩の恒等式の差だけが NaN（max は落とす）。記録からは作れないので、数えた値を差し替える
    moto_hozon = V.H4.hozon

    def nise_hozon(s):
        moto_hozon(s)
        s.sa[3] = math.nan
    V.H4.hozon = nise_hozon
    try:
        o, sa = nagasu("koutou_nan")
        miru("途中の歩の恒等式の NaN：行 10", gyou(sa, t48) == (10, HF) and kaku(sa, "恒等式の差が有限でない") and atsui(o, sa, t48), str(sa[t48]))
        o, sa = nagasu("koutou_nan_soto", {(4, t48): haya_soto})
        miru("途中の歩の恒等式の NaN と線 7 の外：行 4", gyou(sa, t48) == (4, "未達"), str(sa[t48]))
    finally:
        del V.H4.hozon

    # 版の定数が空欄：走りを読まない
    root = oki + "/karan"
    shutil.copytree(moto_a, root)
    yurusu(*[(HAN, x) for x in KUMI]); yomareta_k = []
    moto_ban, V.BAN12 = V.BAN12, {1: dict(commit=None, sha17=None), 2: dict(commit=None, sha17=None)}
    moto_yomu1 = V.yomu1
    V.yomu1 = lambda *a: yomareta_k.append(1)
    try:
        V.main(*[f"{root}/{MICHI[j]}" for j in (1, 2, 3, 4)], A0["path"], hyou, root + "/out.json"); e = None
    except SystemExit as x:
        e = str(x)
    finally:
        V.BAN12, V.yomu1 = moto_ban, moto_yomu1
    miru("BAN12 が空欄：走りを読まず、何も書かない", e is not None and "BAN12" in e and not yomareta_k and not os.path.exists(root + "/out.json"), str(e))
    shutil.rmtree(root)

    # 門（許し）
    root = oki + "/mon"
    shutil.copytree(moto_a, root)
    yomareta, kiku = [], [False]

    def hook(ev, a):
        if kiku[0] and ev in ("open", "os.listdir", "os.scandir") and a and isinstance(a[0], (str, bytes)):
            yomareta.append(os.fsdecode(a[0]))
    sys.addaudithook(hook)

    # 段 1〜3 の語が前の読みと違えば、段 4 を開かず、何も書かない（段ごとに 1 つ）
    def speed(q):
        q.um = [1e-3] * len(q.um)
    for dan, n, g in ((1, "S0_l_24_1", U(2e-9)), (2, t36, speed), (3, "S0_l_48_1", speed)):
        r = f"{oki}/terashi_dan{dan}"
        shutil.copytree(moto_a, r)
        S.SHA17["kotei980.json"] = A0["ks"]
        tsukuru(r, dan, n, A0, g)
        yurusu(*[(HAN, x) for x in KUMI]); yomareta.clear(); kiku[0] = True
        try:
            V.main(*[f"{r}/{MICHI[j]}" for j in (1, 2, 3, 4)], A0["path"], hyou, r + "/out.json"); e = None
        except SystemExit as x:
            e = str(x)
        finally:
            kiku[0] = False
        miru(f"段 {dan} の語が違う：止まり、段 4 を開かない", e is not None and "前の読みと違う" in e and n in e and any(p.startswith(r + "/o1/") for p in yomareta)
             and not any(p.startswith(r + "/o4") for p in yomareta) and not os.path.exists(r + "/out.json"), str(e))
        shutil.rmtree(r)

    # 段 1〜3 の置き場の記録が読めない・hyou が違う・段 3 の版が違う：走りを読まず、何も書かずに止まる
    def kae_kiroku(nuku=(), **k):
        def f(p):
            q = json.load(open(p)); q.update(k)
            for x in nuku:
                del q[x]
            json.dump(q, open(p, "w"))
        return f
    warui_kata = [("無い", os.remove), ("読めない", lambda p: open(p, "w").write("{")), ("hyou が違う", kae_kiroku(hyou="0" * 64)), ("hyou の欄が無い", kae_kiroku(nuku=("hyou",)))]
    tomaru = [(dan, na, g) for dan in (1, 2, 3) for na, g in warui_kata]
    tomaru += [(3, "版が違う", kae_kiroku(commit="1" * 40)), (3, "版の欄が無い", kae_kiroku(nuku=("commit",)))]
    for i, (dan, na, g) in enumerate(tomaru):
        r = f"{oki}/oki_tomaru_{i}"
        shutil.copytree(moto_a, r)
        S.SHA17["kotei980.json"] = A0["ks"]
        g(f"{r}/o{dan}/deguchi.json")
        yurusu(*[(HAN, x) for x in KUMI]); yomareta.clear(); kiku[0] = True
        try:
            V.main(*[f"{r}/{MICHI[j]}" for j in (1, 2, 3, 4)], A0["path"], hyou, r + "/out.json"); e = None
        except SystemExit as x:
            e = str(x)
        finally:
            kiku[0] = False
        hashiri = tuple(f"{r}/{MICHI[j]}/" for j in (1, 2, 3, 4))
        miru(f"段 {dan} の置き場の記録（{na}）：止まり、走りを読まず、何も書かない", e is not None and f"段 {dan} の置き場の記録" in e
             and not any(p.startswith(hashiri) for p in yomareta) and not os.path.exists(r + "/out.json"), str(e))
        shutil.rmtree(r)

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
