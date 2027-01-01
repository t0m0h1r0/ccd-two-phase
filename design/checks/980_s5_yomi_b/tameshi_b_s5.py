"""yomi_b_s5.py の試し。作った入力と偽の門だけ。実の走りの物・本物の門・git・網は使わない。
python -I -B tameshi_b_s5.py <moto> <kotei980.json> <980_LINES.md> <空の置き場>
moto：段 4 の試し tameshi_b_s45.py と同じ物（ba.py・a14.py・curve.py・t4.py・bn980.py を置いた所）。
格子 24・36・48・60 の歩は 4・9・16・25（数の紙は T と tau_h2 だけを替えた写し）。時刻 .25 を見る場合だけ、格子 60 は 15 歩（時刻 .24 まで）。本の歩の数 500 は、名と頭の数の照らしだけで見て、走りの形は流さない。
「元」は、段 4 の台本 yomi_b_s45.py だけを別に読み込んだ物（段 5 の台本の差し替えが及ばない）。段 4 までの語が同じ事は、同じ置き場を 2 つの台本で読んで比べる。
B_N の 45 桁の数えは、同じ曲線を 1 度だけ数えて使い回す（試しの側だけ。値は替わらない）。
段 1〜3 の照らしで止まる形の場合のうち、段 4・5 の側を見る物だけは、照らしを空に差し替えて流す（tooshi=True）。"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["PATH"] = "/nai"                      # git も gh も見つからない形にする
import sys, json, math, shutil, hashlib, subprocess, importlib.util
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "980_s48_yomi_b"))
import tsukuri_b as TS

NISE_MON = '''"""偽の門（試しだけ）。隣の yurushi.json に在る組だけを許す。git は呼ばない"""
import json, os
NISE = True
D = os.path.dirname(os.path.abspath(__file__))
def require_open(han, kumi):
    if [han, kumi] not in json.load(open(D + "/yurushi.json")):
        raise SystemExit("偽の門：許さない " + kumi)
    return "0" * 40
'''
HAN = "f3e581bf41e6be8f880993bbf08a49eeed3b9954"
KUMI = ["980-S-dan%d" % i for i in (1, 2, 3, 4, 5)]
HA, HB = "396af7cabaabbac9051c0e50024ddc693c3e0e0d", "1c440730b26c86713e4a556187ad7f733bd50f0a"
OK, NG = [], []


def miru(na, t, to=""):
    (OK if t else NG).append(na)
    print(("合う  " if t else "外れ  ") + na + ("" if t or not to else f"  {to}"), flush=True)


def main(moto, kotei, hyou, oki):
    oki = os.path.abspath(oki); kotei, hyou = map(os.path.abspath, (kotei, hyou))
    assert not os.path.exists(oki), "空の置き場を渡す"
    ki = oki + "/ki"; ops = ki + "/tools/ops"; checks = ki + "/design/checks"
    os.makedirs(ops)
    for d, f in (("980_s48_yomi_b", ("yomi_b.py", "yomi_b_dan2.py", "yomi_b_s48.py")), ("980_s45_yomi_b", ("yomi_b_s45.py",)), ("980_s5_yomi_b", ("yomi_b_s5.py",))):
        os.makedirs(f"{checks}/{d}")
        for x in f:
            shutil.copy(os.path.join(HERE, "..", d, x), f"{checks}/{d}")
    open(ops + "/open_gate.py", "w").write(NISE_MON)

    def yurusu(*g):
        json.dump([[HAN, x] for x in g], open(ops + "/yurushi.json", "w"))

    def yomikomu(na, michi):
        spec = importlib.util.spec_from_file_location(na, checks + michi)
        m = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(m)
        return m
    P = yomikomu("moto_s45", "/980_s45_yomi_b/yomi_b_s45.py")      # 元の段 4 の台本
    V = yomikomu("yomi_b_s5_utsushi", "/980_s5_yomi_b/yomi_b_s5.py")
    V4, S, D, Y = V.V4, V.S, V.D, V.Y
    yurusu()
    ok = True
    for m in (P.Y, Y):
        f = m.mon()
        ok = ok and f.__code__.co_filename == ops + "/open_gate.py" and f.__globals__.get("NISE") is True and m.ROOT == ki
    try:
        subprocess.run(["git", "--version"]); ok = False
    except OSError:
        pass
    miru("偽の門が使われ、git は呼べない", ok)
    if not ok:
        sys.exit("本物の門に届き得る：流さない")
    TS.moto(os.path.abspath(moto))
    hs = hashlib.sha256(open(hyou, "rb").read()).hexdigest()

    # 定数：格子 60 の名・歩の数・時刻。段 4 までの名の数は、元と同じ
    NA14 = Y.KAMI["S"][1] + D.S_NA + S.NA + V4.NA4
    kz0 = json.load(open(kotei, encoding="utf-8"))
    h60 = D.kazu_no_hyou(kz0, "S2_h_60_3_500")
    miru("格子 60 の 6 本は歩 500、時刻 .25、節点 40", sorted(V.NA5) == sorted(f"S2_{d}_60_{p}_500" for d in "lh" for p in "123")
         and (h60["N"], h60["M"], h60["Nc"], h60["NTH"]) == (60, 500, 40, 2560) and math.isclose(h60["T"], .25, rel_tol=1e-12) and math.isclose(h60["tau"], 5e-4, rel_tol=1e-12), str(h60))
    miru("段 1〜4 の 26 本の数は、元の台本と同じ", len(NA14) == 26 and all(D.kazu_no_hyou(kz0, n) == P.D.kazu_no_hyou(kz0, n) for n in NA14))

    oboe = {}

    def oboeru(m):
        f = m.BN

        def g(c, ga):
            k = (np.asarray(c).tobytes(), float(ga))
            if k not in oboe:
                oboe[k] = f(c, ga)
            return oboe[k]
        m.BN = g
    oboeru(P.Y); oboeru(Y)

    def kami(na, T, tau_h2, ho5):
        saki = f"{oki}/kotei_{na}.json"
        ks, _ = TS.kotei_utsushi(kotei, saki, T=T, tau_h2=tau_h2)
        return dict(path=saki, ks=ks, T=T, tau_h2=tau_h2, na5=V.na5(ho5), t60=f"S2_l_60_1_{ho5}")
    A0 = kami("a", .0125, 1.8, 25)               # 歩 4・9・16・25（全部が時刻 .25 まで）
    A1 = kami("b", .4, 57.6, 15)                 # 歩 4・9・16・15。格子 48 は歩 10、36 は歩 5、24 は歩 2 までが時刻 .25 まで。格子 60 は全部
    MICHI = {1: "o1/dan1", 2: "o2/dan2", 3: "o3/hon", 4: "o4/hon", 5: "o5/hon"}

    def dan_no(n):
        return 1 if n in Y.KAMI["S"][1] else 2 if n in D.S_NA else 3 if n in S.NA else 4 if n in V4.NA4 else 5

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

    def tsukuru(root, name, K, kae=None):
        dan, b = dan_no(name), name.split("_")
        N = int(b[2])
        M = int(b[4]) if dan == 5 else round(K["T"] * N * N / K["tau_h2"])
        T = M * K["tau_h2"] / N**2 if dan == 5 else K["T"]
        TS.N, TS.NC, TS.M = N, 2 * N // 3, M
        q = TS.Moto("_".join(b[:4]), hs, K["ks"], T)
        q.name = q.h["name"] = name
        q.u = [amp(name)] * (M + 1)
        q.um = [10 * v for v in q.u]
        q.h.update(tau=T / M)
        if name.startswith("S3"):
            h = D.kazu_no_hyou(json.load(open(K["path"], encoding="utf-8")), name)
            q.h.update({k: h[k] for k in ("muL", "muH", "ten", "NTH")})
            q.c = [TS.marui(q.ctr, fukintou=True)] * (M + 1)
        if dan >= 3:
            q.h.update(sha256={**S.SHA17, "kotei980.json": K["ks"], **({"kotei980.py": V.KOTEI5} if dan == 5 else {})})
        q.kowasu.append(kaki(M, {3: S.NAGASHITA, 4: V4.NAGASHITA4, 5: HA}.get(dan)))
        if kae:
            kae(q)
        d = f"{root}/{MICHI[dan]}/{name}"
        shutil.rmtree(d, ignore_errors=True)
        q.write(d)

    def moto_tsukuru(na, K):
        root = f"{oki}/{na}"
        for n in NA14 + K["na5"]:
            tsukuru(root, n, K)
        for dan, c in ((4, V4.NAGASHITA4), (5, HA)):
            json.dump(dict(commit=c, dan=dan), open(f"{root}/o{dan}/hajime.json", "w"))
        for dan, c in ((1, "0" * 40), (2, "0" * 40), (3, S.NAGASHITA)):
            json.dump(dict(commit=c, hyou=hs), open(f"{root}/o{dan}/deguchi.json", "w"))
        return root
    moto_a, moto_b = moto_tsukuru("moto_a", A0), moto_tsukuru("moto_b", A1)

    def sonaeru(K):
        """定数のうち、作った入力に合わせる物（数の紙の SHA、段 1・2 の版、格子 60 の歩の数）"""
        yurusu(*KUMI)
        sha12 = {**{x: "0" * 64 for x in TS.DAIHON}, "kotei980.json": K["ks"]}
        for m in (P, V4):
            m.S.SHA17["kotei980.json"] = K["ks"]
            m.BAN12 = {d: dict(commit="0" * 40, sha17=dict(sha12)) for d in (1, 2)}
        V.NA5 = K["na5"]

    HF = "判定不能"
    MI = (None, None)

    def mae_kaku(p, kae=()):
        """段 4 の前の読みの語のファイル。書かない走りは「行も語も無し」"""
        q = {n: dict(row=None, word=None) for n in V4.NA4}
        q.update({n: dict(row=r, word=w) for n, (r, w) in dict(kae).items()})
        json.dump(q, open(p, "w"), ensure_ascii=False)

    def yobu(root, K, han=HA, mae=None):
        sonaeru(K)
        V.main(*[f"{root}/{MICHI[i]}" for i in (1, 2, 3, 4, 5)], han, mae or root + "/mae.json", K["path"], hyou, root + "/out.json")

    def nagasu(na, kae=None, ato=None, K=A0, tooshi=False, mae=(), han=HA, kurabe=False):
        """kae：{名: 関数}。ato：作った後に置き場を触る関数。mae：段 4 の前の語 {名: (行, 語)}。kurabe：先に元の台本で読み、その語を相手に渡し、段 4 までの部分を比べる"""
        root = f"{oki}/{na}"
        shutil.copytree(moto_a if K is A0 else moto_b, root)
        for n, g in (kae or {}).items():
            tsukuru(root, n, K, g)
        if ato:
            ato(root)
        hozon = (P.terashi, V4.terashi)
        if tooshi:
            P.terashi = V4.terashi = lambda *a: []
        try:
            if kurabe:
                sonaeru(K)
                P.main(*[f"{root}/{MICHI[i]}" for i in (1, 2, 3, 4)], K["path"], hyou, root + "/out4.json")
                yobu(root, K, han, root + "/out4.json.shousai.json")
            else:
                mae_kaku(root + "/mae.json", mae)
                yobu(root, K, han)
        finally:
            P.terashi, V4.terashi = hozon
        yomu = lambda f: json.load(open(f, encoding="utf-8"))
        o, sa = yomu(root + "/out.json"), yomu(root + "/out.json.shousai.json")
        if kurabe:
            o4, s4 = yomu(root + "/out4.json"), yomu(root + "/out4.json.shousai.json")
            ji = lambda q: json.dumps(q, ensure_ascii=False, sort_keys=True).replace("（48→60 の組は流していない）", "").replace("（48・60 の組は当てていない）", "")
            g4 = lambda x: {k: v for k, v in x["pairs"].items() if not k.endswith("_48_60")}
            w = [n for n in NA14 if ji(o4["runs"][n]) != ji(o["runs"][n]) or ji(s4[n]) != ji(sa[n])]
            miru(f"段 4 までの部分は元の台本と同じ（{na}）：26 本の行・語・線・訳・note、24→36 と 36→48 の組", not w and ji(g4(o4)) == ji(g4(o)) and (o4["sheets"]["S"]["word"] != "未達" or o["sheets"]["S"]["word"] == "未達"), str(w))
        shutil.rmtree(root)
        return o, sa

    gyou = lambda sa, n: (sa[n]["row"], sa[n]["word"])
    go = lambda o: (o["sheets"]["S"]["row"], o["sheets"]["S"]["word"])
    note = lambda o: o["sheets"]["S"]["note"]
    wake = lambda sa, n: "、".join(sa[n]["wake"])
    chui = lambda sa, n: "、".join(sa[n]["chui"])
    kumi = lambda o, k="l_1": o["pairs"][k + "_48_60"]["kumi"]
    JO = (None, "条件付き")
    t60, t48, t36, t24 = A0["t60"], "S2_l_48_1", "S2_l_36_1", "S2_l_24_1"
    h60n, b60 = "S2_h_60_1_25", A1["t60"]
    rokuhon = A0["na5"]
    ichi = lambda o, sa, *n: all(gyou(sa, x) == (1, HF) and not o["runs"][x]["complete"] for x in n)

    def U(v):
        def f(q):
            q.u = [v] * len(q.u)
            q.um = [10 * v] * len(q.u)
        return f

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

    def ookii(q):
        q.th = q.mp_ = [1.7e308] * len(q.th)
    yuka_ookii = lambda q: setattr(q, "de", [1e-12] * len(q.de))
    nan_u = log_kae(lambda J: TS.rec(J, 3).update(u_rho=math.nan))

    def han_kae(c):
        """出口の記録の版だけを替える"""
        def g(d):
            q = json.load(open(d + "/deguchi.json")); q["commit"] = c
            json.dump(q, open(d + "/deguchi.json", "w"))
        return lambda q: q.kowasu.append(g)

    def json_kae(michi, nuku=(), **k):
        def f(root):
            q = json.load(open(root + michi)); q.update(k)
            for x in nuku:
                del q[x]
            json.dump(q, open(root + michi, "w"))
        return f

    # ---- 1. 段 4 までの部分が元の台本と同じ事（同じ置き場を 2 つの台本で読む）。同じ回で、段 5 の側の出方も見る
    o, sa = nagasu("k_zenbu", kurabe=True)
    miru("全部内：紙の語は「条件付き」まで。行の番号は出さない", go(o) == JO and all(gyou(sa, n) == MI and o["runs"][n]["complete"] for n in NA14 + rokuhon) and len(o["runs"]) == 32,
         str([(n, sa[n]["row"], sa[n]["wake"]) for n in sa if sa[n]["row"] or sa[n]["wake"]]) + note(o))
    miru("全部内：G4 と項目 16 は「判定不能」のまま。「流していない」の字は残らない", "G4 と項目 16 は「判定不能」のまま" in note(o) and "流していない" not in note(o) and "証 6" in note(o))
    miru("全部内：組は 18。48→60 の傾きは 3", len(o["pairs"]) == 18 and all("（通す）" in v["kumi"] and abs(v["katamuki"] - 3) < 1e-6 for v in o["pairs"].values()), str(o["pairs"]))
    o, sa = nagasu("k_sen7_48", {t48: haya_soto}, kurabe=True)
    miru("格子 48 の線 7 の外：紙は未達。格子 60 は読む", go(o) == (4, "未達") and gyou(sa, t48) == (4, "未達") and gyou(sa, t60) == MI and "1.8 以上" in kumi(o), str(sa[t60]))
    o, sa = nagasu("k_sen6_48", {t48: U(amp(t36) * (36 / 48)**1.79)}, kurabe=True)
    miru("36→48 の傾き 1.79：紙は未達", go(o) == (6, "未達") and gyou(sa, t60) == MI, str(sa[t60]))
    o, sa = nagasu("k_yomenai_48", {t48: yuka_ookii}, kurabe=True)
    miru("36→48 が読めない：紙の語は出ない", go(o) == MI and gyou(sa, t48) == (5, HF) and "そろって読めていない" in note(o) and "格子 48 の行 5" in note(o), note(o))
    o, sa = nagasu("k_gyou5_36", {t36: yuka_ookii}, kurabe=True)
    miru("24→36 が読めない：紙の語は出ない", go(o) == MI and gyou(sa, t36) == (5, HF) and gyou(sa, t60) == MI and "格子 36 の行 5" in note(o), note(o))
    o, sa = nagasu("k_gyou2", {t24: U(5e-12)}, kurabe=True, tooshi=True)
    miru("格子 24 が全部の歩で 1e-11 以下：格子 60 も行 2、紙の語は出ない", gyou(sa, t60) == (2, HF) and gyou(sa, "S2_l_60_2_25") == MI and go(o) == MI, str(sa[t60]))
    o, sa = nagasu("k_han_36", {t36: lambda q: q.h["sha256"].update({"theta.py": "1" * 64})}, kurabe=True)
    miru("格子 36 の版の違い：格子 60 は行 1、48→60 の組は出さない。ほかの位置は出る", ichi(o, sa, t36, t48, t60) and kumi(o).startswith("当てていない") and "1.8 以上" in kumi(o, "l_2") and gyou(sa, "S2_l_60_2_25") == MI and "1.8 " not in chui(sa, t60) and go(o) == MI, str(sa[t60]))
    o, sa = nagasu("k_han_24", {t24: han_kae("1" * 40), t60: U(amp(t48) * (48 / 60)**1.79)}, kurabe=True)
    miru("格子 24 の版の違いと 48→60 の傾き 1.79：格子 60 は行 1（行 6 にしない）", ichi(o, sa, t24, t36, t48, t60) and kumi(o).startswith("当てていない") and go(o) == MI and o["runs"][t60]["lines"]["6"]["pass"] is None, str(sa[t60]))
    o, sa = nagasu("k_oki_dan1", ato=json_kae("/o1/deguchi.json", commit="1" * 40), kurabe=True)
    miru("段 1 の置き場の版の違い：格子 60 の 6 本も行 1、訳が出る", ichi(o, sa, *rokuhon) and all(o["pairs"][f"{d}_{p}_48_60"]["kumi"].startswith("当てていない") for d in "lh" for p in "123") and go(o) == MI and "段 1 の置き場の記録の commit" in note(o), note(o))
    s0_kesu = lambda r: shutil.rmtree(r + "/o3/hon/S0_l_48_1")
    o, sa = nagasu("k_s0_nashi", ato=s0_kesu, kurabe=True, tooshi=True)
    miru("格子 48 の S0 が無い：同じ滴の格子 60 は行 1、床は出ない（格子 24 へ落とさない）", ichi(o, sa, *[n for n in rokuhon if "_l_" in n]) and o["runs"][t60]["F"] is None and gyou(sa, h60n) == MI and go(o) == MI, str(sa[t60]))
    o, sa = nagasu("k_hajime4", ato=json_kae("/o4/hajime.json", dan=5), kurabe=True)
    miru("段 4 の hajime.json の違い：格子 48 も 60 も行 1", ichi(o, sa, *V4.NA4, *rokuhon) and go(o) == MI, str(sa[t60]))
    o, sa = nagasu("k_nan_48", {t48: nan_u}, kurabe=True)
    miru("格子 48 が NaN で読めない：格子 60 は行 1", ichi(o, sa, t48, t60) and go(o) == MI and gyou(sa, "S2_l_60_2_25") == MI, str(sa[t60]))
    o, sa = nagasu("k_nan_48_soto", {t48: awase(nan_u, haya_soto)}, kurabe=True)
    miru("格子 48 の NaN と線 7 の外：48 は行 4、60 は行 1、紙は未達", gyou(sa, t48) == (4, "未達") and ichi(o, sa, t60) and go(o) == (4, "未達"), str(sa[t60]))
    o, sa = nagasu("k_sigma_48", {t48: ookii}, kurabe=True)
    miru("格子 48 が行 10：格子 60 は行 1、48→60 の組は出さない", gyou(sa, t48) == (10, HF) and ichi(o, sa, t60) and kumi(o).startswith("当てていない") and go(o) == MI, str(sa[t60]))

    def mae_hikui(v):
        def f(q):
            q.u = [v if k <= 2 else 5e-10 for k in range(len(q.u))]
            q.um = [10 * x for x in q.u]
        return f
    teru = {t24: mae_hikui(5e-12), t36: U(9e-12), t48: U(9e-12), b60: U(9e-12)}
    o, sa = nagasu("k_invalid", teru, K=A1, kurabe=True)
    miru("格子 24 が時刻 .25 まででだけ 1e-11 以下：格子 60 の 1 本と 48→60 の組が INVALID", ichi(o, sa, t48, b60) and kumi(o).startswith("INVALID") and o["pairs"]["l_1_36_48"]["kumi"].startswith("INVALID")
         and gyou(sa, "S2_l_60_2_15") == MI and not kumi(o, "l_2").startswith("INVALID") and go(o) == MI, str(sa[b60]))

    # ---- 2. INVALID の当たらない場合と、線の外
    o, sa = nagasu("invalid_nashi", {**teru, t24: mae_hikui(2e-11)}, K=A1)
    miru("時刻 .25 まで 1e-11 より大きい：INVALID にしない", gyou(sa, b60) == MI and kumi(o).startswith("丸め") and go(o) == JO, str(sa[b60]))

    def soto_a1(q):
        U(9e-12)(q)
        haya_soto(q)
    o, sa = nagasu("invalid_soto", {**teru, b60: soto_a1}, K=A1, mae={t48: (1, HF)})
    miru("INVALID でも格子 60 の線 7 の外は行 4", gyou(sa, b60) == (4, "未達") and not o["runs"][b60]["complete"] and kumi(o).startswith("INVALID") and go(o) == (4, "未達"), str(sa[b60]))

    # ---- 3. 線 6 の 48→60 の組と、床 F
    fine = lambda p: amp(t48) * (48 / 60)**p
    o, sa = nagasu("katamuki_shita", {t60: U(fine(1.79))})
    miru("48→60 の傾き 1.79：行 6、紙は未達", gyou(sa, t60) == (6, "未達") and go(o) == (6, "未達") and "1.8 より小さい" in kumi(o) and o["runs"][t60]["lines"]["6"]["pass"] is False, str(sa[t60]))
    o, sa = nagasu("katamuki_ue", {t60: U(fine(1.81))})
    miru("48→60 の傾き 1.81：内", gyou(sa, t60) == MI and go(o) == JO, str(sa[t60]))
    o, sa = nagasu("marume", {t48: U(9e-12), t60: U(9e-12)})
    miru("細かい方が 1e-11 以下：傾き 0 でも通す", kumi(o).startswith("丸め") and gyou(sa, t60) == MI and go(o) == JO, str(sa[t60]))
    o, sa = nagasu("yomenai", {t60: yuka_ookii})
    miru("細かい方が 100F より小さい：行 5、F の 2 つの分と傾きを書く、紙の語は出ない", gyou(sa, t60) == (5, HF) and go(o) == MI and "F の 2 つの分" in chui(sa, t60) and "格子 60 の行 5" in note(o), str(sa[t60]))
    o, sa = nagasu("yuka_s0", {"S0_l_48_1": U(2e-14)})
    miru("床の S0 の分は、同じ滴の格子 48 の 10 倍", abs(sa[t60]["F_S0"] / 2e-13 - 1) < 1e-9 and abs(sa[h60n]["F_S0"] / 1e-13 - 1) < 1e-9 and gyou(sa, t60) == MI, str(sa[t60]))

    def ato25(v):
        def f(q):
            q.u = [x if k <= 10 else v * x for k, x in enumerate(q.u)]
            q.um = [10 * x for x in q.u]
        return f
    o, sa = nagasu("jikoku25", {t48: ato25(5), "S0_l_48_1": ato25(50)}, K=A1)
    miru("格子 48 の時刻 .25 より後の大きい値は、48→60 の傾きにも床にも入らない", abs(o["pairs"]["l_1_48_60"]["katamuki"] - 3) < 1e-6 and abs(sa[b60]["F_S0"] / 1e-13 - 1) < 1e-9 and go(o) == JO, str(sa[b60]))

    # ---- 4. 格子 60 の線 7・8、有限でない数、欠け（段 4 の決めを段 5 に当てる）
    o, sa = nagasu("sen7", {t60: haya_soto})
    miru("格子 60 の速さが線 7 の外：行 4、紙は未達", gyou(sa, t60) == (4, "未達") and go(o) == (4, "未達"), str(sa[t60]))
    o, sa = nagasu("sen8", {t60: futoi})
    miru("格子 60 の面積が線 8 の外：行 4", gyou(sa, t60) == (4, "未達") and o["runs"][t60]["lines"]["8"]["pass"] is False, str(sa[t60]))
    o, sa = nagasu("gyou2_soto", {t24: U(5e-12), t60: haya_soto}, tooshi=True, mae={t48: (2, HF)})
    miru("線 7 の外は行 2 より先", gyou(sa, t60) == (4, "未達") and gyou(sa, t48) == (2, HF), str(sa[t60]))
    for na, g, k in (("nan_uchi", nan_u, (1, HF)), ("nan_soto", awase(nan_u, haya_soto), (4, "未達")), ("nan_c1_soto", awase(npz_nan("s_002.npz", "c1"), haya_soto), (4, "未達"))):
        o, sa = nagasu(na, {t60: g})
        miru(f"格子 60 の有限でない数（{na}）：行 {k[0]}、note に名が出る", gyou(sa, t60) == k and not o["runs"][t60]["complete"] and "有限でない数（NaN・inf）の欄と歩" in chui(sa, t60) and go(o) == (k if k[0] == 4 else MI), str(sa[t60]))
    sha_chigau = lambda q: q.h["sha256"].update({"theta.py": "0" * 64})
    o, sa = nagasu("nan_atama", {t60: awase(nan_u, sha_chigau, haya_soto)})
    miru("NaN と頭の違いと線 7 の外：行 1", ichi(o, sa, t60) and "ほかの欠けか違いも在る" in wake(sa, t60), str(sa[t60]))
    o, sa = nagasu("nan_han", {t60: awase(nan_u, haya_soto, han_kae(HB))})
    miru("NaN と版の違いと線 7 の外：行 1", ichi(o, sa, t60) and "許しの行の版" in wake(sa, t60), str(sa[t60]))
    o, sa = nagasu("atama_nan_soto", {t60: awase(log_kae(lambda J: J[0]["head"].update(muL=math.nan)), haya_soto)})
    miru("頭の数の欄の NaN と線 7 の外：行 1 で note に書く", ichi(o, sa, t60) and "行 1 のまま。P 統括へ" in chui(sa, t60) and go(o) == MI, str(sa[t60]))
    o, sa = nagasu("nan_t", {t60: npz_nan("st_002.npz", "t")})
    miru("状態の t だけの NaN：読む。note に書く", gyou(sa, t60) == MI and "状態の t に有限でない数" in chui(sa, t60) and go(o) == JO, str(sa[t60]))
    o, sa = nagasu("sigma_uchi", {t60: ookii})
    miru("Σe_n が有限でない、内：行 10、紙の語は出ない", gyou(sa, t60) == (10, HF) and go(o) == MI and kumi(o).startswith("当てていない"), str(sa[t60]))
    o, sa = nagasu("sigma_soto", {t60: awase(ookii, haya_soto)})
    miru("Σe_n が有限でない、線 7 の外：行 4", gyou(sa, t60) == (4, "未達"), str(sa[t60]))
    o, sa = nagasu("yobun", {t60: lambda q: q.kowasu.append(lambda d: shutil.copy(d + "/s_000.npz", d + "/s_026.npz"))})
    miru("歩の並びの外の状態のファイル：行 1", ichi(o, sa, t60) and "歩の並びの外" in wake(sa, t60), str(sa[t60]))
    o, sa = nagasu("died", {t60: log_kae(lambda J: J[:5] + [dict(died=3, why="RuntimeError: stop")])})
    miru("途中で止まった：行 1", ichi(o, sa, t60) and "途中で止まった" in note(o) and go(o) == MI, str(sa[t60]))
    o, sa = nagasu("nashi60", ato=lambda r: shutil.rmtree(r + "/o5/hon/" + t60))
    miru("格子 60 の 1 本が無い：行 1、紙の語は出ない", ichi(o, sa, t60) and go(o) == MI and kumi(o).startswith("当てていない") and gyou(sa, h60n) == MI, str(sa[t60]))
    o, sa = nagasu("c48_nashi_soto", {t60: haya_soto}, ato=lambda r: shutil.rmtree(r + "/o4/hon/" + t48), mae={t48: (1, HF)})
    miru("格子 48 の相手が無くても、格子 60 の線 7 の外は行 4", gyou(sa, t60) == (4, "未達") and gyou(sa, t48) == (1, HF), str(sa[t60]))

    def nagai(q):
        q.h.update(T=2 * q.h["T"], tau=2 * q.h["tau"])
    o, sa = nagasu("jikoku", {t60: nagai})
    miru("格子 60 の頭の時刻が、歩の数から出る値と違う：行 1", ichi(o, sa, t60) and "head の T" in wake(sa, t60), str(sa[t60]))

    # ---- 5. 段 5 の版（2 つのうち、許しの行の 1 つ）
    o, sa = nagasu("han_1hon", {t60: han_kae(HB)})
    miru("1 本だけもう 1 つの版：その 1 本だけが行 1、P 統括へと分かる", ichi(o, sa, t60) and "もう 1 つの版" in wake(sa, t60) and "P 統括へ" in wake(sa, t60) and all(gyou(sa, n) == MI for n in rokuhon if n != t60) and go(o) == MI, str(sa[t60]))
    o, sa = nagasu("han_shiranai", {t60: han_kae("1" * 40)})
    miru("1 本だけ知らない版：その 1 本だけが行 1", ichi(o, sa, t60) and "もう 1 つの版" not in wake(sa, t60) and gyou(sa, h60n) == MI, str(sa[t60]))
    zenbu_b = {n: han_kae(HB) for n in rokuhon}
    o, sa = nagasu("han_b", zenbu_b, ato=json_kae("/o5/hajime.json", commit=HB), han=HB)
    miru("6 本ともう 1 つの版、許しの行もその版：読む", all(gyou(sa, n) == MI for n in rokuhon) and go(o) == JO and o["inputs"]["han5"] == HB, str(sa[t60]))
    o, sa = nagasu("han_b_yurushi_a", zenbu_b, ato=json_kae("/o5/hajime.json", commit=HB), han=HA)
    miru("6 本ともう 1 つの版、許しの行は違う版：6 本が行 1", ichi(o, sa, *rokuhon) and go(o) == MI, str(sa[t60]))
    for na, g in (("dan", json_kae("/o5/hajime.json", dan=4)), ("commit", json_kae("/o5/hajime.json", commit=HB)), ("nashi", lambda r: os.remove(r + "/o5/hajime.json"))):
        o, sa = nagasu("hajime5_" + na, ato=g)
        miru(f"段 5 の hajime.json の違い（{na}）：6 本が行 1、出力は出る", ichi(o, sa, *rokuhon) and all("読み直しの前に P 統括へ" in wake(sa, n) for n in rokuhon) and all(gyou(sa, n) == MI for n in NA14), str(sa[t60]))
    o, sa = nagasu("sha_kotei4", {t60: lambda q: q.h["sha256"].update({"kotei980.py": S.SHA17["kotei980.py"]})})
    miru("格子 60 の頭の kotei980.py が段 4 の版の中身：行 1", ichi(o, sa, t60) and "kotei980.py" in wake(sa, t60), str(sa[t60]))
    o, sa = nagasu("sha_hoka", {t60: sha_chigau})
    miru("格子 60 の頭のほかの 16 ファイルの違い：行 1", ichi(o, sa, t60) and "theta.py" in wake(sa, t60), str(sa[t60]))

    # ---- 6. 止まる形。何を開いたかも見る
    yomareta, kiku = [], [False]

    def hook(ev, a):
        if kiku[0] and ev in ("open", "os.listdir", "os.scandir") and a and isinstance(a[0], (str, bytes)):
            yomareta.append(os.fsdecode(a[0]))
    sys.addaudithook(hook)

    def tomaru(na, ta, ji, kae=None, ato=None, mae=(), han=HA, yurushi=KUMI, made=0):
        """止まり、訳に ji が在り、何も書かず、段 made より後の走りを開かない"""
        root = f"{oki}/t_{na}"
        shutil.copytree(moto_a, root)
        for n, g in (kae or {}).items():
            tsukuru(root, n, A0, g)
        mae_kaku(root + "/mae.json", mae)
        if ato:
            ato(root)
        sonaeru(A0); yurusu(*yurushi)
        yomareta.clear(); kiku[0] = True
        try:
            V.main(*[f"{root}/{MICHI[i]}" for i in (1, 2, 3, 4, 5)], han, root + "/mae.json", A0["path"], hyou, root + "/out.json"); e = None
        except SystemExit as x:
            e = str(x)
        finally:
            kiku[0] = False
        yomanai = tuple(f"{root}/{MICHI[i]}/" for i in range(made + 1, 6))
        yonda = all(any(p.startswith(f"{root}/{MICHI[i]}/") for p in yomareta) for i in range(1, made + 1))
        nani_mo = han != HA or len(yurushi) < 5
        miru(ta, e is not None and ji in e and yonda and not any(p.startswith(yomanai) for p in yomareta) and not os.path.exists(root + "/out.json")
             and not (nani_mo and any(p.startswith((root + "/", A0["path"], hyou)) for p in yomareta)), str(e))
        shutil.rmtree(root)
    oku = lambda t: (lambda r: open(r + "/mae.json", "w").write(t))
    tomaru("mae_nashi", "段 4 の前の読みのファイルが無い：走りを読まない", "無いか読めない", ato=lambda r: os.remove(r + "/mae.json"))
    tomaru("mae_kowareta", "段 4 の前の読みのファイルが読めない：走りを読まない", "無いか読めない", ato=oku("{"))
    tomaru("mae_tarinai", "段 4 の前の読みに 1 本足りない：走りを読まない", t48, ato=json_kae("/mae.json", nuku=(t48,)))
    tomaru("mae_ran", "段 4 の前の読みの 1 本に word の欄が無い：走りを読まない", t48, ato=json_kae("/mae.json", **{t48: dict(row=None)}))
    tomaru("mae_hen", "段 4 の前の読みの行と語の組が表に無い：走りを読まない", "語の表に無い", mae={t48: (4, HF)})
    tomaru("mae_chigau", "段 4 の語が前と違う（前は未達、今は無し）：段 5 を開かない", "段 4 の前の読みと違う", mae={t48: (4, "未達")}, made=4)
    tomaru("mae_chigau2", "段 4 の語が前と違う（前は無し、今は行 5）：段 5 を開かない", "段 4 の前の読みと違う", kae={t48: yuka_ookii}, made=4)
    tomaru("mae_chigau36", "前の読みのファイルに在る段 2 の走りの語が違う：段 5 を開かない", t36, mae={t36: (5, HF)}, made=4)
    tomaru("terashi_dan2", "段 2 の語が前の投稿と違う：段 4・5 を開かない", "段 1〜3 の語が、前の読みと違う", kae={t36: haya_soto_36}, made=3)
    tomaru("oki_dan3", "段 3 の置き場の版の違い：走りを読まない", "段 3 の置き場の記録", ato=json_kae("/o3/deguchi.json", commit="1" * 40))
    for na, c in (("nagai", "1" * 40), ("mijikai", HA[:8])):
        tomaru("han_" + na, f"段 5 の版の引数が 2 つのどちらでもない（{na}）：何も開かない", "段 5 の版の引数", han=c)
    for g in KUMI:
        tomaru("mon_" + g, f"許し {g} が無い：何も開かない", "許しが無い", yurushi=[x for x in KUMI if x != g])
    print(f"合う {len(OK)}・外れ {len(NG)}")
    sys.exit(1 if NG else 0)


def haya_soto_36(q):
    q.um = [1e-3] * len(q.um)


if __name__ == "__main__":
    main(*sys.argv[1:])
