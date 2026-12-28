"""段 2 の読みの台本 yomi_b_dan2.py の試し。作った入力と、偽の門だけ。実の走りの物・本物の門・git・網は使わない。
python -I tameshi_b_dan2.py <moto> <kotei980.json> <980_LINES.md> <空の置き場> [場合の名の頭 ...]
名の頭を渡すと、その場合だけを流して終わる（作りの途中だけ。版の確かめは、渡さずに全部）。
moto：段 1 の試しの 5 つ（git で取り出した ba.py・a14.py・curve.py・t4.py・bn980.py）と、980_dai/mondai980.py。
作った走りは、格子 24 が歩 4・節点 16（dan1）、格子 36 が歩 9・節点 24（dan2）。数の紙は T だけ（場合 jikoku25 は tau_h2 も）を替えた写し。
全部が線の内の元の置き場を 1 度だけ作り、場合ごとには、替えた走りだけを作り直して、ほかは道の別名で指す。"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["PATH"] = "/nai"                      # git も gh も見つからない形にする
import sys, json, math, shutil, hashlib, subprocess, importlib.util, ast, zipfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tsukuri_b as TS
import tameshi_b as T1                            # 偽の門の字（NISE_MON）

HAN, GS, GM = "f3e581bf41e6be8f880993bbf08a49eeed3b9954", "980-S-dan2", "980-M4abc-dan2"
G1 = "980-S-dan1"
OK, NG = [], []


def miru(na, t, to=""):
    (OK if t else NG).append(na)
    print(("合う  " if t else "外れ  ") + na + (f"  {to}" if to else ""), flush=True)


def load(na, f):
    s = importlib.util.spec_from_file_location(na, f)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


def main(moto, kotei, hyou, oki, *ONLY):
    oki = os.path.abspath(oki); kotei, hyou = map(os.path.abspath, (kotei, hyou))
    assert not os.path.exists(oki), "空の置き場を渡す"
    ki = oki + "/ki"; ops = ki + "/tools/ops"; doc = ki + "/design/checks/980_yomi_b"
    os.makedirs(ops); os.makedirs(doc); shutil.copy(HERE + "/yomi_b.py", doc); shutil.copy(HERE + "/yomi_b_dan2.py", doc)
    open(ops + "/open_gate.py", "w").write(T1.NISE_MON)

    def yurusu(*g):
        json.dump([[HAN, x] for x in g], open(ops + "/yurushi.json", "w")); open(ops + "/kiroku.txt", "w").close()

    D = load("yomi_b_dan2_utsushi", doc + "/yomi_b_dan2.py"); Y = D.Y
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
    BN0, memo = Y.BN, {}

    def bn(c, g):
        k = (c.tobytes(), g)
        if k not in memo:
            memo[k] = BN0(c, g)
        return memo[k]
    Y.BN = bn

    def b_n(c):
        return float(TS.MO["bn"](c, TS.GA)[0])

    # ---- 走り 1 本を作る。替え方は write の前に元の数へ当てる
    def tsukuru_1(name, saki, ks, T, tau_h2, kae=None):
        kata, drop, n, pos = name.split("_"); n = int(n)
        TS.N, TS.NC, TS.M = n, 2 * n // 3, round(T * n * n / tau_h2)
        M = TS.M
        q = TS.Moto(name.replace("MC", "MA"), hs, ks, T)
        q.name = q.h["name"] = name
        q.h.update(kind=kata, tau=T / M)
        if kata in ("S3", "MC"):
            mu = dict(muL=1e-4, muH=.01) if drop == "l" else dict(muL=.01, muH=1e-4)
            q.h.update(mu, ten=256)
        q.h["NTH"] = q.h["ten"] * TS.NC
        if q.kata == "MA":
            q.c = [TS.marui(q.ctr, yama=a, m=2) for a in np.linspace(.05, .01, M + 1)]
            q.c[0] = hajime_M(q.ctr, TS.NC)      # 始めの曲線は、表の形
            q.L = [TS.nagasa(c) for c in q.c]
            q.Phi, q.s = [.005] * M, [1e-9 * (-1)**i for i in range(M)]
            q.ws, q.we, q.drop = [1e-12 * (-1)**i for i in range(M)], [1e-12] * M, [1e-13] * M
        else:
            if kata == "S3":
                q.c = [TS.marui(q.ctr, fukintou=True)] * (M + 1)
            a = 1e-13
            if kata == "S2":                     # 格子 36 の最大は B_N/4、格子 24 の相手は、傾き 2
                a = b_n(c36(pos)) / 4
                if n == 24:
                    a *= 1.5**2
            q.u = [a * min(1., .5 * k) for k in range(M + 1)]
            q.um = [10 * v for v in q.u]
            q.ws, q.we, q.drop, q.s = [a * 1e-16] * M, [a * 1e-16] * M, [1e-33] * M, [0.] * M
        if kae:
            kae(q)
        q.write(saki)
        return q

    # M4 の始めの曲線は、流す側の mondai980.py の koutouka（その関数だけを取り出す）で作り、読みの台本の式とは別にする
    src = open(os.path.join(os.path.abspath(moto), "mondai980.py"), encoding="utf-8").read()
    fn = next(n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == "koutouka")
    ns = {"np": np}
    exec(compile(ast.Module([fn], []), "koutouka", "exec"), ns)
    kz0 = json.load(open(kotei, encoding="utf-8"))["M"]
    ka, R0 = kz0["katachi"]["v"], kz0["R"]["v"]

    def hajime_M(ctr, n):
        qq = 1 / np.sqrt(1 + sum(a * a for _, a, _ in ka) / 2)
        return TS.hokan(ns["koutouka"](lambda t: ctr + R0 * qq * (1 + sum(a * np.cos(m * (t - p)) for m, a, p in ka)) * np.exp(1j * t), n))

    def c36(pos):
        """同じ位置の、格子 36 の曲線（相手の速さの大きさも、格子 36 の B_N から決める）"""
        nc, TS.NC = TS.NC, 24
        c = TS.marui(complex(*(.5 + np.array(TS.ICHI[pos]) / 36)), fukintou=True)
        TS.NC = nc
        return c

    NA = [("dan1", n) for n in D.AITE] + [("dan2", n) for n in D.S_NA + D.M_NA]
    motos = {}

    def okiba(na, kae, kw=None):
        """場合の置き場を作る。kw を渡すと、数の紙の写しを替え、全部の走りを作り直す"""
        d = f"{oki}/{na}"
        os.makedirs(d + "/dan1"); os.makedirs(d + "/dan2")
        kw = kw or {}
        T, th = kw.get("T", TS.M0 * 1.8 / 576), kw.get("tau_h2", 1.8)
        ks, _ = TS.kotei_utsushi(kotei, d + "/kotei980.json", T=T, tau_h2=th)
        o = {}
        for dan, n in NA:
            if na == "moto" or kw or n in kae:
                o[n] = tsukuru_1(n, f"{d}/{dan}/{n}", ks, T, th, kae.get(n))
            else:
                os.symlink(f"{oki}/moto/{dan}/{n}", f"{d}/{dan}/{n}")
                o[n] = motos[n]
        return d, o

    kiroku, kiku = [], [False]

    def hook(ev, a):
        if kiku[0] and ev in ("open", "os.listdir", "os.scandir") and a and isinstance(a[0], (str, bytes)):
            kiroku.append(os.fsdecode(a[0]))
    sys.addaudithook(hook)

    def yomu(d, out="/out.json", hy=hyou):
        kiroku.clear(); kiku[0] = True
        try:
            D.main(d + "/dan1", d + "/dan2", d + "/kotei980.json", hy, d + out)
        finally:
            kiku[0] = False
        return json.load(open(d + out)), json.load(open(d + out + ".shousai.json"))

    TS.M0 = 4
    yurusu(GS, G1, GM)
    d0, motos = okiba("moto", {})
    for t in "lh":                               # 読んではいけない dan1 の S1。開けば記録に残る
        os.makedirs(f"{d0}/dan1/S1_{t}_24_1")
        open(f"{d0}/dan1/S1_{t}_24_1/log", "w").write("yomanai\n")

    # ---- 場合。名 -> (替え方, 期待 {走り: (外の線, 行, 語, complete)}, 紙 S, 紙 MA, 紙の note に在る字)
    B = {}
    NASHI = (None, None)

    def baai(na, kae, ki, S=NASHI, MA=NASHI, ji=(), kw=None):
        B[na] = (kae, ki, S, MA, ji, kw)

    kae1 = lambda x, i, v: [v if j == i else w for j, w in enumerate(x)]
    oku = lambda **k: lambda q: [setattr(q, a, v(q) if callable(v) else v) for a, v in k.items()]
    V = lambda q: q.mae(len(q.Phi))
    nm = lambda q: len(q.Phi)
    FM, FS, HAN_ = (5, "未達"), (4, "未達"), "判定不能"
    A, C = "MA_l_36_2", "MC_h_36_1"
    baai("zenbu", {}, {}, ji=("合格の語は出さない", "当てていない"))
    for t in (A, C):
        k = t[:2]
        baai("sen1_" + k, {t: oku(s=lambda q: kae1(q.s, 1, 5e-4 * V(q)), Phi=lambda q: kae1(q.Phi, 1, 0.))}, {t: ("1", *FM, True)}, MA=FM)
    baai("sen1a", {A: oku(yohaku=lambda q: kae1(q.yohaku, 1, 5e-4 * V(q)), Phi=lambda q: kae1(q.Phi, 1, 1e-3 * V(q)))}, {A: ("1a", *FM, True)}, MA=FM)
    baai("sen2", {A: oku(ws=lambda q: [-4.5e-5 * V(q) / nm(q)] * nm(q), s=lambda q: [9.8e-4 * V(q) / nm(q)] * nm(q))}, {A: ("2", *FM, True)}, MA=FM)
    baai("sen3", {C: oku(drop=lambda q: kae1(q.drop, 2, .02 * V(q)))}, {C: ("3", *FM, True)}, MA=FM)
    baai("sen4", {A: oku(s=lambda q: [-1.5e-3 * V(q), 1.5e-3 * V(q)] + [0.] * (nm(q) - 2))}, {A: ("4", *FM, True)}, MA=FM)
    baai("sen4_uchi", {A: oku(s=lambda q: [-.99e-3 * V(q), .99e-3 * V(q)] + [0.] * (nm(q) - 2))}, {})
    baai("gyou3", {A: oku(Phi=lambda q: [1e-4] * nm(q))}, {A: ("", 3, HAN_, True)}, MA=(3, HAN_))
    baai("gyou4", {C: oku(we=lambda q: [6e-5 * V(q)] * nm(q))}, {C: ("", 4, HAN_, True)}, MA=(4, HAN_))

    S2, P, S3, S0 = "S2_h_36_2", "S2_h_24_2", "S3_l_36_1", "S0_h_24_1"
    bnn = lambda x: lambda q: setattr(q, "u", kae1(q.u, 2, x * b_n(q.c[0])))
    baai("sen7_u", {S3: bnn(1.03)}, {S3: ("7", *FS, True)}, S=FS)
    baai("sen7_uchi", {S3: bnn(1.01)}, {})
    baai("sen7_haya_S3", {S3: oku(um=lambda q: kae1(q.um, 3, 6.21e-4))}, {S3: ("7", *FS, True)}, S=FS)
    baai("sen7_haya_uchi", {S3: oku(um=lambda q: kae1(q.um, 3, 6.19e-4))}, {})
    enn = lambda i, e: oku(c=lambda q: kae1(q.c, i, TS.marui(q.ctr, TS.R * (1 + e), fukintou=True)))
    baai("sen8_S3", {S3: enn(3, 1e-5)}, {S3: ("8", *FS, True)}, S=FS)
    baai("sen8_S2", {S2: enn(3, 1e-5)}, {S2: ("8", *FS, True)}, S=FS)

    def u2(fine, coarse):
        """格子 36 の最大を fine、格子 24 の相手の最大を coarse に。fine・coarse は、格子 36 の B_N/4 を a とした値"""
        def f(q):
            a = max(q.u) / (1.5**2 if q.h["N"] == 24 else 1.)
            top = fine(a) if q.h["N"] == 36 else coarse(a)
            q.u = [top * min(1., .5 * k) for k in range(len(q.u))]
            q.um = [10 * v for v in q.u]
        return f
    onaji = lambda a: a
    for na, p, gai in (("sen6_181", 1.81, False), ("sen6_179", 1.79, True)):
        g = u2(onaji, lambda a, p=p: a * 1.5**p)
        baai(na, {S2: g, P: g}, {S2: ("6", 6, "未達", True)} if gai else {}, S=(6, "未達") if gai else NASHI)
    g = u2(lambda a: 1e-11, lambda a: 1.2e-11)
    baai("sen6_marume", {S2: g, P: g}, {}, ji=("丸めに届いた",))
    s0u = oku(u=lambda q: [0, 0, 2e-12, 0, 0], um=lambda q: [0.] * 5, Phi=lambda q: [1e-30] * 4)
    for na, x, yomenai in (("sen6_100F_shita", 1.9e-9, True), ("sen6_100F_ue", 2.2e-9, False)):
        g = u2(lambda a, x=x: x, lambda a, x=x: x * 1.5)     # 傾き 1：読めれば外
        baai(na, {S2: g, P: g, S0: s0u}, {S2: ("", 5, HAN_, True)} if yomenai else {S2: ("6", 6, "未達", True)},
             S=(5, HAN_) if yomenai else (6, "未達"), ji=("傾き 1.0000",))
    g = u2(onaji, lambda a: 1e-11)
    baai("gyou2", {P: g}, {S2: ("", 2, HAN_, True)}, S=(2, HAN_), ji=("線 6 は当てていない：格子 24",))
    baai("sen8_to_gyou2", {P: g, S2: lambda q, g=g: (g(q), enn(3, 1e-5)(q))}, {S2: ("8", *FS, True)}, S=FS)

    def ato(f):
        return lambda q: q.ato.append(f)

    def kw_(f):
        return lambda q: q.kowasu.append(f)
    rec = TS.rec
    kake = lambda *n: {k: ("", 1, HAN_, False) for k in n}
    KK = (1, HAN_)
    shi = lambda J: J[:5] + [dict(died=3, why="RuntimeError: stop line not reached")]
    nan_ran = lambda J: rec(J, 2)["kn"].update(work_s=math.nan)
    died_na = lambda t: {t: ("", 2, "未達", False)}
    baai("shinda_M", {A: ato(shi)}, died_na(A), MA=(2, "未達"))
    baai("shinda_MC", {C: ato(shi)}, died_na(C), MA=(2, "未達"))
    baai("nan_M", {A: ato(nan_ran)}, died_na(A), MA=(2, "未達"))
    baai("nan_st_M", {A: kw_(lambda d: np.savez(d + "/st_002.npz", cm=np.full(24, math.nan + 0j), ym=np.ones(5)))}, died_na(A), MA=(2, "未達"))
    baai("shinda_to_kake", {A: ato(shi), "MA_h_36_1": ato(lambda J: J[:-1])}, {**died_na(A), **kake("MA_h_36_1")}, MA=(2, "未達"))
    baai("shinda_chigau_head", {A: lambda q: (q.ato.append(shi), q.h.update(rL=.002))}, died_na(A), MA=(2, "未達"), ji=("頭の違い",))

    def kakikake(d):
        with open(d + "/log", "a") as f:
            f.write('{"died": 3, "wh')
    baai("shinda_kakikake", {A: kw_(kakikake)}, died_na(A), MA=(2, "未達"))
    nan_st = lambda d: np.savez(d + "/st_002.npz", cm=np.full(24, math.nan + 0j), ym=np.ones(5))
    nuku = lambda J: rec(J, 4)["E_step"].pop("visc") and None
    baai("nan_area_M", {A: ato(lambda J: rec(J, 2).update(area=math.nan))}, died_na(A), MA=(2, "未達"))
    baai("nan_to_kake_M", {A: lambda q: q.ato.extend([nan_ran, nuku])}, kake(A), MA=KK, ji=("NaN", "ほかの欠けも在る"))
    baai("nan_st_to_kake_M", {A: lambda q: q.kowasu.extend([nan_st, lambda d: os.remove(d + "/s_003.npz")])}, kake(A), MA=KK, ji=("NaN",))
    baai("nan_st_S", {S2: kw_(nan_st)}, kake(S2), S=KK, ji=("NaN",))
    baai("shinda_S", {S2: ato(shi)}, kake(S2), S=KK)
    baai("nan_S", {S3: ato(nan_ran)}, kake(S3), S=KK, ji=("NaN",))
    baai("kake_ho", {S2: ato(lambda J: [q for q in J if q.get("rec", {}).get("k") != 3])}, kake(S2), S=KK)
    baai("kake_ran", {C: ato(nuku)}, kake(C), MA=KK)
    baai("kake_dir", {A: kw_(lambda d: os.rename(d, d + ".doko"))}, kake(A), MA=KK)
    baai("kake_owari", {S3: ato(lambda J: J[:-1])}, kake(S3), S=KK)
    baai("kake_to_FAIL", {S3: ato(lambda J: J[:-1]), S2: enn(3, 1e-5)}, {**kake(S3), S2: ("8", *FS, True)}, S=FS, ji=("読めない走り",))
    # ---- dan1 の相手
    S2h = [f"S2_h_36_{p}" for p in "123"]
    D1 = "dan1 の読めない走り"
    baai("kake_S0", {S0: ato(lambda J: J[:-1])}, kake(*S2h), S=KK, ji=(D1,))
    baai("S0_sha", {S0: kw_(TS.log_kaeru)}, kake(*S2h), S=KK, ji=(D1, "SHA-256"))
    baai("aite_owari", {P: ato(lambda J: J[:-1])}, kake(S2), S=KK, ji=(D1,))
    baai("aite_shinda", {P: ato(shi)}, kake(S2), S=KK, ji=(D1,))
    baai("aite_nan", {P: ato(lambda J: rec(J, 3).update(u_rho=math.nan))}, kake(S2), S=KK, ji=(D1,))
    baai("aite_head", {P: lambda q: q.h.update(load=True)}, kake(S2), S=KK, ji=(D1,))
    baai("aite_sha", {P: kw_(TS.log_kaeru)}, kake(S2), S=KK, ji=(D1, "SHA-256"))
    baai("aite_deguchi_nai", {P: kw_(lambda d: os.remove(d + "/deguchi.json"))}, kake(S2), S=KK, ji=(D1,))
    baai("aite_joutai_nashi", {P: kw_(lambda d: os.remove(d + "/s_002.npz"))}, {})      # 状態は開かないので、替わらない
    baai("aite_kake_to_FAIL", {S2: enn(3, 1e-5), P: ato(lambda J: J[:-1])}, {S2: ("8", *FS, False)}, S=FS, ji=(D1,))
    # ---- 頭と始めの照らし
    baai("ten_S3", {S3: lambda q: q.h.update(NTH=64 * 24)}, kake(S3), S=KK)
    baai("ten_MC", {C: lambda q: q.h.update(NTH=64 * 24)}, kake(C), MA=KK)
    baai("mu_S3", {S3: lambda q: q.h.update(muL=.01)}, kake(S3), S=KK)
    baai("center", {A: lambda q: q.h.update(center=[.5, .5])}, kake(A), MA=KK)
    baai("force", {A: lambda q: q.h.update(force=True)}, kake(A), MA=KK)
    baai("hyou", {A: lambda q: q.h.update(hyou="0" * 64)}, kake(A), MA=KK)
    baai("kotei_sha", {S2: lambda q: q.h["sha256"].update({"kotei980.json": "0" * 64})}, kake(S2), S=KK)
    baai("hosuu", {A: lambda q: q.h.update(M=10, tau=q.h["T"] / 10)}, kake(A), MA=KK)
    baai("load", {S2: lambda q: q.h.update(load=True)}, kake(S2), S=KK, ji=("load",))
    baai("deep", {A: lambda q: q.h.update(DEEP=1)}, kake(A), MA=KK, ji=("DEEP",))
    baai("cq", {S3: lambda q: q.h.update(CQ=.02)}, kake(S3), S=KK, ji=("CQ",))
    baai("kazu", {C: lambda q: q.h.update(kazu={})}, kake(C), MA=KK, ji=("kazu",))
    shigoto = lambda J: rec(J, 2).update(work=1e-9)
    baai("work_M", {A: ato(shigoto)}, kake(A), MA=KK, ji=("work",))
    baai("work_S", {S2: ato(shigoto)}, kake(S2), S=KK, ji=("work",))
    baai("start_sha", {A: ato(lambda J: J[0]["head"].update(start_sha256="0" * 64))}, kake(A), MA=KK, ji=("start_sha256",))
    baai("katachi_S", {S2: lambda q: setattr(q, "c", [TS.marui(q.ctr)] * len(q.c))}, kake(S2), S=KK, ji=("表の形",))
    baai("katachi_M", {A: lambda q: q.c.__setitem__(0, TS.marui(q.ctr, yama=.05, m=2))}, kake(A), MA=KK, ji=("表の形",))
    baai("cells_nai", {S3: ato(lambda J: rec(J, 2).pop("cells") and None)}, kake(S3), S=KK, ji=("cells",))

    # ---- 決め 11〜19
    def jkae(fn, f):
        """書いた後の JSON の 1 ファイルを直す"""
        def g(d):
            q = json.load(open(f"{d}/{fn}"))
            f(q)
            json.dump(q, open(f"{d}/{fn}", "w"))
        return g

    def nkae(fn, **kw):
        """状態のファイルの配列を替える（値は、元の配列から作る関数）"""
        def g(d):
            with np.load(f"{d}/{fn}") as z:
                q = dict(z)
            q.update({k: v(q[k]) for k, v in kw.items()})
            np.savez(f"{d}/{fn}", **q)
        return g

    def hitotsu(v):
        v = v.astype(complex if v.dtype.kind == "c" else float)
        v[0] = math.nan
        return v

    def mon_kesu(d):
        open(d + "/gate.jsonl", "w").write(json.dumps(dict(k=2)) + "\n")
        jkae("deguchi.json", lambda q: q.update(gate_sha256=hashlib.sha256(open(d + "/gate.jsonl", "rb").read()).hexdigest()))(d)

    def futatsu(a=(), k=()):
        return lambda q: (q.ato.extend(a), q.kowasu.extend(k))

    kesu = lambda f: lambda d: os.remove(f"{d}/{f}")
    s003 = kesu("s_003.npz")
    HOKA = ("ほかの欠けか違い",)
    for na, a, k in (("joutai", (), (s003,)), ("deguchi", (), (kesu("deguchi.json"),)), ("mon", (), (mon_kesu,)),
                     ("area", (lambda J: rec(J, 3).update(area=rec(J, 3)["area"] * 1.01),), ()),
                     ("cells", (lambda J: rec(J, 3).update(cells=[1, 0]),), ()), ("work", (shigoto,), ()),
                     ("atama", (lambda J: J[0]["head"].update(load=True),), ()),
                     ("lines", (lambda J: [q for q in J if "lines" not in q],), ())):
        baai("k11_" + na, {A: futatsu((nan_ran,) + a, k)}, died_na(A), MA=(2, "未達"), ji=HOKA)
    baai("k11_ho", {A: futatsu((nan_ran, lambda J: [q for q in J if q.get("rec", {}).get("k") != 3]))}, kake(A), MA=KK, ji=("歩が欠けた",))
    baai("k11_owari", {A: futatsu((nan_ran, lambda J: J[:-1]))}, kake(A), MA=KK, ji=("done",))
    baai("k12_M", {A: kw_(nkae("s_000.npz", c1=hitotsu))}, died_na(A), MA=(2, "未達"), ji=("NaN",))
    baai("k12_S", {S2: kw_(nkae("s_000.npz", c1=hitotsu))}, kake(S2), S=KK, ji=("NaN",))
    # 決め 46：NaN を持てる cells は整数の型でないので、型の違いの行 1 が先
    baai("k6_cells_nan", {A: kw_(nkae("s_002.npz", cells=hitotsu))}, kake(A), MA=KK, ji=("NaN", "cells の型が違う"))
    # 決め 13：相手
    for na, f in (("name", kw_(jkae("deguchi.json", lambda q: q.update(name="x")))), ("steps", kw_(jkae("deguchi.json", lambda q: q.update(steps=3)))),
                  ("lines", ato(lambda J: [q for q in J if "lines" not in q])), ("start", ato(lambda J: J[0]["head"].pop("start_sha256") and None))):
        baai("k13_S0_" + na, {S0: f}, kake(*S2h), S=KK, ji=(D1,))
        baai("k13_P_" + na, {P: f}, kake(S2), S=KK, ji=(D1,))
    baai("k13_P_name_to_FAIL", {P: kw_(jkae("deguchi.json", lambda q: q.update(name="x"))), S2: enn(3, 1e-5)}, {S2: ("8", *FS, False)}, S=FS, ji=(D1,))
    # 決め 13：段 2 の走り
    for t, mk in ((A, dict(MA=KK)), (S3, dict(S=KK))):
        for na, f, j in (("sha_nai", kw_(jkae("deguchi.json", lambda q: q.pop("log_sha256"))), "log_sha256"),
                         ("name", kw_(jkae("deguchi.json", lambda q: q.update(name="x"))), "name か steps"),
                         ("steps", kw_(jkae("deguchi.json", lambda q: q.update(steps=8))), "name か steps"),
                         ("lines", ato(lambda J: [q for q in J if "lines" not in q]), "lines")):
            baai(f"k13_{t[:2]}_{na}", {t: f}, kake(t), **mk, ji=(j,))
    baai("k13_bn_name", {S3: kw_(jkae("bn.json", lambda q: q.update(name="x")))}, kake(S3), S=KK, ji=("bn.json の name",))
    # 決め 14：語がどれでも NaN は note に
    baai("k14_shinda", {A: futatsu((shi,), (nan_st,))}, died_na(A), MA=(2, "未達"), ji=("NaN",))
    baai("k14_atama_S", {S2: futatsu((lambda J: J[0]["head"].update(load=True),), (nan_st,))}, kake(S2), S=KK, ji=("NaN",))
    baai("k14_aite", {P: ato(lambda J: (J[0]["head"].update(load=True), rec(J, 3).update(u_rho=math.nan)) and None)}, kake(S2), S=KK, ji=("有限でない数",))
    # 決め 17：門の歩
    baai("k17_M", {A: kw_(mon_kesu)}, kake(A), MA=KK, ji=("gate.jsonl",))
    baai("k17_S", {S2: kw_(mon_kesu)}, kake(S2), S=KK, ji=("gate.jsonl",))
    baai("k17_joutai_nan", {A: futatsu((), (nan_st, mon_kesu))}, kake(A), MA=KK, ji=("NaN",))
    # 決め 18：使わない欄は見ない。頭の使う欄は見る
    baai("k18_tsukawanai", {A: futatsu((lambda J: rec(J, 0).update(e_L=math.nan), lambda J: J[0]["head"].update(theta=math.nan)), (s003,))}, kake(A), MA=KK)
    baai("k18_atama", {A: ato(lambda J: J[0]["head"].update(rL=math.nan))}, died_na(A), MA=(2, "未達"), ji=("NaN",))
    # 決め 19：S2 の走り自身の欠けは、線 8 が外でも行 1
    baai("k19_jibun", {S2: lambda q: (enn(3, 1e-5)(q), q.kowasu.append(s003))}, kake(S2), S=KK)
    baai("k19_ryouhou", {S2: lambda q: (enn(3, 1e-5)(q), q.kowasu.append(s003)), P: ato(lambda J: J[:-1])}, kake(S2), S=KK, ji=(D1,))

    # ---- 決め 20〜33
    B2, A3 = "MA_h_36_1", "MA_l_36_3"            # ほかの M4 の走り
    KEI = "記録の形の異常"
    nashi2 = (2, "未達")
    J_ = lambda f: ato(lambda J: f(J))
    NAN_ = J_(lambda J: nan_ran(J) and None)
    ran = lambda k, **kw: J_(lambda J: rec(J, k).update(kw))
    ran_nuki = lambda k, m: J_(lambda J: rec(J, k).pop(m) and None)
    atm = lambda **kw: J_(lambda J: J[0]["head"].update(kw))
    atm_nuki = lambda m: J_(lambda J: J[0]["head"].pop(m) and None)

    def tsunagu(*f):
        return lambda q: [g(q) for g in f] and None

    def naosu(d, fn, key):
        jkae("deguchi.json", lambda q: q.update({key: hashlib.sha256(open(f"{d}/{fn}", "rb").read()).hexdigest()}))(d)

    def mon_kaku(*ks):
        def g(d):
            open(d + "/gate.jsonl", "w").write("".join(json.dumps(dict(k=k)) + "\n" for k in ks))
            naosu(d, "gate.jsonl", "gate_sha256")
        return g

    def sashi(b, i):
        """log の i 行目の前に、そのままの byte の行を入れる（i が None なら終わりに）"""
        def g(d):
            L = open(d + "/log", "rb").read().splitlines(True)
            L.insert(len(L) if i is None else i, b + b"\n")
            open(d + "/log", "wb").write(b"".join(L))
            naosu(d, "log", "log_sha256")
        return g

    # 決め 20・26：欄の欠けは、log に NaN が在っても行 1
    for na, f, j in (("E", ran_nuki(3, "E"), "E"), ("dsurf", ran_nuki(3, "dsurf"), "dsurf"), ("E0", ran_nuki(0, "E"), "E"),
                     ("drop", atm_nuki("drop"), "head の drop"), ("kind", atm_nuki("kind"), "head の kind"), ("pos", atm_nuki("pos"), "head の pos"),
                     ("cells1", ran(3, cells=[0]), "cells"), ("center1", atm(center=[.5]), "center"), ("U1", atm(U=[0.]), "head の U")):
        baai("k20_" + na, {A: tsunagu(NAN_, f), C: f, S3: f}, kake(A, C, S3), S=KK, MA=KK, ji=(j, "ほかの欠けも在る"))
    for na, fa, fc, fs in (("atama_null", atm(muL=None), atm(SGM="x"), atm(muL=None)),
                           ("atama_narabi", atm(U=[None, 0.]), atm(center=[.5, None]), atm(CQ=None)),
                           ("ran_null", ran(3, work=None), ran(3, E="x"), ran(3, dsurf=None))):
        baai("k26_" + na, {A: tsunagu(NAN_, fa), C: tsunagu(NAN_, fc), S3: fs}, kake(A, C, S3), S=KK, MA=KK, ji=("欄が欠けた",))
    baai("k26_minai", {A: tsunagu(NAN_, atm(theta=None, WL="x")), S3: atm(theta=None, WL="x")}, died_na(A), MA=nashi2)
    baai("k26_aite", {P: atm_nuki("drop")}, kake(S2), S=KK, ji=(D1, "head の drop"))
    # 決め 21・22・27・28・29：形の異常は行 1。M4 で log に NaN が一緒なら行 2 で、異常は note
    done2 = J_(lambda J: J + [J[-1]])
    kasanari = J_(lambda J: J[:5] + [J[4]] + J[5:])
    amari = J_(lambda J: J[:-1] + [dict(rec=dict(rec(J, 9), k=10))] + J[-1:])
    ato_gyou = J_(lambda J: J + [dict(note=1)])
    gyaku = J_(lambda J: J[:4] + [J[5], J[4]] + J[6:])
    false_ato = J_(lambda J: J + [dict(done=False)])
    false_nomi = J_(lambda J: J[-1].update(done=False))
    for na, f, j in (("mon_amari", kw_(mon_kaku(1, 5)), "門（gate.jsonl）の歩の並び"), ("mon_kasanari", kw_(mon_kaku(1, 1)), "門（gate.jsonl）の歩の並び"),
                     ("gate_sha_nai", kw_(jkae("deguchi.json", lambda q: q.pop("gate_sha256"))), "gate_sha256"),
                     ("done2", done2, "done の行が 1 本でない"), ("kasanari", kasanari, "歩の行の重なり"), ("amari", amari, "歩の行の重なり"),
                     ("ato", ato_gyou, "done の後に行"), ("gyaku", gyaku, "順の違い"), ("false_ato", false_ato, "done が true でない"),
                     ("false_nomi", false_nomi, "done が true でない"), ("yomenai_ato", kw_(sashi(b'{"abc', None)), "done の後に読めない行"),
                     ("utf8_ato", kw_(sashi(b"\xff\xfe", None)), "done の後に読めない行")):
        baai("k21_" + na, {A: f, C: tsunagu(NAN_, f), S3: f}, {**kake(A, S3), **died_na(C)}, S=KK, MA=nashi2, ji=(KEI, j))
    for na, b in (("yomenai_mae", b'{"abc'), ("utf8_mae", b"\xff\xfe")):
        f = kw_(sashi(b, 3))
        baai("k29_" + na, {A: tsunagu(NAN_, f), C: f, S3: f}, kake(A, C, S3), S=KK, MA=KK, ji=("読めない行",))
    baai("k22_atama", {A: tsunagu(NAN_, atm(muL=.02)), C: tsunagu(NAN_, atm(muH=.02)), S3: tsunagu(NAN_, atm(muL=.02))},
         {**died_na(A), **died_na(C), **kake(S3)}, S=KK, MA=nashi2, ji=("頭の違い",))
    # 決め 23：E・dsurf・head の数の欄の NaN は、M4 は行 2、S は行 1
    for na, fa, fc, fs, fs2 in (("E_dsurf", ran(3, E=math.nan), ran(3, dsurf=math.nan), ran(3, E=math.nan), ran(3, dsurf=math.nan)),
                                ("E0", ran(0, E=math.nan), ran(0, E=math.inf), ran(0, E=math.nan), ran(0, E=math.inf)),
                                ("muL_SGM", atm(muL=math.nan), atm(SGM=math.nan), atm(muL=math.nan), atm(SGM=math.nan)),
                                ("CQ_tau", atm(CQ=math.nan), atm(tau=math.nan), atm(CQ=math.nan), atm(tau=math.nan))):
        baai("k23_" + na, {A: fa, C: fc, S3: fs, S2: fs2}, {**died_na(A), **died_na(C), **kake(S3, S2)}, S=KK, MA=nashi2, ji=("NaN",))

    # 決め 24：線 1a は dsurf で読む（大きい側へずらすと外、小さい側へは内。ほかの線は替わらない）
    def dsurf_zurasu(x):
        return lambda q: q.ato.append(lambda J: rec(J, 2).update(dsurf=rec(J, 2)["dsurf"] + x * V(q)))
    baai("k24_soto", {A: dsurf_zurasu(5e-4), C: dsurf_zurasu(5e-4)}, {A: ("1a", *FM, True), C: ("1a", *FM, True)}, MA=FM)
    baai("k24_uchi", {A: dsurf_zurasu(-5e-4)}, {})
    # 決め 25：相手の u_rho の NaN は、使う段 2 の走りの note にも
    u_nan = J_(lambda J: rec(J, 3).update(u_rho=math.nan))
    AI = "dan1 の相手 {} の u_rho に有限でない数"
    baai("k25_P", {P: u_nan}, kake(S2), S=KK, ji=(S2 + "：", AI.format(P)))
    baai("k25_S0", {S0: u_nan}, kake(*S2h), S=KK, ji=(AI.format(S0),))
    baai("k25_P_to_FAIL", {P: u_nan, S2: enn(3, 1e-5)}, {S2: ("8", *FS, False)}, S=FS, ji=(AI.format(P),))
    baai("k25_P_yomenai", {P: tsunagu(u_nan, kw_(sashi(b'{"abc', 1)))}, kake(S2), S=KK, ji=(AI.format(P),))
    # 決め 30：余りの歩の行が欄を欠く時は、欄の欠け
    def amari_kake(m):
        return J_(lambda J: J[:-1] + [dict(rec={k: v for k, v in dict(rec(J, 9), k=10).items() if k != m})] + J[-1:])
    baai("k30", {A: tsunagu(NAN_, amari_kake("dsurf")), C: amari_kake("E"), S3: amari_kake("E")}, kake(A, C, S3), S=KK, MA=KK, ji=("欄が欠けた：dsurf",))
    # 決め 31：E_next は 1 つ目だけ。cells が 3 つなら状態との違い
    e1 = J_(lambda J: J[-1].update(E_next=J[-1]["E_next"][:1]))
    baai("k31_E_next", {A: e1, S3: e1}, {})
    baai("k31_E_next_nan", {A: tsunagu(NAN_, e1)}, died_na(A), MA=nashi2)
    c3 = ran(3, cells=[0, 0, 0])
    # 決め 34：cells が 3 つ以上は、log の NaN が在っても行 1
    baai("k34", {A: tsunagu(NAN_, c3), C: c3, S3: c3, A3: tsunagu(c3, kw_(nan_st))}, kake(A, C, S3, A3), S=KK, MA=KK, ji=("cells が 3 つ以上", "ほかの欠けも在る"))
    # 決め 35：center・U が並びでないのは、欄の欠け
    for na, f in (("center", atm(center=.5)), ("U", atm(U=0.)), ("center_ji", atm(center="x")), ("U_nan", atm(U=math.nan))):
        j = "head の " + na.split("_")[0]
        baai("k35_" + na, {A: tsunagu(NAN_, f), C: f, S3: f}, kake(A, C, S3), S=KK, MA=KK, ji=(j, "ほかの欠けも在る"))
    baai("k35_aite", {P: atm(U=0.)}, kake(S2), S=KK, ji=(D1, "欄が欠けた：head の U"))
    # 決め 36：start_sha256 が 64 字の 16 進でない
    BAD = "64 字の 16 進でない"
    for na, v in (("mijikai", "0" * 63), ("nagai", "0" * 65), ("moji", "g" * 64), ("kazu", 5), ("null", None), ("narabi", ["0" * 64])):
        f = atm(start_sha256=v)
        baai("k36_aite_" + na, {P: f}, kake(S2), S=KK, ji=(D1, BAD))
        baai("k36_jibun_" + na, {A: f, C: tsunagu(NAN_, f), S3: f}, {**kake(A, S3), **died_na(C)}, S=KK, MA=nashi2, ji=(BAD, "頭の違い"))
    baai("k36_aite_S0", {S0: atm(start_sha256="0" * 63)}, kake(*S2h), S=KK, ji=(D1, BAD))
    baai("k36_aite_to_FAIL", {P: atm(start_sha256="g" * 64), S2: enn(3, 1e-5)}, {S2: ("8", *FS, False)}, S=FS, ji=(D1, BAD))
    oomoji = J_(lambda J: J[0]["head"].update(start_sha256=J[0]["head"]["start_sha256"].upper()))
    baai("k36_oomoji", {A: oomoji, C: oomoji, S3: oomoji, S2: oomoji, P: oomoji, S0: oomoji}, {}, ji=("!start_sha256",))
    baai("k36_oomoji_chigau", {A: atm(start_sha256="A" * 64), S3: atm(start_sha256="A" * 64)}, kake(A, S3), S=KK, MA=KK, ji=("start_sha256 と違う",))
    # 決め 37：相手の head の非有限の数は、段 2 の走りが died・NOT RUN・欠けでも note に
    AH = "dan1 の相手 {} の head に有限でない数"
    hn = atm(muL=math.nan)
    baai("k37_P_shinda", {P: hn, S2: ato(shi)}, kake(S2), S=KK, ji=(S2 + "@" + AH.format(P),))
    baai("k37_S0_kake", {S0: atm(rL=math.inf), S2h[0]: kw_(lambda d: os.rename(d, d + ".doko")), S2h[2]: ato(lambda J: J[:-1])}, kake(*S2h), S=KK,
         ji=tuple(n + "@" + AH.format(S0) for n in S2h))
    baai("k37_P_to_FAIL", {P: hn, S2: enn(3, 1e-5)}, {S2: ("8", *FS, False)}, S=FS, ji=(S2 + "@" + AH.format(P),))
    # 決め 32：相手の gate_sha256 は見ない
    g0 = kw_(jkae("deguchi.json", lambda q: q.pop("gate_sha256")))
    baai("k32", {P: g0, S0: g0}, {})
    # 決め 33：状態だけの NaN と、形の異常か head の違いが一緒の M4 は行 1
    st = kw_(nan_st)
    baai("k33_a", {A: tsunagu(done2, st), C: tsunagu(atm(load=True), st), B2: tsunagu(st, kw_(mon_kaku(1, 5))), A3: tsunagu(ran_nuki(3, "E"), st)},
         kake(A, C, B2, A3), MA=KK, ji=("NaN", "ほかの欠けも在る"))
    baai("k33_b", {A: tsunagu(st, kw_(jkae("deguchi.json", lambda q: q.pop("gate_sha256")))), C: tsunagu(gyaku, st), B2: tsunagu(false_ato, st),
                   A3: tsunagu(st, kw_(sashi(b'{"abc', None)))}, kake(A, C, B2, A3), MA=KK, ji=("NaN", "ほかの欠けも在る"))

    # ---- 決め 39：状態の NaN と、状態と記録の照らしの違いだけが一緒の M4 は行 2（違いは note）
    chigai = dict(
        sha=(atm(start_sha256="0" * 64), "start_sha256 と違う"),
        area=(J_(lambda J: rec(J, 3).update(area=rec(J, 3)["area"] * 1.01) and None), "記録の area"),
        cells=(ran(3, cells=[1, 0]), "cells が、log と状態で違う"),
        cells0=(kw_(nkae("s_000.npz", cells=lambda v: v + 1)), "始めの cells が 0 でない"),
        katachi=(lambda q: q.c.__setitem__(0, TS.marui(q.ctr, yama=.05, m=2)), "表の形"))
    DJ = "状態と記録の違い："
    for na, (f, j) in chigai.items():
        baai("k39_" + na, {A: tsunagu(f, st), C: tsunagu(f, st)}, {**died_na(A), **died_na(C)}, MA=nashi2, ji=(A + "@" + DJ, C + "@" + DJ, j))
    subete = tsunagu(*[f for f, _ in chigai.values()])
    baai("k39_subete", {A: tsunagu(subete, st)}, died_na(A), MA=nashi2, ji=tuple(j for _, j in chigai.values()))
    # 決め 33 の形は行 1 のまま：head の欄の値の違い・形の異常・欄の欠け・ファイルの欠けが一緒
    baai("k39_to_33", {A: tsunagu(subete, atm(load=True), st), C: tsunagu(subete, done2, st), B2: tsunagu(subete, ran_nuki(3, "E"), st),
                       A3: tsunagu(subete, st, kw_(s003))}, kake(A, C, B2, A3), MA=KK, ji=("ほかの欠けも在る", "load", "終わりの行（done）が無い", "欄が欠けた：E", "s_003.npz"))
    baai("k39_nan_nashi", {A: chigai["sha"][0], C: chigai["area"][0]}, kake(A, C), MA=KK)
    baai("k39_S", {S2: tsunagu(chigai["area"][0], st)}, kake(S2), S=KK, ji=("NaN",))

    # ---- 決め 40〜44：状態の配列の長さ・形・型・読めない中身。走りごとに違う形を当てて、場合の数を抑える
    def kaku(fn, b):
        def g(d):
            open(f"{d}/{fn}", "wb").write(b)
        return kw_(g)

    def npy(d):
        with open(d + "/s_003.npz", "wb") as f:
            np.save(f, np.ones(3))

    def kowareta(d):
        with zipfile.ZipFile(d + "/st_003.npz", "w") as z:
            z.writestr("cm.npy", b"\x93NUMPY\x01\x00gomi")
            z.writestr("ym.npy", b"gomi")

    def kagi(d):
        np.savez(d + "/s_003.npz", c1=np.ones(24) + 0j, cells=np.zeros(2, int))

    ji_ = lambda k: (lambda v: np.array(["a"] * len(np.atleast_1d(v))))
    nk = lambda fn, **kw: kw_(nkae(fn, **kw))
    KATACHI, KATA_ = "の形が違う", "の型が違う"
    # 名：(替え方, 段 1 の台本の側の字, 照らしの側の字)
    KATACHIS = [
        ("c1_jitsu", nk("s_003.npz", c1=lambda v: v.real), "c1 " + KATA_, "c1 " + KATA_),
        ("c1_0", nk("s_000.npz", c1=lambda v: v.real), "c1 " + KATA_, "c1 " + KATA_),
        ("cm_jitsu", nk("st_003.npz", cm=lambda v: v.real), "cm " + KATA_, "cm " + KATA_),
        ("y1_ji", nk("s_003.npz", y1=ji_("y1")), "y1 " + KATA_, "y1 " + KATA_),
        ("ym_ji", nk("st_003.npz", ym=ji_("ym")), "ym " + KATA_, "ym " + KATA_),
        ("cells_ji", nk("s_003.npz", cells=ji_("cells")), "cells " + KATA_, "cells " + KATA_),
        ("cells_magi", nk("s_003.npz", cells=lambda v: v.astype(bool)), "cells " + KATA_, "cells " + KATA_),
        ("cells_fukuso", nk("s_003.npz", cells=lambda v: v + 0j), "cells " + KATA_, "cells " + KATA_),
        ("c1_nagasa", nk("s_003.npz", c1=lambda v: v[:-1]), "点の数が違う", "s_003.npz " + KATACHI),
        ("cm_katachi", nk("st_003.npz", cm=lambda v: v[:, None]), "点の数が違う", "st_003.npz " + KATACHI),
        ("cells_katachi", nk("s_003.npz", cells=lambda v: np.zeros(3, int)), "s_003.npz " + KATACHI, "s_003.npz " + KATACHI),
        ("y1_mono", nk("s_003.npz", y1=lambda v: np.array([None] * 5, object)), "読めない", "読めない"),
        ("kara", kaku("s_003.npz", b""), "読めない", "読めない"),
        ("gomi", kaku("st_003.npz", b"PK\x03\x04gomi"), "読めない", "読めない"),
        ("npy", kw_(npy), "読めない", "読めない"),
        ("kowareta", kw_(kowareta), "読めない", "読めない"),
        ("kagi", kw_(kagi), "読めない", "読めない"),
        # 決め 46：整数でない型の cells は、値が合っていても型の違い
        ("cells_shousuu", nk("s_003.npz", cells=lambda v: v.astype(float)), "cells " + KATA_, "cells " + KATA_),
        ("cells_shousuu_0", nk("s_000.npz", cells=lambda v: v.astype(np.float32)), "cells " + KATA_, "cells " + KATA_),
        ("cells_hanpa", nk("s_003.npz", cells=lambda v: v + .5), "cells " + KATA_, "cells " + KATA_),
    ]
    st4 = nk("st_004.npz", cm=hitotsu)           # 別のファイルの NaN
    M_HA, S_HA = D.M_NA, D.S_NA
    for i in range(0, len(KATACHIS), 8):
        kumi, k = KATACHIS[i:i + 8], i // 8
        for na, runs, f_of, n_ji, gyou_ in (("M", M_HA, lambda f: f, 2, (1, HAN_)), ("M_st", M_HA, lambda f: tsunagu(f, st4), 3, (1, HAN_)),
                                            ("M_log", M_HA, lambda f: tsunagu(NAN_, f), 3, (2, "未達")), ("S", S_HA, lambda f: f, 2, (1, HAN_))):
            tsukau = list(zip(runs, kumi))
            ki = {}
            for t, x in tsukau:
                ki.update(died_na(t) if na == "M_log" else kake(t))
            baai(f"k40_{na}_{k}", {t: f_of(x[1]) for t, x in tsukau}, ki, S=KK if na == "S" else NASHI,
                 MA=NASHI if na == "S" else gyou_, ji=tuple(t + "@" + x[n_ji] for t, x in tsukau))
    # NaN と字の配列が同じファイルに在っても、NaN を見落とさない（note に書き、行 1）
    baai("k44_nan_mix", {A: nk("s_003.npz", y1=ji_("y1"), cells=hitotsu), S3: nk("s_003.npz", y1=ji_("y1"), cells=hitotsu)}, kake(A, S3), S=KK, MA=KK,
         ji=(A + "@有限でない数", S3 + "@有限でない数", "y1 " + KATA_))
    # y1・ym の長さは照らさない。cells が符号の無い整数、y1 が複素は通る
    nagai = tsunagu(nk("s_003.npz", y1=lambda v: v[:2], cells=lambda v: v.astype(np.uint8)), nk("st_003.npz", ym=lambda v: np.ones((7, 2))), nk("s_002.npz", y1=lambda v: v + 0j))
    baai("k42_minai", {A: nagai, C: nagai, S3: nagai, S2: nagai}, {})

    zen = {n: ("", None, None, True) if n[0] == "S" else ("", 6, "条件付き", True) for n in D.S_NA + D.M_NA}
    # 節点の値の式は、流す側の t4.pphi の行列と照らす
    pphi = sys.modules["t4"].pphi
    cc = TS.marui(.5 + .5j, fukintou=True)
    nc = len(cc)
    node = np.stack([pphi(np.arange(nc) * 1. - m, nc) for m in range(nc)], 1)
    miru("節点の値の式が t4.pphi と合う", np.abs(D.setten_no_atai(cc) - node @ cc).max() < 1e-14)
    # 門の並び（歩が 2 本より多い時）：台本の関数に、門だけを置いた所を渡す
    kz2 = json.load(open(d0 + "/kotei980.json", encoding="utf-8"))
    kz2["S"]["T"]["v"] = kz2["M"]["T"]["v"] = 20 * 1.8 / 36**2
    kz2["kyotsu"]["tau_h2"]["v"] = 1.8
    mo = oki + "/mon"
    os.makedirs(mo)
    w = []
    for g, ji in (((1, 10, 20), ""), ((20, 10, 1), "並び"), ((1, 10, 10, 20), "並び"), ((1, 10, 15, 20), "並び"), ((1, 20), "歩が欠けた")):
        open(mo + "/gate.jsonl", "w").write("".join(json.dumps(dict(k=k)) + "\n" for k in g))
        for n in (A, S2):
            r = D.katachi_no_ijou(mo, n, kz2)
            if (r != []) != bool(ji) or ji not in "".join(r):
                w.append(f"{g} {n} {r}")
    miru("門の歩の並び（1・10・20）：逆順・重なり・余りは並びの違い、欠けは欠け", not w, "／".join(w))
    for na, (kae, ki, S, MA, ji, kw) in B.items():
        if ONLY and not na.startswith(ONLY):
            continue
        d, G = okiba(na, kae, kw)
        o, sai = yomu(d); w = []
        for n in D.S_NA + D.M_NA:
            soto, gy, go, comp = ki.get(n, zen[n]); q = o["runs"][n]; L = q["lines"]
            if q["complete"] != comp or (sai[n]["row"], sai[n]["word"]) != (gy, go):
                w.append(f"{n}：complete {q['complete']} 行 {sai[n]['row']} 語 {sai[n]['word']} {sai[n]['wake']}")
            gaisen = {x for x, v in L.items() if v["pass"] is False}
            if gaisen != set(soto.split()):
                w.append(f"{n}：外の線 {sorted(gaisen)}")
            if comp:
                aru = {"S2": {"7", "8"}, "S3": {"7", "8"}, "MA": {"1", "1a", "2", "3", "4"}, "MC": {"1", "1a", "2", "3", "4"}}[n[:2]]
                if {x for x, v in L.items() if v["pass"] is not None} != aru | (gaisen & {"6"}):
                    w.append(f"{n}：当てた線")
        for x, kitai in (("S", S), ("MA", MA)):
            q = o["sheets"][x]
            if (q["row"], q["word"]) != tuple(kitai):
                w.append(f"紙 {x}：行 {q['row']} 語 {q['word']}")
        notes = o["sheets"]["S"]["note"] + o["sheets"]["MA"]["note"]
        w += [f"note に「{t}」が無い" for t in ji if t[0] != "!" and "@" not in t and t not in notes]
        for n, s in (t.split("@") for t in ji if "@" in t):     # その走りの note に在る字（ほかの note が前に並んでもよい）
            if not any(s in c for c in sai[n]["chui"] + sai[n]["wake"]) or s not in notes:
                w.append(f"{n} の note に「{s}」が無い")
        w += [f"note に「{t[1:]}」が在る" for t in ji if t[0] == "!" and t[1:] in notes]
        miru("場合 " + na, not w, "／".join(w))
        if na != "zenbu":
            shutil.rmtree(d)
    if ONLY:
        print(f"一部だけ（{'・'.join(ONLY)}）：合う {len(OK)}・外れ {len(NG)}")
        return 1 if NG else 0

    # ---- 床 F と傾きの手の数（時刻 .25 で切る）。数の紙の T = .4・tau_h2 = 57.6：格子 24 は tau .1（歩 2 まで）、格子 36 は歩 9（歩 5 まで）
    def ato25(m, oo):
        def f(q):
            top = max(q.u)
            q.u = [top * min(1., .5 * k) if k <= m else oo * top for k in range(len(q.u))]
            q.um = [10 * v for v in q.u]
        return f
    d, G = okiba("jikoku25", {S2: ato25(5, 2.), P: ato25(2, 7.), S0: oku(u=[0, 1e-13, 2e-13, 9e-13, 9e-13], um=[0.] * 5)}, dict(T=.4, tau_h2=57.6))
    o, sai = yomu(d)
    q = G[S2]; t = q.h["tau"]
    te = sum(2 * q.ds[k] + q.de[k] + (q.Phi[k] / (t * .01))**.5 * (q.th[k] + q.mp_[k]) for k in range(5)) + 10 * 2e-13
    k_te = math.log(max(G[P].u[:3]) / max(q.u[:6])) / math.log(1.5)
    r = o["runs"][S2]
    miru("時刻 .25 で切る床 F と傾き", abs(r["F"] / te - 1) < 1e-12 and abs(r["slope_24_36"] - k_te) < 1e-12 and abs(k_te - 2) < 1e-9, f"F {r['F']:.6e} {te:.6e} 傾き {r['slope_24_36']:.6f}")
    shutil.rmtree(d)
    # ---- MA の線の値と、手の数
    q = motos[A]; o, sai = yomu(d0)
    def K(q, n):
        Ep, Em, L = q.tsumu()
        return (Ep[n] + Em[n] + TS.GA * L[n] + TS.GA * L[n + 1] + q.Phi[n]) * (q.npts + 2 * q.ncur) / 2**53 + 2 * abs(q.ws[n]) + abs(q.we[n]) + abs(TS.GA * q.mu[n] * q.dA[n])
    M = len(q.Phi); R = S = 0.; w = {k: -1e9 for k in ("1", "1a", "2", "3", "4")}
    for n in range(M):
        dn, v = q.d(n), q.mae(n + 1); R += dn + q.s[n]; S += max(q.s[n], 0)
        for k, x in (("1", dn + q.s[n] - q.Phi[n] - K(q, n)), ("1a", dn - K(q, n)), ("2", R - v / 1000), ("3", -v / 100 - R), ("4", S - v / 1000)):
            w[k] = max(w[k], x)
    miru("線 1〜4 の worst が手の数と合う", all(abs(w[k] - o["runs"][A]["lines"][k]["worst"]) <= 2e-16 for k in w))
    # ---- 測りが数を出せない：表の「それ以外」の行
    ka = Y.katachi
    Y.katachi = D.yuugen(lambda c, R_: math.nan)
    o, sai = yomu(d0, "/o_nan.json"); Y.katachi = ka
    miru("形の値が NaN：S は行 10 判定不能で、合格にしない", all((sai[n]["row"], sai[n]["word"]) == (10, "判定不能") and o["runs"][n]["lines"]["8"]["pass"] is None for n in D.S_NA) and o["sheets"]["S"]["word"] == "判定不能")
    # ---- 表の字の違い、まだ歩 720 でない走り、門
    h2 = oki + "/hyou2.md"; open(h2, "wb").write(open(hyou, "rb").read() + b"\n")
    o, _ = yomu(d0, "/o_hyou.json", h2)
    miru("表の字が 1 字違う：全部欠け、紙は判定不能", all(not v["hyou_ok"] and not v["complete"] for v in o["runs"].values()) and all((v["row"], v["word"]) == (1, "判定不能") for v in o["sheets"].values()))
    ks, _ = TS.kotei_utsushi(kotei, oki + "/kotei720.json", T=None)
    shutil.copy(d0 + "/kotei980.json", oki + "/kotei4.json"); shutil.copy(oki + "/kotei720.json", d0 + "/kotei980.json")
    o, _ = yomu(d0, "/o_720.json"); shutil.copy(oki + "/kotei4.json", d0 + "/kotei980.json")
    miru("固定の数（歩 720）と、歩 9 の走り：全部欠け", all(not v["complete"] for v in o["runs"].values()) and all(v["word"] == "判定不能" for v in o["sheets"].values()))
    mon = ops + "/kiroku.txt"
    hashiri = lambda: [(j, x) for j, x in enumerate(kiroku) if x.startswith((d0 + "/dan1", d0 + "/dan2"))]
    d1_logs = {f"{d0}/dan1/{n}/{f}" for n in D.AITE for f in ("log", "deguchi.json")}
    for g, mise in (((GS, G1), "S"), ((GM,), "MA"), ((GS, GM), "MA"), ((G1, GM), "MA"), ((GS, G1, GM), "S MA")):
        yurusu(*g); o, sai = yomu(d0, "/o_mon.json"); a = hashiri(); i = [j for j, x in enumerate(kiroku) if x == mon]
        d1 = {x for _, x in a if x.startswith(d0 + "/dan1")}
        d2 = [x[len(d0 + "/dan2/"):] for _, x in a if x.startswith(d0 + "/dan2")]
        mae = tuple(p for k, v in (("S", ("S2_", "S3_")), ("MA", ("MA_", "MC_"))) if k in mise.split() for p in v)
        na = set((D.S_NA if "S" in mise.split() else []) + (D.M_NA if "MA" in mise.split() else []))
        miru("許し " + "・".join(g) + "：開くのは " + mise + " だけ。dan1 は名指した log と deguchi.json だけで、S1・門・状態は読まない。門が先",
             bool(d2) and all(x.startswith(mae) for x in d2) and d1 == (d1_logs if "S" in mise.split() else set()) and not any("/dan1/S1_" in x for x in kiroku)
             and len(i) == 3 and max(i) < min(j for j, _ in a) and set(o["runs"]) == na and set(sai) == na
             and all(("許しが無い" in o["sheets"][k]["note"]) != (k in mise.split()) for k in ("S", "MA"))
             and open(mon).read().split("\n")[:3] == [f"{HAN} {GS}", f"{HAN} {G1}", f"{HAN} {GM}"])
    for g in ((G1, "980-M4abc-dan1"), (GS,), ()):
        yurusu(*g)
        try:
            yomu(d0, "/o_nashi.json"); t = False
        except SystemExit:
            t = True
        miru("許し " + ("・".join(g) or "無し") + "：何も開かず、出力も無い", t and not hashiri() and not os.path.exists(d0 + "/o_nashi.json"))
    yurusu(GS, G1, GM)
    c = lambda out: subprocess.run([sys.executable, "-I", doc + "/yomi_b_dan2.py", d0 + "/dan1", d0 + "/dan2", d0 + "/kotei980.json", hyou, out], capture_output=True, text=True)
    r = c(oki + "/o_cli.json")
    miru("命令で流しても同じ出力。画面は written だけ", r.returncode == 0 and r.stdout == "written\n" and json.load(open(oki + "/o_cli.json")) == json.load(open(d0 + "/out.json")), r.stderr[-300:])
    yurusu(); r = c(oki + "/o_cli2.json")
    miru("命令、許し無し：符号 1", r.returncode == 1 and not os.path.exists(oki + "/o_cli2.json"))
    print(f"合う {len(OK)}・外れ {len(NG)}（場合 {len(B) + 1}）")
    return 1 if NG else 0


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
