"""#980 段 4 の読みの台本 a（yomi_s45_a.py）と b（yomi_b_s45.py）の突き合わせ。作った入力と偽の門だけ。
awase_s45.py <kotei980.json> <表 980_LINES.md> <置き場（無いこと）> [場合の名の頭 ...]
  kotei980.json：版 518dbfa2 の design/checks/980_dai/kotei980.json。表：版 f3e581bf の design/checks/980_LINES.md（どちらも SHA-256 を照らす）。
  台本は、この道具の隣の 980_s45_yomi_a・_b・980_s48_yomi_a・_b を <置き場>/ki へ写して読む（元は書き換えない）。
  作る物は <置き場> の下だけ。終わりに <置き場>/kekka.tsv・kekka.json。実の走り・本物の門・git・網は使わない。
初めに偽の門が使われる事と、別の過程・網が開けない事を確かめ、外れたら何もしない。
場合ごとに、2 本の main を同じ置き場に当て、出力の有無・段 4 の 6 本の行と語と線 7・8・次数の 12 組・紙の語を比べる。
期待は、固定の表（f3e581bf）と決め（8216735454・8219544969・段 2 の決め）から手で書いた物（どちらの台本の出力からも取らない）。
期待が「主」の場合は、決めの字だけでは決まらないので、2 本の出力を並べるだけ。
段 1〜3 の走りを替える場合は、本の道では照らし（決め 6）で止まる事が在る。止まった時は、照らしを空に差し替えた「通し」も流す。
速くするための控え（型の状態の np.load、曲線の量、B_N、替えない段の読み）を使う。どれも同じ入力に同じ値を返す物だけ。"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["PATH"] = "/nai"                      # git も gh も見つからない形
import sys, io, json, math, time, shutil, hashlib, contextlib, subprocess, importlib.util
import numpy as np
import mpmath  # noqa: F401  （読み込みの時の動きを、下の見張りより前に済ませる）

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
HYOU = "f3e581bf41e6be8f880993bbf08a49eeed3b9954"
HYOU_SHA = "2d697b279ba850b55f1500a20d49d2da3d5614306db6a88e767c0bfa75cbfaa7"
KOTEI_SHA = "debc3e2e6af2ad4e01071a0aeb998e0d78739b5936d74e06bc9323e50c2e014d"
HAN = {1: "7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9", 2: "d9b645a3293e7c3847b9e080009188883f1d69bc",
       3: "8447b7bf1919a3bd4ec98f63eade618fbfc094cc", 4: "518dbfa25892275e9ebfa3f620d37662d68449bc"}
SUB = {1: "dan1", 2: "dan2", 3: "hon", 4: "hon"}
KUMI = ["980-S-dan%d" % i for i in (1, 2, 3, 4)]
DP = [(d, p) for d in "lh" for p in "123"]
NA = {1: [f"{s}_{d}_24_1" for s in ("S0", "S1") for d in "lh"] + [f"S2_{d}_24_{p}" for d, p in DP],
      2: [f"S2_{d}_36_{p}" for d, p in DP] + [f"S3_{d}_36_1" for d in "lh"],
      3: [f"S0_{d}_48_1" for d in "lh"],
      4: [f"S2_{d}_48_{p}" for d, p in DP]}
DAN = {n: s for s, v in NA.items() for n in v}
L, S36, S24, S048, S024 = "S2_l_48_1", "S2_l_36_1", "S2_l_24_1", "S0_l_48_1", "S0_l_24_1"
P36, P48 = "l_1_24_36", "l_1_36_48"
HF, MI = "判定不能", "未達"
ST = "止まる"

NISE_MON = '''"""偽の門（突き合わせだけ）。隣の yurusu.json に在る組だけを許し、聞かれた順を kiroku.txt に書く。git は呼ばない"""
import json, os
NISE = True
D = os.path.dirname(os.path.abspath(__file__))
def require_open(han, kumi, repo=None):
    with open(D + "/kiroku.txt", "a") as f: f.write("%s %s\\n" % (han, kumi))
    with open(D + "/yurusu.json") as f: ok = json.load(f)
    if [han, kumi] not in ok: raise SystemExit("NISE-MON: " + kumi)
    return "0" * 40
'''


def load_mod(path, name):
    s = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


def sha_file(f):
    with open(f, "rb") as h:
        return hashlib.sha256(h.read()).hexdigest()


def kaku(f, obj):
    with open(f, "w", encoding="utf-8") as h:
        json.dump(obj, h)


up = lambda v: math.nextafter(v, math.inf)


def main(kotei, table, oki, erabu):
    t0 = time.time()
    kotei, table, oki = map(os.path.abspath, (kotei, table, oki))
    if os.path.exists(oki):
        raise SystemExit("置き場が在る：何もしない")
    if sha_file(kotei) != KOTEI_SHA or sha_file(table) != HYOU_SHA:
        raise SystemExit("kotei980.json か表の SHA-256 が違う：何もしない")
    with open(kotei, encoding="utf-8") as h:
        kz = json.load(h)

    ki, ops = oki + "/ki", oki + "/ki/tools/ops"
    os.makedirs(ops)
    for d in ("980_s45_yomi_a", "980_s45_yomi_b", "980_s48_yomi_a", "980_s48_yomi_b"):
        shutil.copytree(os.path.join(HERE, "..", d), f"{ki}/design/checks/{d}", ignore=shutil.ignore_patterns("__pycache__"))
    with open(ops + "/open_gate.py", "w") as h:
        h.write(NISE_MON)

    def yurusu(groups):
        kaku(ops + "/yurusu.json", [[HYOU, g] for g in groups])
        open(ops + "/kiroku.txt", "w").close()

    A = load_mod(ki + "/design/checks/980_s45_yomi_a/yomi_s45_a.py", "awase_a")
    B = load_mod(ki + "/design/checks/980_s45_yomi_b/yomi_b_s45.py", "awase_b")
    S, D, Y = B.S, B.D, B.Y

    # ---- 見張り：別の過程、網、置き場の外への書き込みを止める
    def hook(ev, a):
        if ev in ("subprocess.Popen", "os.system", "os.exec", "os.posix_spawn", "os.spawn", "socket.connect", "socket.getaddrinfo"):
            raise RuntimeError("見張り：" + ev)
        if ev == "open" and isinstance(a[0], str) and isinstance(a[1], str) and set(a[1]) & set("wax+"):
            if not os.path.abspath(a[0]).startswith(oki + "/") and a[0] != os.devnull:
                raise RuntimeError("見張り：置き場の外へ書く")
    sys.addaudithook(hook)

    # ---- 偽の門が使われる事を先に確かめる
    yurusu([])
    for call in (lambda: A.gate(), lambda: Y.mon()(D.HAN, KUMI[0])):
        try:
            call()
            raise SystemExit("門が閉じていない：何もしない")
        except SystemExit as e:
            if "NISE-MON" not in str(e):
                raise SystemExit("偽の門が使われていない：何もしない（" + str(e)[:200] + "）")
    f = Y.mon()
    with open(ops + "/kiroku.txt") as h:
        kiita = h.read().splitlines()
    if not (f.__code__.co_filename == ops + "/open_gate.py" and f.__globals__.get("NISE") is True and len(kiita) == 2 and D.HAN == HYOU):
        raise SystemExit("偽の門が使われていない：何もしない")
    try:
        subprocess.run(["git", "--version"])
        raise SystemExit("別の過程が開ける：何もしない")
    except RuntimeError:
        pass
    print("偽の門が使われ、別の過程は開けない", flush=True)
    for d in ("980_s45_yomi_a/yomi_s45_a.py", "980_s45_yomi_b/yomi_b_s45.py", "980_s48_yomi_a/yomi_s48_a.py",
              "980_s48_yomi_b/yomi_b.py", "980_s48_yomi_b/yomi_b_dan2.py", "980_s48_yomi_b/yomi_b_s48.py"):
        print("版", d, sha_file(f"{ki}/design/checks/{d}"), flush=True)
    if dict(A.FILES) != dict(S.SHA17):
        print("注意：a と b の 17 ファイルの SHA-256 の組が違う", flush=True)
    SHA17 = dict(S.SHA17)

    # ---- 控え（同じ入力に同じ値を返す物だけ）
    TPL = {}
    np_load = np.load

    class Hikae:
        def __init__(s, q):
            s.q, s.files = q, list(q)

        def __getitem__(s, k):
            return s.q[k].copy()

        def __contains__(s, k):
            return k in s.q

        def __enter__(s):
            return s

        def __exit__(s, *a):
            return False

    def load_hikae(f, *a, **k):
        if isinstance(f, str):
            try:
                st = os.stat(f)
            except OSError:
                return np_load(f, *a, **k)
            q = TPL.get((st.st_dev, st.st_ino))
            if q is not None:
                return Hikae(q)
        return np_load(f, *a, **k)

    np.load = load_hikae

    def memo(fn, key):
        tana = {}

        def g(*a):
            k = key(*a)
            if k not in tana:
                tana[k] = fn(*a)
            return tana[k]
        return g

    bk = lambda c: (c.dtype.str, c.shape, c.tobytes())
    for A1 in (A.A1, A.S48.A1):
        A1.Curve = memo(A1.Curve, bk)
        A1.shape = memo(A1.shape, lambda o, R: (bk(o.c), R))
        A1.pressure_q = memo(A1.pressure_q, lambda o, m, a, e: (bk(o.c), bk(m.c), bk(a.c), bk(e.c)))
        A1.bn_value = memo(A1.bn_value, lambda c, g: (bk(c), g))
    Y.menseki = memo(Y.menseki, bk)
    Y.katachi = memo(Y.katachi, lambda c, R: (bk(c), R))
    Y.atsuryoku = memo(Y.atsuryoku, lambda a, b, c: (bk(a), bk(b), bk(c)))
    Y.BN = memo(Y.BN, lambda c, g: (bk(c), g))

    # ---- 作り手（2 本が読む欄の全部を、固定の数から作る。どちらの試しの作り手も使わない）
    def teisu(name):
        kata, drop, n, pos = name.split("_")
        N, g = int(n), kz["S"]
        T, M = g["T"]["v"], round(g["T"]["v"] * int(n) ** 2 / kz["kyotsu"]["tau_h2"]["v"])
        ro = g[drop]["rho_omoi"]["v"]
        lo = ro / kz["kyotsu"]["mitsudohi"]["v"]
        inn = drop == "l"
        if kata == "S3":
            mo, mk, ten = g[drop + "100"]["mu_omoi"]["v"], g[drop + "100"]["mu_karui"]["v"], 256
        else:
            mo = mk = g[drop]["mu"]["v"]
            ten = 64
        return dict(name=name, kata=kata, drop=drop, pos=pos, N=N, NC=2 * N // 3, T=T, M=M, ten=ten, gamma=g[drop]["gamma"]["v"], R=g["R"]["v"],
                    rL=lo if inn else ro, rH=ro if inn else lo, muL=mk if inn else mo, muH=mo if inn else mk,
                    ctr=[.5 + b / N for b in kz["kyotsu"]["ichi"]["v"][pos]])

    def kakudo(C):
        t = 2 * np.pi * np.arange(C["NC"]) / C["NC"]
        if C["kata"] != "S0":
            a, m, p = kz["S"]["fukintou"]["v"]
            t = t + a * np.sin(m * t + p)
        return t

    def hokan(z):
        n = len(z)
        G = np.zeros((n, n))
        for i in range(n):
            for k, v in ((0, 8 / 15), (1, 2 / 9), (-1, 2 / 9), (2, 1 / 90), (-2, 1 / 90)):
                G[i, (i + k) % n] += v
        return np.linalg.solve(G, z.real) + 1j * np.linalg.solve(G, z.imag)

    kata_tana = {}

    def kata_of(C):
        """型：(置き場, 係数, 面積)"""
        key = ("maru" if C["kata"] == "S0" else "fu", C["N"], C["pos"])
        if key not in kata_tana:
            c = hokan(complex(*C["ctr"]) + C["R"] * np.exp(1j * kakudo(C)))
            d = f"{oki}/tpl/{key[0]}_{key[1]}_{key[2]}"
            os.makedirs(d)
            np.savez(d + "/s.npz", c1=c, y1=np.zeros(4), cells=np.array((0, 0)))
            np.savez(d + "/st.npz", cm=c, ym=np.zeros(4), t=np.array(.5))
            for f in ("s.npz", "st.npz"):
                with np_load(f"{d}/{f}", allow_pickle=False) as q:
                    st = os.stat(f"{d}/{f}")
                    TPL[(st.st_dev, st.st_ino)] = {k: np.array(q[k]) for k in q.files}
            kata_tana[key] = (d, c, Y.menseki(c))
        return kata_tana[key]

    def amp(name):
        C = teisu(name)
        return 5e-10 * (24 / C["N"]) ** 3 if C["kata"] == "S2" else 1e-14

    def moto_spec(name):
        M = teisu(name)["M"]
        return dict(u=[amp(name)] * (M + 1), spd=[10 * amp(name)] * (M + 1), head={}, rows=[], curves={}, dg={}, gate=None, bn=None, ato=[])

    def write(d, name, stage, sp):
        os.makedirs(d)
        C = teisu(name)
        M, E = C["M"], 1e-30
        tpl, c0, A0 = kata_of(C)
        cur = {k: fn(C, c0, A0) for k, fn in sp["curves"].items()}
        ck = lambda k: cur.get(k, c0)
        area = lambda k: Y.menseki(cur[k]) if k in cur else A0
        B = Y.BN(c0, C["gamma"])[0]
        head = dict(name=name, kind=C["kata"], drop=C["drop"], pos=C["pos"], kazu=None, hyou=HYOU_SHA, kn=True, N=C["N"], Nc=C["NC"], M=M, ten=C["ten"],
                    NTH=C["ten"] * C["NC"], DEEP=0, CQ=.01, force=False, load=False, U=[0.0, 0.0], center=C["ctr"], T=C["T"], tau=C["T"] / M,
                    SGM=C["gamma"], R=C["R"], rL=C["rL"], rH=C["rH"], muL=C["muL"], muH=C["muH"], theta=.08,
                    start_sha256=hashlib.sha256(ck(0).tobytes()).hexdigest(), sha256=dict(SHA17))
        head.update(sp["head"])
        rec = lambda k: dict(k=k, u_rho=sp["u"][k], umax_L=sp["spd"][k] / 2, umax_H=sp["spd"][k], area=area(k), E=E)
        rows = [dict(head=head), dict(lines=dict(curve=1e-13)), dict(rec=rec(0))]
        for n in range(M):
            rows.append(dict(rec=dict(rec(n + 1), cells=[0, 0], E_step=dict(before=E, after=E, visc=1e-33), work=0.0, dsurf=0.0,
                                      stop=dict(theta=1e-18, map=1e-18),
                                      kn=dict(L0=1.6, L1=1.6, work_s=0.0, work_e=0.0, drop=0.0, mu=0.0, dA=0.0, dual_s=1e-16, dual_e=1e-16,
                                              n_pts=1000, n_curve=1600, sg=C["gamma"]))))
        rows.append(dict(done=True, E_next=[E, E]))
        for fn in sp["rows"]:
            rows = fn(rows) or rows
        with open(d + "/log", "w") as h:
            h.writelines((q if isinstance(q, str) else json.dumps(q)) + "\n" for q in rows)
        for k in range(M + 1):
            if k in cur:
                np.savez(f"{d}/s_{k:03d}.npz", c1=cur[k], y1=np.zeros(4), cells=np.array((0, 0)))
            else:
                os.symlink(tpl + "/s.npz", f"{d}/s_{k:03d}.npz")
            if k:
                if k in cur or k - 1 in cur:
                    np.savez(f"{d}/st_{k:03d}.npz", cm=(ck(k - 1) + ck(k)) / 2, ym=np.zeros(4), t=np.array(.5))
                else:
                    os.symlink(tpl + "/st.npz", f"{d}/st_{k:03d}.npz")
        gate = sp["gate"] if sp["gate"] is not None else [1, *range(10, M + 1, 10)]
        with open(d + "/gate.jsonl", "w") as h:
            h.writelines(json.dumps(dict(k=k, q=1e-15, qend=1e-15)) + "\n" for k in gate)
        with open(d + "/bn.json", "w") as h:
            h.write(sp["bn"](name, B) if sp["bn"] else json.dumps(dict(name=name, B_N=Y.mp.nstr(B, 17))) + "\n")
        dg = dict(name=name, steps=M, log_sha256=sha_file(d + "/log"), gate_sha256=sha_file(d + "/gate.jsonl"), commit=HAN[stage])
        dg.update(sp["dg"])
        kaku(d + "/deguchi.json", dg)
        for fn in sp["ato"]:
            fn(d)

    base = oki + "/moto"
    michi = lambda root, s: f"{root}/o{s}/{SUB[s]}"
    for n, s in DAN.items():
        write(f"{michi(base, s)}/{n}", n, s, moto_spec(n))
    print("もとの走りを作った", len(DAN), "秒", round(time.time() - t0), flush=True)

    def okiba(root):
        for i in (1, 2, 3):
            kaku(f"{root}/o{i}/deguchi.json", dict(commit=HAN[i], hyou=HYOU_SHA))
        kaku(f"{root}/o4/hajime.json", dict(dan=4, commit=HAN[4], mita="0" * 10))

    okiba(base)

    # ---- 2 本の main を当てる。替えない段の読みは控える
    a_load, a_mae, a_terasu = A.load_one, A.mae_go, A.terasu
    b1, b2, b3, b_terashi = B.yomu1, B.yomu2, B.yomu3, B.terashi
    a_tana, moto_kekka = {}, {}
    moto_michi = {os.path.realpath(f"{michi(base, s)}/{n}") for n, s in DAN.items()}
    kawatta = set()

    def a_load_hikae(d, name, how):
        r = os.path.realpath(d)
        if r not in moto_michi:
            return a_load(d, name, how)
        if (r, how) not in a_tana:
            a_tana[(r, how)] = a_load(d, name, how)
        return a_tana[(r, how)]

    def a_mae_hikae(outs, kz_):
        if kawatta & {1, 2, 3}:
            return a_mae(outs, kz_)
        if "a" not in moto_kekka:
            moto_kekka["a"] = a_mae(outs, kz_)
        return moto_kekka["a"]

    def b_hikae(key, fn, hazureru):
        def g(*args):
            if kawatta & hazureru:
                return fn(*args)
            if key not in moto_kekka:
                moto_kekka[key] = fn(*args)
            return moto_kekka[key]
        return g

    A.load_one = a_load_hikae
    B.yomu1 = b_hikae("b1", b1, {1})
    B.yomu2 = b_hikae("b2", b2, {1, 2})
    B.yomu3 = b_hikae("b3", b3, {3})
    # 台本 b は、段 1・2 の頭を読み直す時に走りの場所を使う。控えた走りの場所は前の場合の物（片付け済み）なので、今の場合の同じ場所へ付け替える
    ima, b_han12 = [None], B.han12
    B.han12 = lambda d, *a: b_han12(ima[0] + d[len(f"{oki}/ba/000"):] if d.startswith(f"{oki}/ba/") else d, *a)

    def yobu(fn, out):
        for f in (out, out + ".shousai.json"):
            if os.path.exists(f):
                os.remove(f)
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                fn()
        except SystemExit as e:
            return (ST if not os.path.exists(out) else "止まったのに出力が在る"), str(e)[:300]
        except Exception as e:
            return "落ちた", f"{type(e).__name__}: {e}"[:300]
        return "出た", ""

    def yomu_json(f):
        with open(f, encoding="utf-8") as h:
            return json.load(h)

    def ateru_a(root, toshi):
        A.mae_go = (lambda outs, kz_: moto_kekka["a"]) if toshi else a_mae_hikae
        A.terasu = (lambda go: None) if toshi else a_terasu
        out = root + "/a.json"
        how, why = yobu(lambda: A.main(*[f"{root}/o{i}" for i in (1, 2, 3, 4)], kotei, table, out), out)
        if how != "出た":
            return {"out": how}, why, ""
        q = yomu_json(out)
        o = {"out": how, "sheet": q["sheets"]["S"]["word"]}
        for n in NA[4]:
            _, d, _, p = n.split("_")
            r = q["runs"][n]
            row, word = r["row"], r["word"]
            if row is None:                       # a は次数の行を組の側に置く。b と同じ形にそろえる
                z = q["jisuu"][f"S2_{d}_{p}_36-48"]
                row, word = z["row"], z["word"]
            o["run:" + n] = (row, word)
            o["line:" + n] = (r["lines"]["7"]["pass"], r["lines"]["8"]["pass"])
        for d, p in DP:
            for g in ("24_36", "36_48"):
                z = q["jisuu"][f"S2_{d}_{p}_{g.replace('_', '-')}"]
                st = z["state"] or ""
                o[f"pair:{d}_{p}_{g}"] = ("出ない" if z["row"] in (1, 2, 10) else "丸" if st.startswith("丸め") else "読" if z["row"] == 5
                                          else "外" if z["row"] == 6 else "通" if st.startswith("1.8 以上") else "?" + st[:20])
        return o, why, q["runs"][L]["note"]

    def ateru_b(root, toshi):
        B.terashi = (lambda *a: []) if toshi else b_terashi
        out = root + "/b.json"
        how, why = yobu(lambda: B.main(*[michi(root, i) for i in (1, 2, 3, 4)], kotei, table, out), out)
        if how != "出た":
            return {"out": how}, why, ""
        q, sai = yomu_json(out), yomu_json(out + ".shousai.json")
        o = {"out": how, "sheet": q["sheets"]["S"]["word"]}
        for n in NA[4]:
            r = q["runs"][n]
            o["run:" + n] = (sai[n]["row"], sai[n]["word"])
            o["line:" + n] = (r["lines"]["7"]["pass"], r["lines"]["8"]["pass"])
        for d, p in DP:
            for g in ("24_36", "36_48"):
                k = q["pairs"].get(f"{d}_{p}_{g}", {}).get("kumi", "")
                o[f"pair:{d}_{p}_{g}"] = ("丸" if k.startswith("丸め") else "通" if k.startswith("1.8 以上") else "読" if k.startswith(("読めない", "行 5"))
                                          else "外" if k.startswith("1.8 より小さい") else "出ない")
        return o, why, " ".join(sai[L]["chui"] + sai[L]["wake"])

    # ---- 期待の形
    def ki_(runs=None, pairs=None, sheet="auto"):
        o = {"out": "出た"}
        for n in NA[4]:
            v = (runs or {}).get(n, (None, None, True, True))
            o["run:" + n], o["line:" + n] = (v[0], v[1]), (v[2], v[3])
        for d, p in DP:
            for g in ("24_36", "36_48"):
                o[f"pair:{d}_{p}_{g}"] = (pairs or {}).get(f"{d}_{p}_{g}", "通")
        if sheet == "auto":
            sheet = MI if any(o["run:" + n][1] == MI for n in NA[4]) or "外" in o.values() else None
        o["sheet"] = sheet
        return o

    # ---- 入力の替え方
    def one(k, **v):
        def f(sp):
            for key, x in v.items():
                sp[key][k] = x
        return f

    def zen(v):
        def f(sp):
            sp["u"] = [v] * len(sp["u"])
            sp["spd"] = [10 * v] * len(sp["u"])
        return f

    def made(k0, a, b):
        def f(sp):
            sp["u"] = [a if k <= k0 else b for k in range(len(sp["u"]))]
        return f

    def atama(**kw):
        return lambda sp: sp["head"].update(kw)

    def gyou(fn):
        return lambda sp: sp["rows"].append(fn)

    def rec(k, fn):          # rows[2 + k] が歩 k
        return gyou(lambda J: fn(J[2 + k]["rec"]) and None)

    def set_(q, k, v):
        q[k] = v

    def dg(**kw):
        return lambda sp: sp["dg"].update(kw)

    def ato(fn):
        return lambda sp: sp["ato"].append(fn)

    def kesu(f):
        return ato(lambda d: os.remove(f"{d}/{f}"))

    def npz_nan(f, key):
        def g(d):
            with np_load(f"{d}/{f}", allow_pickle=False) as q:
                a = {k: np.array(q[k]) for k in q.files}
            a[key] = np.full_like(a[key], np.nan)
            os.remove(f"{d}/{f}")                 # 型への結びを外してから書く
            np.savez(f"{d}/{f}", **a)
        return ato(g)

    def futoi(k, e):
        def f(sp):
            sp["curves"][k] = lambda C, c0, A0: complex(*C["ctr"]) + (c0 - complex(*C["ctr"])) * (1 + e)
        return f

    def yama(k, v):
        def f(sp):
            def g(C, c0, A0):
                z, t = complex(*C["ctr"]), kakudo(C)
                c = hokan(z + C["R"] * (1 + v * np.cos(3 * t)) * np.exp(1j * t))
                return z + (c - z) * math.sqrt(A0 / Y.menseki(c))
            sp["curves"][k] = g
        return f

    # ---- 線 7 の境の数
    CL = teisu(L)
    Bmp = Y.BN(kata_of(CL)[1], CL["gamma"])[0]
    Bf = float(Bmp)
    aT, bT = 1.02 * Bf, float(Y.mp.mpf("1.02") * Bmp)
    lim = math.sqrt(CL["gamma"] / (max(CL["rL"], CL["rH"]) * CL["R"])) / 1000
    print("B_N", L, repr(Bf), "a の境", repr(aT), "b の境", repr(bT), "速さの線", repr(lim), flush=True)
    for n in NA[4] + NA[2] + NA[1]:
        C = teisu(n)
        if C["kata"] == "S2" and not float(Y.BN(kata_of(C)[1], C["gamma"])[0]) > 4 * amp(n):
            raise SystemExit("作った値が線 7 の内でない：止める " + n)

    u36, u48 = amp(S36), amp(L)
    R1 = (1, HF, None, None)
    R1y = (1, HF, True, True)
    R47 = (4, MI, False, True)
    R48 = (4, MI, True, False)
    R4n = (4, MI, False, None)
    ds = lambda k, v: rec(k, lambda q: set_(q["kn"], "dual_s", v))
    de_zen = lambda v: gyou(lambda J: [set_(q["rec"]["kn"], "dual_e", v) for q in J[3:-1]] and None)
    soto = one(1000, spd=1.0)
    nan_u = rec(5, lambda q: set_(q, "u_rho", math.nan))
    nan_d = ds(8, math.nan)
    theta = atama(sha256=dict(SHA17, **{"theta.py": "0" * 64}))
    bad1 = ki_({L: R1}, {P48: "出ない"})
    mina_l = [f"S2_l_48_{p}" for p in "123"]
    hon_mon = []          # (名, 替え方, 本の期待, 通しの期待, 置き場の手, note の字, 許す組)

    def B_(name, edits=None, hon="moto", toshi="nashi", okite=None, ji=(), kumi=KUMI):
        hon_mon.append((name, edits or {}, ki_() if isinstance(hon, str) and hon == "moto" else hon, toshi, okite, ji, kumi))

    def K(name, edit, hon, ji=()):
        B_(name, {L: edit}, hon, ji=ji)

    B_("zenbu")
    # 線 7
    K("sen7_u_uchi", [one(1000, u=aT * (1 - 1e-9))], ki_())
    K("sen7_u_soto", [one(1000, u=aT * (1 + 1e-9))], ki_({L: R47}))
    K("sen7_u_ho0", [one(0, u=aT * (1 + 1e-9))], ki_({L: R47}, {P48: "外"}))   # 歩 0 は次数の最大にも入る
    K("sen7_haya_chou", [one(5, spd=lim)], ki_())
    K("sen7_haya_soto", [one(5, spd=up(lim))], ki_({L: R47}))
    K("sen7_haya_owari", [one(1280, spd=up(lim))], ki_({L: R47}))
    ue = lambda u: ki_() if u <= aT else ki_({L: R47})          # 8232694164 の 7②：a の境にそろえる
    K("sen7_ulp_hikui", [one(1000, u=min(aT, bT))], ue(min(aT, bT)))
    K("sen7_ulp_takai", [one(1000, u=max(aT, bT))], ue(max(aT, bT)))
    K("sen7_ulp_ue", [one(1000, u=up(max(aT, bT)))], ue(up(max(aT, bT))))
    # 線 8
    K("sen8_menseki_uchi", [futoi(3, 1e-13)], ki_())
    K("sen8_menseki_soto", [futoi(3, 1e-10)], ki_({L: R48}))
    K("sen8_katachi_uchi", [yama(3, 5e-6)], ki_())
    K("sen8_katachi_soto", [yama(3, 2e-5)], ki_({L: R48}))
    K("sen8_ookii", [futoi(3, 3e-6)], ki_({L: R48}))
    # 線 6
    K("sen6_179", [zen(u36 / (4 / 3) ** 1.79)], ki_({L: (6, MI, True, True)}, {P48: "外"}))
    K("sen6_181", [zen(u36 / (4 / 3) ** 1.81)], ki_())
    K("sen6_ho320", [one(320, u=1.2e-10)], ki_({L: (6, MI, True, True)}, {P48: "外"}))
    K("sen6_ho321", [one(321, u=1.2e-10)], ki_())
    K("sen6_to_sen7", [zen(u36 / (4 / 3) ** 1.79), soto], ki_({L: R47}, {P48: "外"}))
    B_("sen6_36_ho180", {S36: [one(180, u=3e-10)]}, ST, ki_(None, {P36: "外"}, sheet=MI))
    B_("sen6_36_ho181", {S36: [one(181, u=3e-10)]})
    for na, v in (("marume", 9e-12), ("marume_chou", 1e-11)):
        B_(na, {L: [zen(v)], S36: [zen(v)], S24: [zen(2e-11)]}, ki_(None, {P36: "丸", P48: "丸"}))
    # 行 5
    K("gyou5_F", [de_zen(1e-12)], ki_({L: (5, HF, True, True)}, {P48: "読"}))
    B_("gyou5_S0_48_ho320", {S048: [one(320, u=1e-11)]},
       ki_({n: (5, HF, True, True) for n in mina_l}, {f"l_{p}_36_48": "読" for p in "123"}))
    B_("gyou5_S0_48_ho321", {S048: [one(321, u=1e-11)]})
    B_("gyou5_S0_24_ho80", {S024: [one(80, u=1e-11)]}, ki_(None, {f"l_{p}_24_36": "読" for p in "123"}), ki_(None, {f"l_{p}_24_36": "読" for p in "123"}))
    B_("gyou5_S0_24_ho81", {S024: [one(81, u=1e-11)]})
    B_("gyou5_36", {S36: [de_zen(1e-12)]}, ki_(None, {P36: "読"}), ki_(None, {P36: "読"}))   # 同 1
    # 決め 3（時刻 .25）
    hikui = [zen(9e-12)]
    iv_p = {P36: "出ない", P48: "出ない"}
    maru_p = {P36: "丸", P48: "丸"}
    B_("t25_invalid", {L: hikui, S36: hikui, S24: [made(80, 1e-11, 5e-10)]}, ki_({L: R1y}, iv_p))
    B_("t25_2e-11", {L: hikui, S36: hikui, S24: [made(80, 2e-11, 5e-10)]}, ki_(None, maru_p))
    B_("t25_ho80", {L: hikui, S36: hikui, S24: [made(10 ** 9, 1e-11, 0), one(80, u=5e-10)]}, ki_(None, maru_p))
    B_("t25_ho81", {L: hikui, S36: hikui, S24: [made(10 ** 9, 1e-11, 0), one(81, u=5e-10)]}, ki_({L: R1y}, iv_p))
    B_("t25_soto", {L: hikui + [soto], S36: hikui, S24: [made(80, 1e-11, 5e-10)]}, ki_({L: R47}, iv_p))
    # 行 2（段 1 の語が変わるので、本の道は止まる）
    B_("gyou2", {S24: [zen(1e-11)]}, ST, ki_({L: (2, HF, True, True)}, {P36: "出ない", P48: "?"}))
    B_("gyou2_soto", {S24: [zen(1e-11)], L: [soto]}, ST, ki_({L: R47}, {P36: "出ない", P48: "?"}))
    # NaN（段 4 の走り）
    K("nan_u_uchi", [nan_u], bad1, ji=("u_rho", "5"))
    K("nan_u_soto", [nan_u, soto], ki_({L: R4n}, {P48: "出ない"}), ji=("u_rho", "5"))
    K("nan_u_soto8", [rec(1, lambda q: set_(q, "u_rho", math.nan)), futoi(3, 1e-10)], ki_({L: (4, MI, None, False)}, {P48: "出ない"}), ji=("u_rho", "1"))
    K("nan_umax_onaji_ho", [rec(5, lambda q: set_(q, "umax_L", math.nan)), one(5, spd=1.0)], ki_({L: R4n}, {P48: "出ない"}), ji=("umax_L", "5"))
    K("nan_dual_uchi", [nan_d], bad1, ji=("dual_s", "8"))
    K("nan_dual_soto", [nan_d, soto], ki_({L: R4n}, {P48: "出ない"}), ji=("dual_s", "8"))
    K("inf_u_uchi", [rec(5, lambda q: set_(q, "u_rho", math.inf))], bad1, ji=("u_rho", "5"))
    K("nan_cm_uchi", [npz_nan("st_700.npz", "cm")], bad1, ji=("cm", "700"))
    K("nan_cm_soto", [npz_nan("st_700.npz", "cm"), soto], ki_({L: R4n}, {P48: "出ない"}), ji=("cm", "700"))
    K("nan_y1_uchi", [npz_nan("s_002.npz", "y1")], bad1, ji=("y1",))
    K("nan_y1_soto", [npz_nan("s_002.npz", "y1"), soto], ki_({L: R4n}, {P48: "出ない"}), ji=("y1",))
    K("nan_c0_u", [npz_nan("s_000.npz", "c1"), one(1000, u=1.0)], None)
    K("nan_c0_haya", [npz_nan("s_000.npz", "c1"), soto], ki_({L: R4n}, {P48: "出ない"}))
    K("nan_E_next_soto", [gyou(lambda J: set_(J[-1], "E_next", [math.nan, 1e-30])), soto], ki_({L: R4n}, {P48: "出ない"}), ji=("E_next",))
    K("nan_head_uchi", [atama(muL=math.nan)], bad1, ji=("muL",))
    K("nan_head_soto", [atama(muL=math.nan), soto], bad1, ji=("muL",))
    K("nan_cells_soto", [rec(3, lambda q: set_(q, "cells", [math.nan, 0])), soto], bad1, ji=("cells",))
    K("nan_t_uchi", [npz_nan("st_002.npz", "t")], ki_())                    # 同 3
    K("nan_t_soto", [npz_nan("st_002.npz", "t"), soto], ki_({L: R47}))
    K("nan_tsukawanai", [rec(5, lambda q: set_(q, "e_H", math.nan))], ki_())
    K("nan_head_tsukawanai", [atama(theta=math.nan)], ki_())
    K("nan_kake_soto", [nan_u, rec(9, lambda q: q["kn"].pop("dual_e")), soto], bad1)
    K("nan_atama_soto", [nan_u, theta, soto], bad1)
    K("nan_bn_soto", [nan_u, soto, ato(lambda d: kaku(d + "/bn.json", dict(name=L, B_N="nan")))], bad1)
    # Σe_n・恒等式の差が有限でない
    K("sigma_ho8", [ds(8, 1e308)], ki_({L: (10, HF, True, True)}, {P48: "出ない"}))
    K("sigma_ho8_soto", [ds(8, 1e308), soto], ki_({L: R47}, {P48: "出ない"}))
    K("sigma_ho1000", [ds(1000, 1e308)], ki_())          # 表 1.3：S2 の和は時刻 .25 まで
    K("ident_ho700", [rec(700, lambda q: q["kn"].update(L0=-1.7e308, L1=1.7e308, work_s=-1e308))], None)
    # 欠け・形・頭・版（段 4 の 1 本）
    for na, ed in (("done_nai", gyou(lambda J: J[:-1])), ("died", gyou(lambda J: J[:500] + [dict(died=498, why="x")])),
                   ("head_2", gyou(lambda J: J[:1] + J)), ("lines_nai", gyou(lambda J: J[:1] + J[2:])),
                   ("sha_amari", atama(sha256=dict(SHA17, **{"x.py": "0" * 64}))), ("sha_theta", theta), ("head_N", atama(N=36)),
                   ("commit", dg(commit="0" * 40)), ("bn_chigau", ato(lambda d: kaku(d + "/bn.json", dict(name=L, B_N="2e-6")))),
                   ("state_kake", kesu("st_700.npz")), ("ran_kake", rec(9, lambda q: q["kn"].pop("dual_e"))),
                   ("ho_kake", gyou(lambda J: J[:12] + J[13:])), ("gate_tarinai", lambda sp: sp.update(gate=[1, *range(10, 1280, 10)])),
                   ("gate_nai", kesu("gate.jsonl")), ("deguchi_nai", kesu("deguchi.json")), ("log_nai", kesu("log")),
                   ("yomenai_gyou", gyou(lambda J: J[:9] + ["{x"] + J[9:])), ("done_ato", gyou(lambda J: J + [dict(extra=1)])),
                   ("area_chigau", rec(7, lambda q: set_(q, "area", q["area"] * (1 + 2e-9)))),
                   ("start_sha", atama(start_sha256="0" * 64))):
        K("kake_" + na, [ed], bad1)
    K("kake_died_soto", [gyou(lambda J: J[:1200] + [dict(died=1198, why="x")]), soto], bad1)
    K("kake_done_soto", [gyou(lambda J: J[:-1]), soto], bad1)
    K("sha_oomoji", [gyou(lambda J: set_(J[0]["head"], "start_sha256", J[0]["head"]["start_sha256"].upper()))], ki_())
    K("amari_state", [ato(lambda d: os.symlink(os.readlink(d + "/s_1280.npz"), d + "/s_1281.npz"))], bad1)            # 同 4
    K("bn_suugyou", [lambda sp: sp.update(bn=lambda name, B: json.dumps(dict(name=name, B_N=Y.mp.nstr(B, 17)), indent=1) + "\n")], bad1)
    # 段 1〜3 の走り
    B_("mae1_u", {S024: [zen(2e-9)]}, ST)
    B_("mae2_haya", {S36: [one(5, spd=1e-3)]}, ST)
    B_("mae3_haya", {S048: [one(5, spd=1e-3)]}, ST)
    B_("mae1_S1_deguchi", {"S1_l_24_1": [kesu("deguchi.json")]}, ST)
    B_("mae2_S3_log", {"S3_h_36_1": [kesu("log")]}, ST)
    B_("mae3_S0_nashi", {S048: [kesu("log")]}, ST,
       ki_({n: R1y for n in mina_l}, {f"l_{p}_36_48": "出ない" for p in "123"}))
    B_("mae2_36_nashi", {S36: [kesu("log")]}, ST, ki_({L: R1y}, iv_p))
    B_("mae1_24_nashi", {S24: [kesu("log")]}, ST, ki_({L: R1y}, {P36: "出ない", P48: "?"}))
    B_("mae_sha_36", {S36: [theta]}, ki_({L: R1y}, {P36: "出ない", P48: "出ない"}))   # 同 5
    B_("mae_sha_24", {S24: [theta]}, ki_({L: R1y}, {P36: "出ない", P48: "?"}))
    # 置き場の記録
    dan4 = ki_({n: R1 for n in NA[4]}, {f"{d}_{p}_36_48": "出ない" for d, p in DP})   # 同 6
    B_("oki_dan5", hon=dan4, okite=lambda r: kaku(r + "/o4/hajime.json", dict(dan=5, commit=HAN[4])))
    B_("oki_commit4", hon=dan4, okite=lambda r: kaku(r + "/o4/hajime.json", dict(dan=4, commit="0" * 40)))
    B_("oki_hajime_nai", hon=dan4, okite=lambda r: os.remove(r + "/o4/hajime.json"))
    B_("oki_commit2", hon=None, okite=lambda r: kaku(r + "/o2/deguchi.json", dict(commit="0" * 40, hyou=HYOU_SHA)))
    B_("oki_commit1", hon=None, okite=lambda r: kaku(r + "/o1/deguchi.json", dict(commit="0" * 40, hyou=HYOU_SHA)))
    B_("oki_commit3", hon=ST, toshi="yamenai", okite=lambda r: kaku(r + "/o3/deguchi.json", dict(commit="0" * 40, hyou=HYOU_SHA)))
    for i in (1, 2, 3):
        B_(f"oki_hyou{i}", hon=ST, toshi="yamenai", okite=lambda r, i=i: kaku(f"{r}/o{i}/deguchi.json", dict(commit=HAN[i], hyou="0" * 64)))
        B_(f"oki_nai{i}", hon=ST, toshi="yamenai", okite=lambda r, i=i: os.remove(f"{r}/o{i}/deguchi.json"))
    # 許し
    for i, g in enumerate(KUMI):
        B_(f"mon_{i + 1}", hon=ST, toshi="yamenai", kumi=[x for x in KUMI if x != g])

    # ---- 流す
    gyouretsu, kazu = [], {}

    def hikaku(name, mode, ki, a, b, wa, wb, na, nb, ji):
        keys = sorted(set(a) | set(b) | set(ki if isinstance(ki, dict) else {}))
        ware = [k for k in keys if a.get(k) != b.get(k)]
        chigai = [k for k in keys if ki is not None and k in ki and ki[k] != "?" and (a.get(k) != ki[k] or b.get(k) != ki[k])] if ki != ST else (
            [] if a["out"] == ST and b["out"] == ST else ["out"])
        ji_nai = [w for w, t in (("a", na), ("b", nb)) if t and not all(x in t for x in ji)] if ji else []
        if "落ちた" in (a["out"], b["out"]):
            v = "落ちた"
        elif ki is None:
            v = "割れ（主）" if ware else "主（2 本は同じ）"
        elif ware:
            v = "割れ"
        elif chigai:
            v = "期待と違う"
        else:
            v = "合"
        if ji_nai:
            v += "・note に字が無い(" + "".join(ji_nai) + ")"
        kazu[v] = kazu.get(v, 0) + 1
        kk = sorted(set(ware) | set(chigai if ki != ST else []))
        if ki == ST and chigai:
            kk = ["out"]
        kika = lambda k: (ST if ki == ST else "主" if ki is None else ki.get(k))
        print(f"{v}  {name} [{mode}]" + "".join(f"\n      {k}  期待 {kika(k)} / a {a.get(k)} / b {b.get(k)}" for k in kk[:12]), flush=True)
        if a["out"] != "出た" or b["out"] != "出た":
            print(f"      a: {a['out']} {wa[:160]}\n      b: {b['out']} {wb[:160]}", flush=True)
        gyouretsu.append(dict(name=name, mode=mode, hantei=v, kitai=ki, a=a, b=b, a_why=wa, b_why=wb, ware=ware, chigai=chigai))

    for ban, (name, edits, hon, toshi, okite, ji, kumi) in enumerate(hon_mon):
        if erabu and not any(name.startswith(x) for x in erabu) and name != "zenbu":
            continue
        root = f"{oki}/ba/{ban:03d}"
        ima[0] = root
        kawatta.clear()
        kawatta.update(DAN[n] for n in edits)
        for s in (1, 2, 3, 4):
            os.makedirs(michi(root, s))
        for n, s in DAN.items():
            d = f"{michi(root, s)}/{n}"
            if n in edits:
                sp = moto_spec(n)
                for f in edits[n]:
                    f(sp)
                write(d, n, s, sp)
            else:
                os.symlink(f"{michi(base, s)}/{n}", d)
        okiba(root)
        if okite:
            okite(root)
            kawatta.update({1, 2, 3})          # 置き場の記録を替える場合は、控えた読みを使わない
        yurusu(kumi)
        a, wa, na = ateru_a(root, False)
        b, wb, nb = ateru_b(root, False)
        hikaku(name, "本", hon, a, b, wa, wb, na, nb, ji)
        if toshi != "yamenai" and (a["out"] == ST or b["out"] == ST):
            a2, wa2, na2 = ateru_a(root, True)
            b2_, wb2, nb2 = ateru_b(root, True)
            hikaku(name, "通し", None if isinstance(toshi, str) else toshi, a2, b2_, wa2, wb2, na2, nb2, ji)
        shutil.rmtree(root)                      # この道具が作った場合の置き場だけ（結びは辿らない）
        if name == "zenbu" and (a["out"] != "出た" or b["out"] != "出た"):
            print("もとの入力で出力が出ない：ここで止める", flush=True)
            break

    with open(oki + "/kekka.json", "w", encoding="utf-8") as h:
        json.dump(gyouretsu, h, ensure_ascii=False, indent=1)
    with open(oki + "/kekka.tsv", "w", encoding="utf-8") as h:
        h.write("場合\t道\t判定\t割れた項\t期待と違う項\n")
        h.writelines(f"{r['name']}\t{r['mode']}\t{r['hantei']}\t{' '.join(r['ware'])}\t{' '.join(r['chigai'])}\n" for r in gyouretsu)
    print("まとめ " + "・".join(f"{k} {v}" for k, v in sorted(kazu.items())), flush=True)
    print(f"行 {len(gyouretsu)} 秒 {time.time() - t0:.0f}", flush=True)
    return 0


if __name__ == "__main__":
    if len(sys.argv) < 4:
        raise SystemExit("使い方：awase_s45.py <kotei980.json> <表 980_LINES.md> <置き場（無いこと）> [場合の名の頭 ...]")
    sys.exit(main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]))
