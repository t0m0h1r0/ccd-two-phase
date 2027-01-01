"""#980 の S の段 5（格子 60 の S2 の 6 本）と 48→60 の組の読みの台本 a（yomi_s5_a.py）と b（yomi_b_s5.py）の突き合わせ。作った入力と偽の門だけ。
awase_s5.py <kotei980.json> <表 980_LINES.md> <置き場（無いこと。/tmp の外）> [場合の名の頭 ...]
  kotei980.json：版 518dbfa2 の design/checks/980_dai/kotei980.json（段 5 の 2 つの版でも同じ物）。表：版 f3e581bf の design/checks/980_LINES.md（どちらも SHA-256 を照らす）。
  台本は、この道具の隣の 980_s5_yomi_a・_b・980_s45_yomi_a・_b・980_s48_yomi_a・_b を <置き場>/ki へ写して読む（元は書き換えない）。
  作る物は <置き場> の下だけ。終わりに <置き場>/kekka.tsv・kekka.json。実の走り・本物の門・git・網は使わない。
初めに偽の門が使われる事と、別の過程・網が開けない事を確かめ、外れたら何もしない。
場合ごとに、2 本の main を同じ置き場に当て、出力の有無・格子 48 と 60 の 12 本の行と語と線 7・8・次数の 18 組・紙の行と語を比べる。
期待は、固定の表（f3e581bf）と決め（8278592726 と、そこが当てる 6 本）から手で書いた物（どちらの台本の出力からも取らない）。
期待が無い（「並べる」）場合と、項が「?」の所は、決めの字だけでは決まらないか、段 4 の突き合わせで訳の付いた所。2 本の出力を並べるだけ。
段 4 の前の読みの語は、2 本で渡し方が違う（a：out.json の形、b：out.json.shousai.json の形）。段 1〜4 を替えない場合は手で書いた物、替える場合は段 4 の台本 2 本の出力をそれぞれに渡す。
段 1〜3 の走りを替える場合は、本の道では照らしで止まる事が在る。その一部は、照らしを空に差し替えた「通し」も流す（実の流れには無い道）。
速くするための控え（型の状態の np.load、曲線の量、B_N、替えない段の読み）を使う。どれも同じ入力に同じ値を返す物だけ。"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
os.environ["PATH"] = "/nai"                      # git も gh も見つからない形
import sys, io, json, math, time, shutil, hashlib, resource, contextlib, subprocess, importlib.util
import numpy as np
import mpmath  # noqa: F401  （読み込みの時の動きを、下の見張りより前に済ませる）

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
HYOU = "f3e581bf41e6be8f880993bbf08a49eeed3b9954"
HYOU_SHA = "2d697b279ba850b55f1500a20d49d2da3d5614306db6a88e767c0bfa75cbfaa7"
KOTEI_SHA = "debc3e2e6af2ad4e01071a0aeb998e0d78739b5936d74e06bc9323e50c2e014d"
KOTEI5 = "c1ab1ddbd1457ee54177a1cabbec627b2abc9e707e6b9809b78077152f211720"      # 段 5 の版の kotei980.py（2 つの版で同じ。この道具の書き手が版の中身から数えた）
HA, HB = "396af7cabaabbac9051c0e50024ddc693c3e0e0d", "1c440730b26c86713e4a556187ad7f733bd50f0a"      # 段 5 の版（GB 5・GB 7）
HAN = {1: "7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9", 2: "d9b645a3293e7c3847b9e080009188883f1d69bc",
       3: "8447b7bf1919a3bd4ec98f63eade618fbfc094cc", 4: "518dbfa25892275e9ebfa3f620d37662d68449bc", 5: HA}
SUB = {1: "dan1", 2: "dan2", 3: "hon", 4: "hon", 5: "hon"}
DANS = (1, 2, 3, 4, 5)
KUMI = ["980-S-dan%d" % i for i in DANS]
DP = [(d, p) for d in "lh" for p in "123"]
GS = ("24_36", "36_48", "48_60")
NA = {1: [f"{s}_{d}_24_1" for s in ("S0", "S1") for d in "lh"] + [f"S2_{d}_24_{p}" for d, p in DP],
      2: [f"S2_{d}_36_{p}" for d, p in DP] + [f"S3_{d}_36_1" for d in "lh"],
      3: [f"S0_{d}_48_1" for d in "lh"],
      4: [f"S2_{d}_48_{p}" for d, p in DP],
      5: [f"S2_{d}_60_{p}" for d, p in DP]}      # 単位の名。走りの場所と頭の名は basho
DAN = {n: s for s, v in NA.items() for n in v}
L5, H5, L48, S36, S24, S048, S024 = "S2_l_60_1", "S2_h_60_2", "S2_l_48_1", "S2_l_36_1", "S2_l_24_1", "S0_l_48_1", "S0_l_24_1"
P36, P48, P60 = "l_1_24_36", "l_1_36_48", "l_1_48_60"
HF, MI, JO = "判定不能", "未達", "条件付き"
ST = "止まる"


def basho(n):
    """走りの場所と頭の名。格子 60 は名に歩の数が付く（段 5 の版の kotei980.py の parse・bussei：名の 5 つ目が歩の数で、時刻はそこから出る）"""
    return n + "_500" if n.split("_")[2] == "60" else n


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

# 割れる見込みの訳（字を読んだだけ）。判定は替えない。割れた時に横に出すだけ
TOOSHI_DAKE = "通しは試しだけの道。本の道は 2 本とも段 4 を開かず止まる（段 4 の突き合わせと同じ）"
KAKENAI = "書き手が書き得ない形（段 4 の突き合わせで訳の付いた形と同じ）"
WAKE = {"gyou2": TOOSHI_DAKE, "gyou2_soto": TOOSHI_DAKE, "mae1_24_nashi": TOOSHI_DAKE,
        "nan_head_soto": KAKENAI, "nan_cells_soto": KAKENAI, "sigma_ho8": KAKENAI, "sigma_ho126": KAKENAI, "sigma_ho500": KAKENAI,
        "sigma_ho8_soto": KAKENAI, "ident_ho300": KAKENAI, "s48_sigma_ho8": KAKENAI + "。README の割れ 2",
        "mae_sha_36": "README の割れ 1", "mae_sha_36_soto": "README の割れ 1", "oki_commit2": "README の割れ 1",
        "mae_b_6hon": "README の割れ 3", "mae_kami": "README の割れ 3"}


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
        json.dump(obj, h, ensure_ascii=False)


up = lambda v: math.nextafter(v, math.inf)
down = lambda v: math.nextafter(v, -math.inf)


def main(kotei, table, oki, erabu):
    t0 = time.time()
    kotei, table, oki = map(os.path.abspath, (kotei, table, oki))
    if os.path.exists(oki):
        raise SystemExit("置き場が在る：何もしない")
    if (os.path.realpath(oki) + "/").startswith("/tmp/"):
        raise SystemExit("置き場が /tmp の下：何もしない")
    if sha_file(kotei) != KOTEI_SHA or sha_file(table) != HYOU_SHA:
        raise SystemExit("kotei980.json か表の SHA-256 が違う：何もしない")
    with open(kotei, encoding="utf-8") as h:
        kz = json.load(h)

    ki, ops = oki + "/ki", oki + "/ki/tools/ops"
    os.makedirs(ops)
    for d in ("980_s5_yomi_a", "980_s5_yomi_b", "980_s45_yomi_a", "980_s45_yomi_b", "980_s48_yomi_a", "980_s48_yomi_b"):
        shutil.copytree(os.path.join(HERE, "..", d), f"{ki}/design/checks/{d}", ignore=shutil.ignore_patterns("__pycache__"))
    with open(ops + "/open_gate.py", "w", encoding="utf-8") as h:
        h.write(NISE_MON)

    def yurusu(groups):
        kaku(ops + "/yurusu.json", [[HYOU, g] for g in groups])
        open(ops + "/kiroku.txt", "w").close()

    def kiita():
        """偽の門に聞かれた組の並び。読んだら空にする"""
        with open(ops + "/kiroku.txt") as h:
            v = h.read().splitlines()
        open(ops + "/kiroku.txt", "w").close()
        return v

    A = load_mod(ki + "/design/checks/980_s5_yomi_a/yomi_s5_a.py", "awase5_a")
    B = load_mod(ki + "/design/checks/980_s5_yomi_b/yomi_b_s5.py", "awase5_b")
    AY, V4 = A.Y, B.V4                            # 2 本が呼ぶ段 4 の台本（a・b）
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
    for call in (lambda: A.gate(), lambda: AY.gate(), lambda: Y.mon()(D.HAN, KUMI[0])):
        try:
            call()
        except SystemExit as e:
            if "NISE-MON" not in str(e):
                raise SystemExit("偽の門が使われていない：何もしない（" + str(e)[:200] + "）")
        else:
            raise SystemExit("門が閉じていない：何もしない")
    f = Y.mon()
    if not (f.__code__.co_filename == ops + "/open_gate.py" and f.__globals__.get("NISE") is True and len(kiita()) == 3 and D.HAN == HYOU
            and list(A.GROUPS) == KUMI and list(B.KUMI) == KUMI):
        raise SystemExit("偽の門が使われていないか、組の名が違う：何もしない")
    try:
        subprocess.run(["git", "--version"])
    except RuntimeError:
        pass
    else:
        raise SystemExit("別の過程が開ける：何もしない")
    print("偽の門が使われ、別の過程は開けない", flush=True)
    for d in ("980_s5_yomi_a/yomi_s5_a.py", "980_s5_yomi_b/yomi_b_s5.py", "980_s45_yomi_a/yomi_s45_a.py", "980_s45_yomi_b/yomi_b_s45.py", "980_s48_yomi_a/yomi_s48_a.py",
              "980_s48_yomi_b/yomi_b.py", "980_s48_yomi_b/yomi_b_dan2.py", "980_s48_yomi_b/yomi_b_s48.py"):
        print("版", d, sha_file(f"{ki}/design/checks/{d}"), flush=True)
    SHA17 = dict(S.SHA17)
    SHA17_5 = dict(SHA17, **{"kotei980.py": KOTEI5})
    if dict(AY.FILES) != SHA17 or dict(A.Y60.FILES) != SHA17_5 or B.KOTEI5 != KOTEI5 or set(A.HAN5) != {HA, HB} or set(B.HAN5) != {HA, HB}:
        print("注意：a と b とこの道具の、17 ファイルの SHA-256 か段 5 の版の組が違う", flush=True)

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
    for A1 in (AY.A1, AY.S48.A1, A.Y60.A1, A.Y60.S48.A1):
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
        if N == 60:
            M = 500                               # 固定の表の線 6：格子 60 は 500 歩で時刻 .25
            T = M * kz["kyotsu"]["tau_h2"]["v"] / N ** 2
        else:
            T = g["T"]["v"]
            M = round(T * N ** 2 / kz["kyotsu"]["tau_h2"]["v"])
        ro = g[drop]["rho_omoi"]["v"]
        lo = ro / kz["kyotsu"]["mitsudohi"]["v"]
        inn = drop == "l"
        if kata == "S3":
            mo, mk, ten = g[drop + "100"]["mu_omoi"]["v"], g[drop + "100"]["mu_karui"]["v"], 256
        else:
            mo = mk = g[drop]["mu"]["v"]
            ten = 64
        return dict(name=basho(name), kata=kata, drop=drop, pos=pos, N=N, NC=2 * N // 3, T=T, M=M, ten=ten, gamma=g[drop]["gamma"]["v"], R=g["R"]["v"],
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
        # dual：床 F の歩ごとの和の大きさ。格子 60 は 2e-17（Σ 3e-14 ＋ S0 の 10 倍 1e-13 で、100F は約 1.3e-11）
        return dict(u=[amp(name)] * (M + 1), spd=[10 * amp(name)] * (M + 1), dual=2e-17 if DAN[name] == 5 else 1e-16, head={}, rows=[], curves={}, dg={}, gate=None, bn=None, ato=[])

    def write(d, name, stage, sp):
        os.makedirs(d)
        C = teisu(name)
        M, E, na = C["M"], 1e-30, C["name"]
        tpl, c0, A0 = kata_of(C)
        cur = {k: fn(C, c0, A0) for k, fn in sp["curves"].items()}
        ck = lambda k: cur.get(k, c0)
        area = lambda k: Y.menseki(cur[k]) if k in cur else A0
        B_N = Y.BN(c0, C["gamma"])[0]
        head = dict(name=na, kind=C["kata"], drop=C["drop"], pos=C["pos"], kazu=None, hyou=HYOU_SHA, kn=True, N=C["N"], Nc=C["NC"], M=M, ten=C["ten"],
                    NTH=C["ten"] * C["NC"], DEEP=0, CQ=.01, force=False, load=False, U=[0.0, 0.0], center=C["ctr"], T=C["T"], tau=C["T"] / M,
                    SGM=C["gamma"], R=C["R"], rL=C["rL"], rH=C["rH"], muL=C["muL"], muH=C["muH"], theta=.08,
                    start_sha256=hashlib.sha256(ck(0).tobytes()).hexdigest(), sha256=dict(SHA17_5 if stage == 5 else SHA17))
        head.update(sp["head"])
        rec = lambda k: dict(k=k, u_rho=sp["u"][k], umax_L=sp["spd"][k] / 2, umax_H=sp["spd"][k], area=area(k), E=E)
        rows = [dict(head=head), dict(lines=dict(curve=1e-13)), dict(rec=rec(0))]
        for n in range(M):
            rows.append(dict(rec=dict(rec(n + 1), cells=[0, 0], E_step=dict(before=E, after=E, visc=1e-33), work=0.0, dsurf=0.0,
                                      stop=dict(theta=1e-18, map=1e-18),
                                      kn=dict(L0=1.6, L1=1.6, work_s=0.0, work_e=0.0, drop=0.0, mu=0.0, dA=0.0, dual_s=sp["dual"], dual_e=sp["dual"],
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
            h.write(sp["bn"](na, B_N) if sp["bn"] else json.dumps(dict(name=na, B_N=Y.mp.nstr(B_N, 17))) + "\n")
        dg = dict(name=na, steps=M, log_sha256=sha_file(d + "/log"), gate_sha256=sha_file(d + "/gate.jsonl"), commit=HAN[stage])
        dg.update(sp["dg"])
        kaku(d + "/deguchi.json", dg)
        for fn in sp["ato"]:
            fn(d)

    base = oki + "/moto"
    michi = lambda root, s: f"{root}/o{s}/{SUB[s]}"
    for n, s in DAN.items():
        write(f"{michi(base, s)}/{basho(n)}", n, s, moto_spec(n))
    print("もとの走りを作った", len(DAN), "秒", round(time.time() - t0), flush=True)

    def okiba(root):
        for i in (1, 2, 3):
            kaku(f"{root}/o{i}/deguchi.json", dict(commit=HAN[i], hyou=HYOU_SHA))
        for i in (4, 5):
            kaku(f"{root}/o{i}/hajime.json", dict(dan=i, commit=HAN[i], mita="0" * 10))

    okiba(base)

    # ---- 2 本の main を当てる。替えない段の読みは控える
    a_load, a_mae, a_terasu, a_terasu4, a_yomu5 = AY.load_one, AY.mae_go, AY.terasu, A.terasu4, A.yomu_5
    b_terashi, b_terashi4 = V4.terashi, B.terashi4
    a_tana, moto_kekka = {}, {}
    moto_michi = {os.path.realpath(f"{michi(base, s)}/{basho(n)}") for n, s in DAN.items()}
    kawatta = set()                               # この場合に替えた段（控えを使わない段）

    def a_load_hikae(d, name, how):
        r = os.path.realpath(d)
        if r not in moto_michi:
            return a_load(d, name, how)
        if (r, how) not in a_tana:
            a_tana[(r, how)] = a_load(d, name, how)
        return a_tana[(r, how)]

    def a_yomu5_hikae(d, name):
        r = os.path.realpath(d)
        if r not in moto_michi:
            return a_yomu5(d, name)
        k = (r, name, A.Y60.HAN)                  # 照らす版は引数で替わる
        if k not in a_tana:
            a_tana[k] = a_yomu5(d, name)
        return a_tana[k]

    def a_mae_hikae(outs, kz_):
        if kawatta & {1, 2, 3}:
            return a_mae(outs, kz_)
        if "a" not in moto_kekka:
            moto_kekka["a"] = a_mae(outs, kz_)
        return dict(moto_kekka["a"])

    def b_hikae(key, fn, hazureru):
        def g(*args):
            if kawatta & hazureru:
                return fn(*args)
            if key not in moto_kekka:
                moto_kekka[key] = fn(*args)
            return moto_kekka[key]
        return g

    AY.load_one, AY.mae_go, A.yomu_5 = a_load_hikae, a_mae_hikae, a_yomu5_hikae
    V4.yomu1 = b_hikae("b1", V4.yomu1, {1})
    V4.yomu2 = b_hikae("b2", V4.yomu2, {1, 2})
    V4.yomu3 = b_hikae("b3", V4.yomu3, {3})
    V4.yomu4 = b_hikae("b4", V4.yomu4, {1, 2, 3, 4})
    # 台本 b は、段 1・2 の頭を読み直す時に走りの場所を使う。控えた走りの場所は前の場合の物（片付け済み）なので、今の場合の同じ場所へ付け替える
    ima, b_han12 = [None], V4.han12
    V4.han12 = lambda d, *a: b_han12(ima[0] + d[len(f"{oki}/ba/000"):] if d.startswith(f"{oki}/ba/") else d, *a)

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
        return ("出た" if os.path.exists(out) else "終わったのに出力が無い"), ""

    def yomu_json(f):
        with open(f, encoding="utf-8") as h:
            return json.load(h)

    def terasu_kara(toshi):
        """通し：段 1〜3 と段 4 の語の照らしを空にする"""
        AY.terasu, A.terasu4 = ((lambda go: None), (lambda go, mae: None)) if toshi else (a_terasu, a_terasu4)
        V4.terashi, B.terashi4 = ((lambda *a: []), (lambda *a: [])) if toshi else (b_terashi, b_terashi4)

    def ateru_a(root, v, toshi):
        """(比べる形, 止まった字, note の字, 出力)"""
        terasu_kara(toshi)
        out = root + "/a.json"
        how, why = yobu(lambda: A.main(*[f"{root}/o{i}" for i in DANS], v["han"], root + "/mae_a.json", v["kotei"], v["hyou"], out), out)
        if how != "出た":
            return {"out": how}, why, "", None
        q = yomu_json(out)
        kami = q["sheets"]["S"]
        o = {"out": how, "kami": (min(kami["rows"]) if kami["rows"] else None, kami["word"])}
        for n in NA[4] + NA[5]:
            _, d, g, p = n.split("_")
            r = q["runs"][n]
            row, word = r["row"], r["word"]
            if row is None:                       # a は次数の行を組の側に置く。b と同じ形にそろえる（格子 48 は 36→48、60 は 48→60 の組の行）
                z = q["jisuu"][f"S2_{d}_{p}_" + ("36-48" if g == "48" else "48-60")]
                row, word = z["row"], z["word"]
            o["run:" + n] = (row, word)
            o["line:" + n] = (r["lines"]["7"]["pass"], r["lines"]["8"]["pass"])
        for d, p in DP:
            for g in GS:
                z = q["jisuu"][f"S2_{d}_{p}_{g.replace('_', '-')}"]
                st = z["state"] or ""
                o[f"pair:{d}_{p}_{g}"] = ("出ない" if z["row"] in (1, 2, 10) else "丸" if st.startswith("丸め") else "読" if z["row"] == 5
                                          else "外" if z["row"] == 6 else "通" if st.startswith("1.8 以上") else "?" + st[:20])
        return o, why, q["runs"][L5]["note"], q

    def ateru_b(root, v, toshi):
        terasu_kara(toshi)
        out = root + "/b.json"
        how, why = yobu(lambda: B.main(*[michi(root, i) for i in DANS], v["han"], root + "/mae_b.json", v["kotei"], v["hyou"], out), out)
        if how != "出た":
            return {"out": how}, why, "", None
        q, sai = yomu_json(out), yomu_json(out + ".shousai.json")
        o = {"out": how, "kami": (q["sheets"]["S"]["row"], q["sheets"]["S"]["word"])}
        for n in NA[4] + NA[5]:
            r, x = q["runs"][basho(n)], sai[basho(n)]
            o["run:" + n] = (x["row"], x["word"])
            o["line:" + n] = (r["lines"]["7"]["pass"], r["lines"]["8"]["pass"])
        for d, p in DP:
            for g in GS:
                k = q["pairs"].get(f"{d}_{p}_{g}", {}).get("kumi", "")
                o[f"pair:{d}_{p}_{g}"] = ("丸" if k.startswith("丸め") else "通" if k.startswith("1.8 以上") else "読" if k.startswith(("読めない", "行 5"))
                                          else "外" if k.startswith("1.8 より小さい") else "出ない")
        return o, why, " ".join(sai[basho(L5)]["chui"] + sai[basho(L5)]["wake"]), q

    def sankou(qa, qb):
        """参考：2 本とも数が在る欄の値の違い（語の合う・割れには数えない）。線 7・8 の欄の値と、36→48・48→60 の傾き・床 F・Σe_n"""
        if qa is None or qb is None:
            return []
        kazu_ = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)
        o = []
        for n in NA[4] + NA[5]:
            for k in ("7", "8"):
                x, y = qa["runs"][n]["lines"][k]["worst"], qb["runs"][basho(n)]["lines"][k]["worst"]
                if kazu_(x) and kazu_(y) and not math.isclose(x, y, rel_tol=1e-3, abs_tol=2e-15):
                    o.append(f"{n} の線 {k} の欄 a {x!r} b {y!r}")
        for d, p in DP:
            for g in ("36_48", "48_60"):
                za, zb = qa["jisuu"][f"S2_{d}_{p}_{g.replace('_', '-')}"], qb["pairs"].get(f"{d}_{p}_{g}", {})
                for na, ka, kb, ab in (("傾き", "katamuki", "katamuki", 1e-9), ("F", "F", "F", 0.0), ("Σe_n", "sum_e_n", "F_zan", 0.0)):
                    x, y = za.get(ka), zb.get(kb)
                    if kazu_(x) and kazu_(y) and not math.isclose(x, y, rel_tol=1e-6, abs_tol=ab):
                        o.append(f"{d}_{p}_{g} の{na} a {x!r} b {y!r}")
        return o

    # ---- 段 4 の前の読みの語のファイル（2 本で形が違う）
    def te_a():
        return dict(runs={n: [None, None] for n in NA[4]}, jisuu={f"S2_{d}_{p}_{g}": [None, None] for d, p in DP for g in ("24-36", "36-48")}, sheets={"S": {"word": None}})

    def te_b():
        return {n: dict(row=None, word=None) for n in NA[4]}

    def mae_te(root):
        kaku(root + "/mae_a.json", te_a())
        kaku(root + "/mae_b.json", te_b())

    def mae_moto(root, v):
        """段 4 の台本 2 本を同じ置き場に当て、その出力をそれぞれの相手にする。どちらかが止まれば手で書いた物（段 5 の台本も同じ所で止まるはず）"""
        terasu_kara(False)
        pa, pb = root + "/d4a.json", root + "/d4b.json"
        ha, wa = yobu(lambda: AY.main(*[f"{root}/o{i}" for i in (1, 2, 3, 4)], v["kotei"], v["hyou"], pa), pa)
        hb, wb = yobu(lambda: V4.main(*[michi(root, i) for i in (1, 2, 3, 4)], v["kotei"], v["hyou"], pb), pb)
        if ha == hb == "出た":
            shutil.copyfile(pa, root + "/mae_a.json")
            shutil.copyfile(pb + ".shousai.json", root + "/mae_b.json")
            return "段 4 の台本の出力"
        mae_te(root)
        return f"手（段 4 の台本：a {ha} {wa[:60]}／b {hb} {wb[:60]}）"

    # ---- 期待の形
    N0 = (None, None, True, True)

    def ki_(runs=None, pairs=None, kami="auto"):
        """runs：名 -> (行, 語, 線 7, 線 8) か "?"。pairs：組 -> 通・丸・読・外・出ない・"?"。書かない所は「語なし・内・通」"""
        o = {"out": "出た"}
        for n in NA[4] + NA[5]:
            v = (runs or {}).get(n, N0)
            o["run:" + n], o["line:" + n] = ("?", "?") if v == "?" else ((v[0], v[1]), (v[2], v[3]))
        for d, p in DP:
            for g in GS:
                o[f"pair:{d}_{p}_{g}"] = (pairs or {}).get(f"{d}_{p}_{g}", "通")
        if kami == "auto":                        # 決め 8278592726：未達が在れば未達。全部そろって読めれば条件付き。ほかは出さない
            rr = [o["run:" + n] for n in NA[4] + NA[5]]
            mi = [r[0] for r in rr if r != "?" and r[1] == MI]
            pp = [o[f"pair:{d}_{p}_{g}"] for d, p in DP for g in GS]
            kami = ((min(mi), MI) if mi else (None, JO) if all(r == (None, None) for r in rr) and all(x in ("通", "丸") for x in pp)
                    else (None, None) if any(r != "?" and r[1] == HF for r in rr) or any(x in ("出ない", "読") for x in pp) else "?")
        o["kami"] = kami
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

    def npz_kae(f, key, fn):
        def g(d):
            with np_load(f"{d}/{f}", allow_pickle=False) as q:
                a = {k: np.array(q[k]) for k in q.files}
            a[key] = fn(a[key])
            os.remove(f"{d}/{f}")                 # 型への結びを外してから書く
            np.savez(f"{d}/{f}", **a)
        return ato(g)

    def npz_nan(f, key):
        return npz_kae(f, key, lambda x: np.full_like(x, np.nan))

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

    # ---- 線 7・6 の境の数
    CL = teisu(L5)
    Bf = float(Y.BN(kata_of(CL)[1], CL["gamma"])[0])
    aT = 1.02 * Bf                                # 線 7 の境の計算の順は 8232694164 の 7
    lim = math.sqrt(CL["gamma"] / (max(CL["rL"], CL["rH"]) * CL["R"])) / 1000
    u24, u36, u48, u60 = amp(S24), amp(S36), amp(L48), amp(L5)
    print("格子 60 の数：歩", CL["M"], "時刻", repr(CL["T"]), "B_N", repr(Bf), "線 7 の境", repr(aT), "速さの線", repr(lim), "u", repr(u48), repr(u60), flush=True)
    for n in NA[5] + NA[4] + NA[2] + NA[1]:
        C = teisu(n)
        if C["kata"] == "S2" and not float(Y.BN(kata_of(C)[1], C["gamma"])[0]) > 4 * amp(n):
            raise SystemExit("作った値が線 7 の内でない：止める " + n)

    R1, R1y = (1, HF, None, None), (1, HF, True, True)
    R2, R5, R6, R10 = (2, HF, True, True), (5, HF, True, True), (6, MI, True, True), (10, HF, True, True)
    R47, R48, R4n = (4, MI, False, True), (4, MI, True, False), (4, MI, False, None)
    ds = lambda k, v: rec(k, lambda q: set_(q["kn"], "dual_s", v))
    de = lambda k, v: rec(k, lambda q: set_(q["kn"], "dual_e", v))
    de_zen = lambda v: gyou(lambda J: [set_(q["rec"]["kn"], "dual_e", v) for q in J[3:-1]] and None)
    soto, soto48 = one(400, spd=1.0), one(1000, spd=1.0)
    nan_u = rec(5, lambda q: set_(q, "u_rho", math.nan))
    theta, theta5 = atama(sha256=dict(SHA17, **{"theta.py": "0" * 64})), atama(sha256=dict(SHA17_5, **{"theta.py": "0" * 64}))
    bad1 = ki_({L5: R1}, {P60: "出ない"})
    l48, l60 = [f"S2_l_48_{p}" for p in "123"], [f"S2_l_60_{p}" for p in "123"]
    lp = lambda v, *gs: {f"l_{p}_{g}": v for p in "123" for g in gs}
    zp = lambda v, *gs: {f"{d}_{p}_{g}": v for d, p in DP for g in gs}
    hon_mon = []

    def B_(name, edits=None, hon="moto", toshi=None, okite=None, ji=(), kumi=KUMI, han=HA, mae=None, kawa=None, kotei_=None, hyou_=None):
        """hon：本の道の期待（"moto" は全部内、None は並べるだけ、ST は 2 本とも止まる）。toshi：通しの期待（None は通しを流さない、"narabe" は並べるだけ）。
        okite：置き場を触る手。kawa：okite が替えた段（書かなければ 1〜4）。mae：段 4 の前の語（None は自動、"te" は手、"moto" は段 4 の台本の出力、関数は置き場に自分で書く）"""
        edits = edits or {}
        k = {DAN[n] for n in edits} | (set(kawa) if kawa is not None else {1, 2, 3, 4} if okite else set())
        hon_mon.append(dict(name=name, edits=edits, hon=ki_() if isinstance(hon, str) and hon == "moto" else hon, toshi=toshi, okite=okite, ji=ji, kumi=kumi, han=han,
                            mae=mae or ("moto" if k & {1, 2, 3, 4} else "te"), kawa=k, kotei=kotei_ or kotei, hyou=hyou_ or table))

    def K(name, edit, hon, ji=()):
        """格子 60 の 1 本（中が軽い滴、位置 1）だけを替える"""
        B_(name, {L5: edit}, hon, ji=ji)

    hj = lambda i, **kw: lambda r: kaku(f"{r}/o{i}/hajime.json", dict(dict(dan=i, commit=HAN[i]), **kw))

    B_("zenbu")
    B_("zenbu_mae_moto", mae="moto")              # 段 4 の台本 2 本の出力を、そのまま相手に渡せるか
    # ---- 線 7（格子 60 は全部の歩が時刻 .25 までなので、|u| を境まで上げると線 6 も外になる）
    K("sen7_u_uchi", [one(250, u=aT * (1 - 1e-9))], ki_({L5: R6}, {P60: "外"}))
    K("sen7_u_soto", [one(250, u=aT * (1 + 1e-9))], ki_({L5: R47}, {P60: "外"}))
    K("sen7_u_chou", [one(500, u=aT)], ki_({L5: R6}, {P60: "外"}))
    K("sen7_u_ulp", [one(500, u=up(aT))], ki_({L5: R47}, {P60: "外"}))
    K("sen7_u_ho0", [one(0, u=aT * (1 + 1e-9))], ki_({L5: R47}, {P60: "外"}))
    K("sen7_haya_chou", [one(5, spd=lim)], ki_())
    K("sen7_haya_soto", [one(5, spd=up(lim))], ki_({L5: R47}))
    K("sen7_haya_ho0", [one(0, spd=up(lim))], ki_({L5: R47}))
    K("sen7_haya_ho500", [one(500, spd=up(lim))], ki_({L5: R47}))
    # ---- 線 8
    K("sen8_menseki_uchi", [futoi(3, 1e-13)], ki_())
    K("sen8_menseki_soto", [futoi(3, 1e-10)], ki_({L5: R48}))
    K("sen8_menseki_ho500", [futoi(500, 1e-10)], ki_({L5: R48}))
    K("sen8_katachi_uchi", [yama(3, 5e-6)], ki_())
    K("sen8_katachi_soto", [yama(3, 2e-5)], ki_({L5: R48}))
    K("sen8_ookii", [futoi(3, 3e-6)], ki_({L5: R48}))
    z0, tL = complex(*CL["ctr"]), kakudo(CL)
    # 中点の曲線だけを替える形。圧力の跳びがどれだけ動くかは手で出していないので、並べるだけ
    K("sen8_cm_bai", [npz_kae("st_250.npz", "cm", lambda c: z0 + (c - z0) * (1 + 1e-3))], None)
    K("sen8_cm_yama", [npz_kae("st_250.npz", "cm", lambda c: z0 + (c - z0) * (1 + .02 * np.cos(3 * tL)))], None)
    # ---- 線 6 の 48→60
    saka = lambda p: u48 / 1.25 ** p
    K("sen6_179", [zen(saka(1.79))], ki_({L5: R6}, {P60: "外"}))
    K("sen6_181", [zen(saka(1.81))], ki_())
    for na, v in (("shita", down(saka(1.8))), ("chou", saka(1.8)), ("ue", up(saka(1.8)))):
        uchi = math.log(u48 / v) / math.log(60 / 48) >= 1.8
        K("sen6_180_" + na, [zen(v)], ki_() if uchi else ki_({L5: R6}, {P60: "外"}))
    for k in (0, 126, 500):                       # 格子 60 は歩 0〜500 の全部が時刻 .25 まで（126 は歩の数の 4 分の 1 のすぐ後）
        K(f"sen6_ho{k}", [one(k, u=6e-11)], ki_({L5: R6}, {P60: "外"}))
    B_("sen6_48_ho320", {L5: [zen(saka(1.79))], L48: [one(320, u=8e-11)]})          # 格子 48 は歩 320 まで
    B_("sen6_48_ho321", {L5: [zen(saka(1.79))], L48: [one(321, u=8e-11)]}, ki_({L5: R6}, {P60: "外"}))
    K("sen6_to_sen7", [zen(saka(1.79)), soto], ki_({L5: R47}, {P60: "外"}))
    K("marume", [zen(9e-12)], ki_(None, {P60: "丸"}))
    K("marume_chou", [zen(1e-11)], ki_(None, {P60: "丸"}))
    K("marume_ue", [zen(up(1e-11))], ki_({L5: R5}, {P60: "読"}))          # 1e-11 を超え、100F（約 1.3e-11）より小さい
    B_("marume_zenbu", {L5: [zen(9e-12)], L48: [zen(9e-12)], S36: [zen(9e-12)], S24: [zen(2e-11)]}, ki_(None, {P36: "丸", P48: "丸", P60: "丸"}))
    # ---- 行 5 と床 F
    K("gyou5_F", [de_zen(1e-12)], ki_({L5: R5}, {P60: "読"}))
    for k in (1, 126, 500):                       # Σe_n は歩 1〜500 の全部。1 歩だけ 5e-13 で、100F は約 6.3e-11
        K(f"gyou5_ho{k}", [de(k, 5e-13)], ki_({L5: R5}, {P60: "読"}))
    K("gyou5_to_sen7", [de_zen(1e-12), soto], ki_({L5: R47}, {P60: "読"}))
    B_("gyou5_S0_48_ho320", {S048: [one(320, u=4e-14)]}, ki_({n: R5 for n in l60}, lp("読", "48_60")))          # 10 倍で 4e-13。48→60 だけが読めない
    B_("gyou5_S0_48_ho321", {S048: [one(321, u=4e-14)]})
    B_("gyou5_S0_48_ryouhou", {S048: [one(320, u=1e-11)]}, ki_({n: R5 for n in l48 + l60}, lp("読", "36_48", "48_60")))
    B_("gyou5_S0_24", {S024: [one(80, u=1e-11)]}, ki_(None, lp("読", "24_36")))          # 格子 24 の S0 は 48→60 の床に使わない
    B_("gyou5_36", {S36: [de_zen(1e-12)]}, ki_(None, {P36: "読"}))
    # ---- 行 2 と、時刻 .25 まででだけ 1e-11 以下（INVALID）
    hikui = [zen(9e-12)]
    hi3 = {L5: hikui, L48: hikui, S36: hikui}
    iv, maru = {P36: "出ない", P48: "出ない", P60: "出ない"}, {P36: "丸", P48: "丸", P60: "丸"}
    B_("t25_invalid", {**hi3, S24: [made(80, 1e-11, 5e-10)]}, ki_({L48: R1y, L5: R1y}, iv))
    B_("t25_2e-11", {**hi3, S24: [made(80, 2e-11, 5e-10)]}, ki_(None, maru))
    B_("t25_ho80", {**hi3, S24: [made(10 ** 9, 1e-11, 0), one(80, u=5e-10)]}, ki_(None, maru))
    B_("t25_ho81", {**hi3, S24: [made(10 ** 9, 1e-11, 0), one(81, u=5e-10)]}, ki_({L48: R1y, L5: R1y}, iv))
    B_("t25_soto", {**hi3, L5: hikui + [soto], S24: [made(80, 1e-11, 5e-10)]}, ki_({L48: R1y, L5: R47}, iv))
    B_("gyou2", {S24: [zen(1e-11)]}, ST, ki_({L48: R2, L5: R2}, {P36: "出ない", P48: "?", P60: "?"}))
    B_("gyou2_soto", {S24: [zen(1e-11)], L5: [soto]}, ST, ki_({L48: R2, L5: R47}, {P36: "出ない", P48: "?", P60: "?"}))
    # ---- NaN・無限（格子 60 の走り）
    K("nan_u_uchi", [nan_u], bad1, ji=("u_rho", "5"))
    K("nan_u_soto", [nan_u, soto], ki_({L5: R4n}, {P60: "出ない"}), ji=("u_rho", "5"))
    K("nan_u_soto_u", [nan_u, one(400, u=1.0)], ki_({L5: R4n}, {P60: "出ない"}), ji=("u_rho", "5"))
    K("nan_u_soto8", [rec(1, lambda q: set_(q, "u_rho", math.nan)), futoi(3, 1e-10)], ki_({L5: (4, MI, None, False)}, {P60: "出ない"}), ji=("u_rho", "1"))
    K("nan_u_ho500", [rec(500, lambda q: set_(q, "u_rho", math.nan))], bad1, ji=("u_rho", "500"))
    K("nan_sen6", [zen(saka(1.79)), nan_u], bad1, ji=("u_rho", "5"))          # 有限の数の線 6 の外は、行 4 の下の形に入らない（8219544969 の 1 は線 7・8）
    K("nan_umax_onaji_ho", [rec(5, lambda q: set_(q, "umax_L", math.nan)), one(5, spd=1.0)], ki_({L5: R4n}, {P60: "出ない"}), ji=("umax_L", "5"))
    K("nan_dual_uchi", [ds(8, math.nan)], bad1, ji=("dual_s", "8"))
    K("nan_dual_soto", [ds(8, math.nan), soto], ki_({L5: R4n}, {P60: "出ない"}), ji=("dual_s", "8"))
    K("inf_u_uchi", [rec(5, lambda q: set_(q, "u_rho", math.inf))], bad1, ji=("u_rho", "5"))
    K("inf_u_soto", [rec(5, lambda q: set_(q, "u_rho", math.inf)), soto], ki_({L5: R4n}, {P60: "出ない"}), ji=("u_rho", "5"))
    K("nan_cm_uchi", [npz_nan("st_300.npz", "cm")], bad1, ji=("cm", "300"))
    K("nan_cm_soto", [npz_nan("st_300.npz", "cm"), soto], ki_({L5: R4n}, {P60: "出ない"}), ji=("cm", "300"))
    K("nan_y1_uchi", [npz_nan("s_002.npz", "y1")], bad1, ji=("y1",))
    K("nan_y1_soto", [npz_nan("s_002.npz", "y1"), soto], ki_({L5: R4n}, {P60: "出ない"}), ji=("y1",))
    K("nan_c0_u", [npz_nan("s_000.npz", "c1"), one(400, u=1.0)], None)
    K("nan_c0_haya", [npz_nan("s_000.npz", "c1"), soto], ki_({L5: R4n}, {P60: "出ない"}))
    K("nan_E_next_soto", [gyou(lambda J: set_(J[-1], "E_next", [math.nan, 1e-30])), soto], ki_({L5: R4n}, {P60: "出ない"}), ji=("E_next",))
    K("nan_head_uchi", [atama(muL=math.nan)], bad1, ji=("muL",))
    K("nan_head_soto", [atama(muL=math.nan), soto], bad1, ji=("muL",))
    K("nan_cells_soto", [rec(3, lambda q: set_(q, "cells", [math.nan, 0])), soto], bad1, ji=("cells",))
    K("nan_t_uchi", [npz_nan("st_002.npz", "t")], ki_())
    K("nan_t_soto", [npz_nan("st_002.npz", "t"), soto], ki_({L5: R47}))
    K("nan_tsukawanai", [rec(5, lambda q: set_(q, "e_H", math.nan))], ki_())
    K("nan_kake_soto", [nan_u, rec(9, lambda q: q["kn"].pop("dual_e")), soto], bad1)
    K("nan_atama_soto", [nan_u, theta5, soto], bad1)
    K("nan_han_soto", [nan_u, dg(commit=HB), soto], bad1)
    K("nan_bn_soto", [nan_u, soto, ato(lambda d: kaku(d + "/bn.json", dict(name=basho(L5), B_N="nan")))], bad1)
    # ---- 行 10（Σe_n・恒等式の差が有限でない）
    for k in (8, 126, 500):
        K(f"sigma_ho{k}", [ds(k, 1e308)], ki_({L5: R10}, {P60: "出ない"}))
    K("sigma_ho8_soto", [ds(8, 1e308), soto], ki_({L5: R47}, {P60: "出ない"}))
    K("ident_ho300", [rec(300, lambda q: q["kn"].update(L0=-1.7e308, L1=1.7e308, work_s=-1e308))], None)
    # ---- 欠け・形・頭（格子 60 の 1 本）
    for na, ed in (("done_nai", gyou(lambda J: J[:-1])), ("died", gyou(lambda J: J[:300] + [dict(died=298, why="x")])),
                   ("paused", gyou(lambda J: J[:-1] + [dict(paused=500, E_next=[1e-30, 1e-30])])),
                   ("head_2", gyou(lambda J: J[:1] + J)), ("lines_nai", gyou(lambda J: J[:1] + J[2:])),
                   ("sha_amari", atama(sha256=dict(SHA17_5, **{"x.py": "0" * 64}))), ("sha_theta", theta5), ("sha_kotei4", atama(sha256=dict(SHA17))),
                   ("head_N", atama(N=48)), ("head_T", atama(T=1.0)), ("head_M", atama(M=2000)), ("head_na", atama(name=L5)),
                   ("bn_chigau", ato(lambda d: kaku(d + "/bn.json", dict(name=basho(L5), B_N="2e-6")))), ("bn_na", ato(lambda d: kaku(d + "/bn.json", dict(yomu_json(d + "/bn.json"), name=L5)))),
                   ("dg_na", dg(name=L5)), ("dg_steps", dg(steps=2000)),
                   ("state_kake", kesu("st_300.npz")), ("state_owari", kesu("s_500.npz")), ("ran_kake", rec(9, lambda q: q["kn"].pop("dual_e"))),
                   ("ho_kake", gyou(lambda J: J[:12] + J[13:])), ("gate_tarinai", lambda sp: sp.update(gate=[1, *range(10, 500, 10)])),
                   ("gate_nai", kesu("gate.jsonl")), ("deguchi_nai", kesu("deguchi.json")), ("log_nai", kesu("log")), ("bn_nai", kesu("bn.json")),
                   ("yomenai_gyou", gyou(lambda J: J[:9] + ["{x"] + J[9:])), ("done_ato", gyou(lambda J: J + [dict(extra=1)])),
                   ("area_chigau", rec(7, lambda q: set_(q, "area", q["area"] * (1 + 2e-9)))),
                   ("start_sha", atama(start_sha256="0" * 64))):
        K("kake_" + na, [ed], bad1)
    K("kake_died_soto", [gyou(lambda J: J[:450] + [dict(died=448, why="x")]), soto], bad1)
    K("kake_done_soto", [gyou(lambda J: J[:-1]), soto], bad1)
    K("amari_state", [ato(lambda d: os.symlink(os.readlink(d + "/s_500.npz"), d + "/s_501.npz"))], bad1)
    K("bn_suugyou", [lambda sp: sp.update(bn=lambda name, b: json.dumps(dict(name=name, B_N=Y.mp.nstr(b, 17)), indent=1) + "\n")], bad1)
    # 走りの場所の名
    o5 = lambda r, n: f"{michi(r, 5)}/{n}"
    B_("na_500_nashi", hon=bad1, kawa=(), okite=lambda r: os.rename(o5(r, basho(L5)), o5(r, L5)))          # 名に歩の数が無い場所
    B_("na_1hon_nai", hon=bad1, kawa=(), okite=lambda r: os.remove(o5(r, basho(L5))))                      # 場合の置き場の結びを外すだけ
    dan5_1 = ki_({n: R1 for n in NA[5]}, zp("出ない", "48_60"))
    B_("na_zenbu_nai", hon=dan5_1, kawa=(), okite=lambda r: [os.remove(o5(r, basho(n))) for n in NA[5]])
    # ---- 段 5 の版と置き場の記録
    zenbu_b = {n: [dg(commit=HB)] for n in NA[5]}
    K("han5_1hon_gb7", [dg(commit=HB)], bad1)
    K("han5_1hon_gb7_soto", [dg(commit=HB), soto], bad1)
    K("han5_1hon_dan4", [dg(commit=HAN[4])], bad1)
    K("han5_1hon_shiranai", [dg(commit="0" * 40)], bad1)
    K("han5_1hon_nai", [ato(lambda d: kaku(d + "/deguchi.json", {k: v for k, v in yomu_json(d + "/deguchi.json").items() if k != "commit"}))], bad1)
    B_("han5_zenbu_gb7", zenbu_b, ki_(), okite=hj(5, commit=HB), kawa=(), han=HB)
    B_("han5_gb7_yurushi_gb5", zenbu_b, dan5_1, okite=hj(5, commit=HB), kawa=())
    B_("han5_gb7_hajime_gb5", zenbu_b, dan5_1)
    B_("han5_gb5_yurushi_gb7", hon=dan5_1, han=HB)
    B_("oki5_gb7", hon=dan5_1, okite=hj(5, commit=HB), kawa=())
    B_("oki5_gb7_soto", {L5: [soto]}, dan5_1, okite=hj(5, commit=HB), kawa=())
    B_("oki5_dan4", hon=dan5_1, okite=hj(5, dan=4), kawa=())
    B_("oki5_commit4", hon=dan5_1, okite=hj(5, commit=HAN[4]), kawa=())
    B_("oki5_nai", hon=dan5_1, okite=lambda r: os.remove(r + "/o5/hajime.json"), kawa=())
    B_("oki5_narabi", hon=dan5_1, okite=lambda r: kaku(r + "/o5/hajime.json", []), kawa=())
    for na, h in (("shiranai", "0" * 40), ("mijikai", HA[:8]), ("dan4", HAN[4]), ("oomoji", HA.upper())):
        B_("han5_arg_" + na, hon=ST, han=h)
    # ---- 段 4 の前の語（渡し方は 2 本で違う）
    def mae_kae(fa, fb):
        def f(root):
            qa, qb = te_a(), te_b()
            fa(qa), fb(qb)
            kaku(root + "/mae_a.json", qa)
            kaku(root + "/mae_b.json", qb)
        return f

    def mae_ji(t):
        def f(root):
            for x in "ab":
                with open(f"{root}/mae_{x}.json", "w", encoding="utf-8") as h:
                    h.write(t)
        return f

    def mae_gyaku(root):
        kaku(root + "/mae_a.json", te_b())
        kaku(root + "/mae_b.json", te_a())

    nani = lambda q: None
    w_ = lambda r, g: dict(row=r, word=g)
    B_("mae_nai", hon=ST, mae=lambda root: None)
    B_("mae_kowareta", hon=ST, mae=mae_ji("{"))
    B_("mae_kara", hon=ST, mae=mae_ji("{}"))
    B_("mae_gyaku", hon=ST, mae=mae_gyaku)        # 2 つのファイルを取り違えて渡す
    B_("mae_kake_1", hon=ST, mae=mae_kae(lambda q: q["runs"].pop(L48), lambda q: q.pop(L48)))
    B_("mae_ran_nai", hon=ST, mae=mae_kae(lambda q: q["runs"].update({L48: dict(row=None)}), lambda q: q.update({L48: dict(row=None)})))
    B_("mae_chigau_4", hon=ST, mae=mae_kae(lambda q: q["runs"].update({L48: [4, MI]}), lambda q: q.update({L48: w_(4, MI)})))
    B_("mae_chigau_gyou", hon=ST, mae=mae_kae(lambda q: q["runs"].update({L48: [1, HF]}), lambda q: q.update({L48: w_(1, HF)})))
    B_("mae_chigau_5", hon=ST, mae=mae_kae(lambda q: q["jisuu"].update({"S2_l_1_36-48": [5, HF]}), lambda q: q.update({L48: w_(5, HF)})))
    B_("mae_chigau_36", hon=ST, mae=mae_kae(lambda q: q["jisuu"].update({"S2_l_1_24-36": [5, HF]}), lambda q: q.update({S36: w_(5, HF)})))
    B_("mae_go_hen", hon=ST, mae=mae_kae(lambda q: q["runs"].update({L48: [3, "x"]}), lambda q: q.update({L48: w_(3, "x")})))
    B_("mae_b_6hon", hon=None, mae=mae_kae(lambda q: q["jisuu"].update({"S2_l_1_24-36": [5, HF]}), nani))          # 前の格子 36 の行 5 を、b には 6 本だけ（書く口が無い形）で渡す
    B_("mae_kami", hon=None, mae=mae_kae(lambda q: q["sheets"]["S"].update(word=MI), nani))                       # 紙の語だけが違う。b には書く口が無い
    B_("mae_ima_chigau", {L48: [soto48]}, ST, mae="te")          # 前は語なし、今は行 4
    # ---- 格子 48 の側の語（段 4 の語は、段 4 の台本の出力を相手に渡す）
    B_("s48_soto", {L48: [soto48]}, ki_({L48: R47}))
    B_("s48_gyou6", {L48: [zen(u36 / (4 / 3) ** 1.79)]}, ki_({L48: R6}, {P48: "外"}))
    B_("s48_gyou5", {L48: [de_zen(1e-12)]}, ki_({L48: R5}, {P48: "読"}))
    B_("s48_nan", {L48: [nan_u]}, ki_({L48: R1, L5: R1y}, {P48: "出ない", P60: "出ない"}))
    B_("s48_nan_soto", {L48: [nan_u, soto48]}, ki_({L48: R4n, L5: R1y}, {P48: "出ない", P60: "出ない"}))
    B_("s48_log_nai", {L48: [kesu("log")]}, ki_({L48: R1, L5: R1y}, {P48: "出ない", P60: "出ない"}))
    B_("s48_nai_soto", {L48: [kesu("log")], L5: [soto]}, ki_({L48: R1, L5: R47}, {P48: "出ない", P60: "出ない"}))
    B_("s48_commit5", {L48: [dg(commit=HA)]}, ki_({L48: R1, L5: R1y}, {P48: "出ない", P60: "出ない"}))
    B_("s48_sha5", {L48: [atama(sha256=dict(SHA17_5))]}, ki_({L48: R1, L5: R1y}, {P48: "出ない", P60: "出ない"}))
    B_("s48_sigma_ho8", {L48: [ds(8, 1e308)]}, ki_({L48: R10, L5: "?"}, {P48: "出ない", P60: "?"}))
    B_("s48_sigma_ho1000", {L48: [ds(1000, 1e308)]})          # 表 1.3：和は時刻 .25 まで
    for na, okite in (("dan5", hj(4, dan=5)), ("commit", hj(4, commit="0" * 40)), ("nai", lambda r: os.remove(r + "/o4/hajime.json"))):
        B_("oki4_" + na, hon=ki_({**{n: R1 for n in NA[4]}, **{n: R1y for n in NA[5]}}, zp("出ない", "36_48", "48_60")), okite=okite)
    # ---- 2 つ以上の語が混じる紙
    B_("futatsu_4_6", {L5: [soto], H5: [zen(saka(1.79))]}, ki_({L5: R47, H5: R6}, {"h_2_48_60": "外"}))
    B_("futatsu_4_1", {L5: [soto], H5: [nan_u]}, ki_({L5: R47, H5: R1}, {"h_2_48_60": "出ない"}))
    B_("futatsu_6_5", {L5: [zen(saka(1.79))], H5: [de_zen(1e-12)]}, ki_({L5: R6, H5: R5}, {P60: "外", "h_2_48_60": "読"}))
    B_("s48_soto_oki5", {L48: [soto48]}, ki_({L48: R47, **{n: R1 for n in NA[5]}}, zp("出ない", "48_60")), okite=hj(5, commit=HB), kawa=())
    # ---- 段 1〜3 の走りと置き場
    B_("mae1_u", {S024: [zen(2e-9)]}, ST, ki_(None, lp("読", "24_36"), kami=(4, MI)))
    B_("mae2_haya", {S36: [one(5, spd=1e-3)]}, ST, ki_(kami=(4, MI)))
    B_("mae2_sen6", {S36: [one(180, u=3e-10)]}, ST, ki_(None, {P36: "外"}, kami=(6, MI)))
    B_("mae3_haya", {S048: [one(5, spd=1e-3)]}, ST, ki_(kami=(4, MI)))
    B_("mae1_S1_deguchi", {"S1_l_24_1": [kesu("deguchi.json")]}, ST, ki_(kami=(None, None)))
    B_("mae2_S3_log", {"S3_h_36_1": [kesu("log")]}, ST, ki_(kami=(None, None)))
    B_("mae3_S0_nashi", {S048: [kesu("log")]}, ST, ki_({n: R1y for n in l48 + l60}, lp("出ない", "36_48", "48_60")))          # 格子 24 の S0 へ落とさない
    B_("mae2_36_nashi", {S36: [kesu("log")]}, ST, ki_({L48: R1y}, {P36: "出ない", P48: "出ない"}))          # 48→60 は格子 36 を使わない
    B_("mae1_24_nashi", {S24: [kesu("log")]}, ST, ki_({L48: R1y, L5: R1y}, {P36: "出ない", P48: "?", P60: "?"}))
    B_("mae_sha_24", {S24: [theta]}, ki_({L48: R1y, L5: R1y}, iv))
    B_("mae_sha_24_soto", {S24: [theta], L5: [soto]}, ki_({L48: R1y, L5: R47}, iv))
    B_("mae_sha_36", {S36: [theta]}, ki_({L48: R1y, L5: "?"}, {P36: "出ない", P48: "出ない", P60: "?"}))
    B_("mae_sha_36_soto", {S36: [theta], L5: [soto]}, ki_({L48: R1y, L5: R47}, {P36: "出ない", P48: "出ない", P60: "?"}))
    B_("mae_sha_S1", {"S1_l_24_1": [theta]}, ki_(kami=(None, None)))          # 組に使わない走りの版の違い。単位が 1 つ行 1 なので紙の語は出ない
    B_("mae_sha_S3", {"S3_h_36_1": [theta]}, ki_(kami=(None, None)))
    oki_c = lambda i: (lambda r: kaku(f"{r}/o{i}/deguchi.json", dict(commit="0" * 40, hyou=HYOU_SHA)))
    B_("oki_commit1", hon=ki_({n: R1y for n in NA[4] + NA[5]}, zp("出ない", *GS)), okite=oki_c(1))
    B_("oki_commit2", hon=ki_({**{n: R1y for n in NA[4]}, **{n: "?" for n in NA[5]}}, {**zp("出ない", "24_36", "36_48"), **zp("?", "48_60")}), okite=oki_c(2))
    B_("oki_commit3", hon=ST, okite=oki_c(3))
    for i in (1, 2, 3):
        B_(f"oki_hyou{i}", hon=ST, okite=lambda r, i=i: kaku(f"{r}/o{i}/deguchi.json", dict(commit=HAN[i], hyou="0" * 64)))
        B_(f"oki_nai{i}", hon=ST, okite=lambda r, i=i: os.remove(f"{r}/o{i}/deguchi.json"))
    # ---- 渡す表と数の紙、許し
    os.makedirs(oki + "/ire")
    for f, na in ((table, "hyou"), (kotei, "kotei")):
        with open(f, "rb") as h, open(f"{oki}/ire/{na}_chigai", "wb") as g:
            g.write(h.read() + b"\n")
    B_("hyou_chigau", hon=ST, kawa=(1, 2, 3, 4), mae="te", hyou_=oki + "/ire/hyou_chigai")
    B_("kotei_chigau", hon=ST, kawa=(1, 2, 3, 4), mae="te", kotei_=oki + "/ire/kotei_chigai")
    for i, g in zip(DANS, KUMI):
        B_(f"mon_dan{i}", hon=ST, kumi=[x for x in KUMI if x != g])
    B_("mon_zenbu_nai", hon=ST, kumi=[])

    nas = [c["name"] for c in hon_mon]
    if len(set(nas)) != len(nas):
        raise SystemExit("場合の名が重なる：" + "・".join(sorted({n for n in nas if nas.count(n) > 1})))
    print("場合", len(nas), flush=True)

    # ---- 流す
    gyouretsu, kazu = [], {}

    def hikaku(name, mode, ki, ra, rb, ji, mae_ji_):
        (a, wa, na, qa), (b, wb, nb, qb) = ra, rb
        keys = sorted(set(a) | set(b) | set(ki if isinstance(ki, dict) else {}))
        ware = [k for k in keys if a.get(k) != b.get(k)]
        if ki == ST:
            chigai = [] if a["out"] == ST and b["out"] == ST else ["out"]
        elif ki is None:
            chigai = []
        else:
            chigai = [k for k in keys if k in ki and ki[k] != "?" and (a.get(k) != ki[k] or b.get(k) != ki[k])]
        ji_nai = [w for w, t in (("a", na), ("b", nb)) if t and not all(x in t for x in ji)] if ji else []
        if a["out"] not in ("出た", ST) or b["out"] not in ("出た", ST):
            v = "落ちた"
        elif ware:
            v = "割れ（並べる）" if ki is None else "割れ"
        elif ki is None:
            v = "同じ（並べる）"
        elif chigai:
            v = "期待と違う"
        else:
            v = "合"
        san = sankou(qa, qb)
        kazu[v] = kazu.get(v, 0) + 1
        for w, t in (("note に字が無い", ji_nai), ("参考の値の違い", san)):
            if t:
                kazu[w] = kazu.get(w, 0) + 1
        kk = sorted(set(ware) | set(chigai))
        kika = lambda k: ST if ki == ST else "並べる" if ki is None else ki.get(k)
        print(f"{v}  {name} [{mode}]" + ("・note に字が無い(" + "".join(ji_nai) + ")" if ji_nai else "")
              + (f"  見込みの訳：{WAKE[name]}" if ware and name in WAKE else "  見込みに無い" if ware or chigai else "")
              + "".join(f"\n      {k}  期待 {kika(k)} / a {a.get(k)} / b {b.get(k)}" for k in kk[:16]) + (f"\n      ほか {len(kk) - 16} 項" if len(kk) > 16 else "")
              + "".join("\n      参考 " + x for x in san[:4]), flush=True)
        if a["out"] != "出た" or b["out"] != "出た":
            print(f"      a: {a['out']} {wa[:160]}\n      b: {b['out']} {wb[:160]}", flush=True)
        gyouretsu.append(dict(name=name, mode=mode, hantei=v, mae=mae_ji_, kitai=ki, a=a, b=b, a_why=wa, b_why=wb, ware=ware, chigai=chigai, note_nai=ji_nai, sankou=san, wake=WAKE.get(name) if ware else None))
        return v

    moto_ok = True
    for ban, v in enumerate(hon_mon):
        name = v["name"]
        if erabu and not any(name.startswith(x) for x in erabu) and name != "zenbu":
            continue
        root = f"{oki}/ba/{ban:03d}"
        ima[0] = root
        kawatta.clear()
        kawatta.update(v["kawa"])
        for s in DANS:
            os.makedirs(michi(root, s))
        for n, s in DAN.items():
            d = f"{michi(root, s)}/{basho(n)}"
            if n in v["edits"]:
                sp = moto_spec(n)
                for f in v["edits"][n]:
                    f(sp)
                write(d, n, s, sp)
            else:
                os.symlink(f"{michi(base, s)}/{basho(n)}", d)
        okiba(root)
        if v["okite"]:
            v["okite"](root)
        yurusu(v["kumi"])
        if callable(v["mae"]):
            v["mae"](root)
            mj = "手で替えた物"
        elif v["mae"] == "moto":
            mj = mae_moto(root, v)
        else:
            mae_te(root)
            mj = "手"
        kiita()
        ra = ateru_a(root, v, False)
        ka = kiita()
        rb = ateru_b(root, v, False)
        kb = kiita()
        han = hikaku(name, "本", v["hon"], ra, rb, v["ji"], mj)
        if name == "zenbu":
            moto_ok = han == "合" and ka == kb == [f"{HYOU} {g}" for g in KUMI]
            print(f"      門に聞いた組 a {len(ka)} b {len(kb)}" + ("" if moto_ok else "（5 つの組と違うか、もとの入力が合わない）"), flush=True)
        if name == "zenbu_mae_moto" and mj != "段 4 の台本の出力":
            print("      注意：段 4 の台本の出力が作れていない " + mj, flush=True)
        if v["toshi"] is not None:
            hikaku(name, "通し", None if isinstance(v["toshi"], str) else v["toshi"], ateru_a(root, v, True), ateru_b(root, v, True), v["ji"], mj)
            terasu_kara(False)
        shutil.rmtree(root)                      # この道具が作った場合の置き場だけ（結びは辿らない）
        if name == "zenbu" and not moto_ok:
            print("もとの入力で合わない：ここで止める", flush=True)
            break

    with open(oki + "/kekka.json", "w", encoding="utf-8") as h:
        json.dump(gyouretsu, h, ensure_ascii=False, indent=1)
    with open(oki + "/kekka.tsv", "w", encoding="utf-8") as h:
        h.write("場合\t道\t判定\t割れた項\t期待と違う項\tnote に字が無い\t参考の値の違い\t段 4 の前の語\n")
        h.writelines(f"{r['name']}\t{r['mode']}\t{r['hantei']}\t{' '.join(r['ware'])}\t{' '.join(r['chigai'])}\t{''.join(r['note_nai'])}\t{len(r['sankou'])}\t{r['mae']}\n" for r in gyouretsu)
    print("まとめ " + "・".join(f"{k} {n}" for k, n in sorted(kazu.items())), flush=True)
    mikomi_nai = [f"{r['name']}[{r['mode']}]" for r in gyouretsu if (r["ware"] and r["wake"] is None) or set(r["chigai"]) - set(r["ware"]) or r["hantei"] == "落ちた"]
    print("見込みに無い物 " + (" ".join(mikomi_nai) or "無し"), flush=True)
    print(f"行 {len(gyouretsu)} 秒 {time.time() - t0:.0f} 最大 GB {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20:.2f}", flush=True)
    return 0 if moto_ok and "落ちた" not in kazu else 3


if __name__ == "__main__":
    if len(sys.argv) < 4:
        raise SystemExit("使い方：awase_s5.py <kotei980.json> <表 980_LINES.md> <置き場（無いこと。/tmp の外）> [場合の名の頭 ...]")
    sys.exit(main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]))
