"""#980：重い W（12 本）と B（2 本）の突き合わせの作り物の入力の、全部の組に見張りを当て、きれいな組の a・b の割れを数える。
  python -I -B kazoe_wh.py          引数は無い。書くのは、この横の out/（終わりに消す）と kazoe_wh.json だけ。
awase_wh.py（65a6936d）は 1 字も替えず、節の間で止めて、記録を書く関数・読ませる関数・場合の関数を包む。足し方は kazoe_tomo.py の頭。
終わりの値：0 満ちた、1 満たしていない、2 完成させた無傷がきれいにならず始めない、3 自己の照らしの外れ。"""
import sys, os, re, io, json, copy, math, time, inspect, contextlib, collections
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import kazoe_tomo as T

T0 = time.time()
MOTO_HAN = "65a6936dec89f6f1cd6699457b75505b42273c1f"      # 突き合わせの台本と rows.json の版
YOBI = "1ac5b3661cbaa6545c041132f07030537a9f6276"          # 床の走りの版の控え（YV の数の紙に床の紙の欄が無い時だけ）
AW = HERE + "/awase_wh.py"
D = "design/checks/980_wh_awase/"
for f in ("awase_wh.py", "rows.json", "kirei.py"):
    if open(f"{HERE}/{f}", "rb").read() != T.git("show", f"{MOTO_HAN}:{D}{f}"):
        raise SystemExit(f"止まる：{f} が {MOTO_HAN[:8]} の物と違う")

# ==================== 1. 突き合わせの台本を、節の間で切って流す ====================
SRC = open(AW, encoding="utf-8").read()
KIRE = ['\nprint(f"# 2. 無傷の 14 本を作って読む', '\nfor what, f, h, iri in (("無傷", None, {}, ()), (".375 に届かない", kr(300)', '\niriguchi("無傷", "Wh"); iriguchi("無傷", "B")', "\n# ==================== 8. 結果"]
for k in KIRE:
    if SRC.count(k) != 1:
        raise SystemExit(f"止まる：切れ目が 1 つでない：{k.strip()[:40]}")
P = [0] + [SRC.index(k) + 1 for k in KIRE]
if P != sorted(P):
    raise SystemExit("止まる：切れ目の順が違う")
G = {"__name__": "awase_wh", "__file__": AW}


def nagasu(i):
    a, b = P[i], P[i + 1]
    exec(compile("\n"*SRC[:a].count("\n") + SRC[a:b], AW, "exec"), G)


nagasu(0)
Z, A, B, WH, BN, M6, BL, BH, OUT = (G[k] for k in ("Z", "A", "B", "WH", "BN", "M6", "BL", "BH", "OUT"))
EXP, EXPWB, YV, ANSA, ANSB, J0, S0M, ROWS, ZEN = (G[k] for k in ("EXP", "EXPWB", "YV", "ANSA", "ANSB", "J0", "S0M", "ROWS", "ZEN"))
basho, kesu, bunkai, tomaru = (G[k] for k in ("basho", "kesu", "bunkai", "tomaru"))

# ==================== 2. 見張りと、完成させる口 ====================
MH = T.mihari()
BAN = T.ban_of(MH, YV)
NDY = len(G["Y1"])      # 作り物の y1 の長さ
ST = T.st_moto(OUT + "/st32.npz", G["NC"], NDY)
moto = {k: G[k] for k in ("kiroku", "oku", "yomu", "kuzusu", "case")}
UCHI = [False]          # 元の kuzusu の中か（中の yomu は、そのまま通す）
REC = None              # iriguchi の中で読んだ走り


def kiroku2(name, h0, F):
    L = moto["kiroku"](name, h0, F)
    for q in L:
        if "rec" in q:
            T.tasu_rec(MH, q["rec"], True, False, [NDY, NDY])
        if "done" in q:
            T.tasu_owari(q)
            q.setdefault("E_next", [0., 0.])      # 見張りの項 2・3 が求める欄。重い W・B の元の作り手は書かない（G7 の作り手は書く）
    return L


def oku2(root, name, *a, **k):
    d = moto["oku"](root, name, *a, **k)
    ks = [int(f[2:-4]) for f in os.listdir(d) if re.fullmatch(r"s_\d+\.npz", f)]
    n = min(max(ks, default=0), bunkai(name)[3])
    T.st_oku(d, n, ST)
    T.mon(d, n)
    return d


def hajime(d):
    """見張りの main と同じ取り方の、頭の start_sha256。取れなければ None"""
    try:
        with open(d + "/log", "rb") as f:
            return [str(json.loads(f.readline().decode("utf-8"), object_pairs_hook=MH.pairs)["head"]["start_sha256"])]
    except Exception:
        return None


def shirushi(d):
    """入力の中身の印（重なりを数えるため）"""
    if not os.path.isdir(d):
        return "無い"
    h = [T.sha(open(d + "/log", "rb").read()) if os.path.exists(d + "/log") else "log 無し"]
    for f in sorted(x for x in os.listdir(d) if x.startswith("s_")):
        p = f"{d}/{f}"
        h.append(f + (os.readlink(p) if os.path.islink(p) else T.sha(open(p, "rb").read())))
    return T.sha("\n".join(h).encode())


def tsukuru(root, s, name, js, o, a=None, F=1e-8):
    """同じ崩しを、全部の形の記録に当てて root に置き、2 本に読ませる"""
    G["kiroku"], G["oku"], UCHI[0] = kiroku2, oku2, True
    try:
        return moto["kuzusu"](s, name, js, o, a, F, root)
    finally:
        G["kiroku"], G["oku"], UCHI[0] = moto["kiroku"], moto["oku"], False


def miru(q, d, name):
    q.update(ban=MH.miru(d, name, BAN), hajime=hajime(d), h6=MH.hajime(d), sig=shirushi(d))


def kuzusu2(s, name, js, o, a=None, F=1e-8, root=None):
    UCHI[0] = True
    try:
        q = moto["kuzusu"](s, name, js, o, a, F, root)
    finally:
        UCHI[0] = False
    r = basho()
    q2 = tsukuru(r, s, name, js, o, a, F)
    miru(q2, f"{r}/{name}", name)
    kesu(r)
    q["kan"] = q2
    if REC is not None:
        REC[name] = q
    return q


def yomu2(root, name):
    q = moto["yomu"](root, name)
    if UCHI[0]:
        return q
    miru(q, f"{root}/{name}", name)      # log の字を直に置いた形・置き場の無い形：全部が崩し。足す所が無いので、そのまま見る
    q["kan"] = dict(q)
    if REC is not None:
        REC[name] = q
    return q


# ---------- 床の走り（全部の形）
YB = {}


def yuka_ban(kind):
    """床の走りの版：床の紙の欄が、数の紙に在る版。(Ban, 頭の SHA-256 の組)"""
    if kind not in YB:
        for v in (YV, YOBI):
            b = BAN if v == YV else T.ban_of(MH, v)
            if T.hyou_aru(b, "SM" if kind == "S0" else "G7"):
                YB[kind] = (b, {k: b.sha(k) for k in MH.SHA_NAMES}, v)
                break
        else:
            raise SystemExit(f"止まる：床の {kind} の紙の欄を持つ版が無い（{YV[:8]}・{YOBI[:8]}）")
    return YB[kind]


def yuka_oku(root, name, ue=1e-11, f=None, h=None):
    """床の S0・P0 を、全部の歩・状態・門まで書く。S0 の |u| の最大は ue、P0 の kin_U は元の作り物と同じ。f・h：元の作り物と同じ崩し"""
    kind, drop, n = name.split("_")[0], name.split("_")[1], int(name.split("_")[2])
    p0, nc = kind == "P0", 2*n//3
    M = round(n*n/1.8)
    K = round(.375*M)
    c = np.full(nc, .5 + .5j, complex)
    kw = dict(T=1., tau=1/M if p0 else 1.8/n**2, force=False, load=False, center=[.5, .5], notes={}, start_sha256=T.sha(c.tobytes()), sha256=dict(yuka_ban(kind)[1]))
    if p0:
        rL, rH = (1e-3, 1.) if drop == "l" else (1000., 1.)
        kw.update(U=[1.2, .6], rL=rL, rH=rH, r=rH/rL, WL=rL/(rL + rH))
    L = [dict(head=dict(G["atama"](name, kind, drop, "1", M, n, 256 if p0 else 64, Z.G7_SHA if p0 else A.SM_SHA, **kw), **(h or {}))), dict(lines=T.sen(1/M, n), CQ=.01)]
    for k in range(M + 1):
        a = dict(k=k, kin_U=2e-20 if k == K else 1e-20 if k < K else 1.) if p0 else dict(k=k, u_rho=ue if k == K else ue/2 if k < K else 9*ue, e_L=math.inf)
        if k:
            a.update(cells=[0, 0], bad_w=0., stop=dict(curve=1e-16, solve=1e-15, theta=1e-14, map=2e-16), kn={}, E_step=dict(before=.5, after=.5, visc=9e-8))
        T.tasu_rec(MH, a, False, p0, [NDY, NDY])
        L.append(dict(rec=a))
    q = dict(done=True, E_next=[0., 0.])
    T.tasu_owari(q)
    L = f(L + [q]) if f else L + [q]
    d = f"{root}/{name}"
    os.makedirs(d)
    with open(d + "/log", "w") as w:
        w.write("".join(x if isinstance(x, str) else json.dumps(x) + "\n" for x in L))
    np.savez(d + "/s_000.npz", c1=c, y1=np.zeros(NDY), cells=np.zeros(2, int))
    for k in range(1, M + 1):
        os.link(d + "/s_000.npz", f"{d}/s_{k:03d}.npz")
    s = T.st_moto(f"{OUT}/st{nc}.npz", nc, NDY) if not os.path.exists(f"{OUT}/st{nc}.npz") else f"{OUT}/st{nc}.npz"
    T.st_oku(d, M, s)
    T.mon(d, M)
    return d


YUKA = {}


def yuka(s, s0):
    """組の床（全部の形）：dict(ban={名: 外れた項}, a=2 本に渡す物, b=…)"""
    key = (s, s0 if s == "Wh" else 0)
    if key not in YUKA:
        r = basho()
        if s == "Wh":
            d = yuka_oku(r, "S0_h_48_1", s0)
            (a, e1), (b, e2) = tomaru(Z.yomu_s0, d), tomaru(B.load_s0, d)
            o = dict(ban={"S0_h_48_1": MH.miru(d, "S0_h_48_1", yuka_ban("S0")[0])}, a=a, b=b and b[1])
        else:
            na = {x: f"P0_{x}_36_1" for x in "lh"}
            for x in "lh":
                yuka_oku(r, na[x])
            p, e1 = tomaru(lambda: {x: Z.yomu_p0(r, x) for x in "lh"})
            q, e2 = tomaru(lambda: {x: B.load_p0(f"{r}/{na[x]}", x) for x in "lh"})
            o = dict(ban={na[x]: MH.miru(f"{r}/{na[x]}", na[x], yuka_ban("P0")[0]) for x in "lh"}, a=p, b=q)
        T.jiko(f"床（{s}・{s0 if s == 'Wh' else 'P0'}）を 2 本とも読み、見張りがきれいと言う", not e1 and not e2 and not any(o["ban"].values()) and (s == "B" or o["a"][:2] == ("S0_h_48_1", s0) and o["b"] == s0), f"{e1} {e2} {o['ban']}")
        kesu(r)
        YUKA[key] = o
    return YUKA[key]


# ==================== 3. 組を数える ====================
KIROKU = []      # 数えた組
ATARI = {}       # ROWS の番号 -> 数えたか


def hantei(s, Q, sa, sb, pa, pb):
    """2 本の組の読み（awase_wh.py の hon と同じ呼び方。数の差は足さない）。戻り (oa, ob, x, y)"""
    na = WH if s == "Wh" else BN
    r = B.cross({m: copy.deepcopy(Q[m]["b"]) for m in (B.WH if s == "Wh" else B.BN)}, (EXP, EXPWB))
    if s == "Wh":
        oa, ob = Z.hantei_wh({m: Q[m]["a"] for m in na}, sa, ANSA["h"]), B.judge_wh(r, list(ANSB["h"]), sb)
        return oa, ob, G["xa_wh"](oa), G["xb_wh"](ob)
    oa, ob = Z.hantei_b({m: Q[m]["a"] for m in na}, ANSA, pa), B.judge_b(r, {d: list(ANSB[d]) for d in "lh"}, pb, {})
    return oa, ob, G["xa_b"](oa), G["xb_b"](ob)


def atsumeru(s, Q):
    """見張りの main と同じ集め方：Wh は、同じ位置の頭の start_sha256 が違えば、その位置の全部に項 1"""
    ban = {m: set(Q[m]["ban"]) for m in (WH if s == "Wh" else BN)}
    if s == "Wh":
        for p in "123":
            g = {m: Q[m]["hajime"][0] for m in WH if bunkai(m)[2] == p and Q[m]["hajime"]}
            if len(set(g.values())) > 1:
                for m in g:
                    ban[m].add(1)
        for m in MH.kou6({m: Q[m]["h6"] for m in WH}):
            ban[m].add(6)
    return ban


def naigai(s, oa, ob):
    """線の内外が割れた所（どちらも出した物だけでなく、片方だけ出した物も）"""
    o, ab = [], lambda v: None if not v else "外" if "外" in v.values() else "内"
    if s == "Wh":
        for m in Z.FUTO3:
            if oa["hashiri"][m].get("naigai") != ab(ob["runs"][m].get("line11")):
                o.append(f"線 11 の内外 {m}")
        for p in "123":
            for i in (1, 2):
                if oa["tani"][f"{p}:{i}"]["ryoutan"] != ob["units"][f"10t_pos{p}_d{i}d{i + 1}"].get("inout"):
                    o.append(f"線 10t の内外 {p}:{i}")
    else:
        for m in BN:
            if oa["hashiri"][m].get("naigai") != ab(ob["runs"][m].get("line14")):
                o.append(f"線 14 の内外 {m}")
    return o


def rui(s, Q, oa, ob, x, y):
    """内訳：FAIL（どちらかの札・単位が FAIL）、外（どれかの線の外を読んだ）、内（組が 2 本とも線の内）"""
    o = []
    H = oa["hashiri"]
    if any("FAIL" in v for v in [*x.values(), *y.values()]):
        o.append("FAIL")
    soto = any(g.get("naigai") == "外" for g in H.values())
    if s == "Wh":
        soto = soto or any(g["ryoutan"] == "未達" for g in oa["tani"].values()) or any(w.startswith("停止の線を超えた") for g in H.values() for w in g["wake"])
    else:
        soto = soto or any(Q[m]["a"]["sen15"] for m in BN)
    if soto:
        o.append("外")
    if not o and x["組"] == y["組"] == "線の内":
        o.append("内")
    return o


def shiraberu(row, s, kw, s0, men):
    """1 つの組。row：突き合わせの行。kw：無傷から替えた走り"""
    Q = {**ZEN[s], **kw}
    K = {m: q["kan"] for m, q in Q.items()}
    Y = yuka(s, s0)
    ban = atsumeru(s, K)
    soto = {m: sorted(v) for m, v in ban.items() if v}
    soto.update({m: [5, *sorted(v)] for m, v in Y["ban"].items() if v})
    o = dict(kumi=s, men=men, what=row["what"], kirei=not soto, soto=soto, tasenai=[], ochi=False, ware=[], naigai=[], hoka=[], rui=[], go=False, sig=T.sha(json.dumps([s, s0, [[m, K[m]["sig"]] for m in sorted(K)]]).encode()))
    KIROKU.append(o)
    ATARI[len(ROWS) - 1] = True
    if any(q["ochi"] for q in Q.values()) or row.get("ochi"):
        o["ochi"] = True
        return
    if any(q["ochi"] for q in K.values()):
        o["tasenai"].append("足した後だけ、読む台本が落ちた")
        return
    if "x" in row:
        x0, y0 = row["x"], row["y"]
    else:
        x0, y0 = hantei(s, Q, ("S0_h_48_1", s0), s0, None, {})[2:]
    try:
        oa, ob, x, y = hantei(s, K, Y["a"], Y["b"], Y["a"], Y["b"])
    except (Exception, SystemExit) as e:
        o["tasenai"].append(f"足した後だけ、組の読みが落ちた（{type(e).__name__}）")
        return
    o["tasenai"] = [f"{t}:{k}" for t, p, q in (("a", x0, x), ("b", y0, y)) for k in p if p[k] != q[k]] + [f"{t}:{m} の入口" for m in kw for t, i in (("a", "ia"), ("b", "ib")) if Q[m][i] != K[m][i]]
    o["go"] = men == "組" or "x" in row
    o["ware"] = [k for k in x if x[k] != y[k]]
    o["naigai"] = naigai(s, oa, ob)
    o["hoka"] = sorted(row["e"])
    o["rui"] = rui(s, K, oa, ob, x, y)


SIG = inspect.signature(moto["case"])


def case2(*a, **k):
    r = moto["case"](*a, **k)
    v = SIG.bind(*a, **k)
    v.apply_defaults()
    v = v.arguments
    shiraberu(ROWS[-1], v["s"], v["kw"], v["s0"], "組")
    return r


G.update(kuzusu=kuzusu2, yomu=yomu2, case=case2)

# ==================== 4. 始める前の照らし：完成させた無傷はきれい、1 つ壊せばきれいでない ====================
print(f"# 始める前の照らし（{time.time() - T0:.0f} 秒）", flush=True)
NG = False
for s, name in (("Wh", M6), ("Wh", "W_h_48_2"), ("Wh", "W_h_48_3_240"), ("B", BL), ("B", BH)):
    q = kuzusu2(s, name, [J0], "D")
    if not T.jiko(f"完成させた無傷の {name} がきれい", not q["kan"]["ban"], f"項 {sorted(q['kan']['ban'])}"):
        NG = True
if NG:
    print("手がかり（項 1）：", T.ban_no_kizu(MH, BAN, {**EXP, **EXPWB}))
    for s, name in (("Wh", M6), ("B", BH)):
        r = basho()
        tsukuru(r, s, name, [J0], "D")
        print(f"手がかり（項 2・3、{name}）：", T.kizu(MH, f"{r}/{name}", name))
        kesu(r)
    sys.exit(2)
for s in ("Wh", "B"):
    if any(yuka(s, S0M)["ban"].values()):
        print("手がかり（床）：", {k: v[2][:8] for k, v in YB.items()}, T.ban_no_kizu(MH, yuka_ban("S0" if s == "Wh" else "P0")[0], {}))
        sys.exit(2)
r = basho()
for s, name in (("Wh", M6), ("B", BH)):
    tsukuru(r, s, name, [J0], "D")
    d = f"{r}/{name}"
    MH.np.oboeru = False
    v0 = MH.miru(d, name, BAN)
    MH.np.oboeru = True
    T.jiko(f"load の覚えの有る無しで、見張りの答えが同じ（{name}）", v0 == MH.miru(d, name, BAN) == set())
    for t, f, ko in (("s_007 を消す", "s_007.npz", {4}), ("st_009 を消す", "st_009.npz", {4}), ("門の記録を消す", "gate.jsonl", {3})):
        os.rename(f"{d}/{f}", f"{r}/yoke")
        T.jiko(f"{name}：{t}ときれいでない", ko <= MH.miru(d, name, BAN))
        os.rename(f"{r}/yoke", f"{d}/{f}")
    os.rename(f"{d}/s_011.npz", f"{r}/yoke")
    np.savez(f"{d}/s_011.npz", c1=G["NC1"]["c1"], y1=G["Y1"], cells=np.load(f"{r}/yoke")["cells"])
    T.jiko(f"{name}：状態 1 つを NaN にするときれいでない", 4 in MH.miru(d, name, BAN))
    os.remove(f"{d}/s_011.npz")
    os.rename(f"{r}/yoke", f"{d}/s_011.npz")
    T.jiko(f"{name}：戻すときれい", MH.miru(d, name, BAN) == set())
UCHI[0] = True
moto["kuzusu"]("Wh", "W_h_48_1_120", [J0], "D", None, 1e-8, r)
UCHI[0] = False
T.jiko("足す前の無傷は、見張りではきれいでない（足す事が要る）", bool(MH.miru(f"{r}/W_h_48_1_120", "W_h_48_1_120", BAN)))
kesu(r)

# ==================== 5. 残りの節を流す（場合の全部） ====================
nagasu(1)
LAST = []
moto.update({k: G[k] for k in ("s0_", "p0_", "yuka", "iriguchi_") if k in G})


def s0_2(name="S0_h_48_1", f=None, owari=None, **h):
    LAST[:] = [(name, f, h)]
    return moto["s0_"](name, f, owari, **h)


def p0_2(root, drop, f=None, **h):
    LAST[:] = [(f"P0_{drop}_36_1", f, h)]
    return moto["p0_"](root, drop, f, **h)


YUKA_DAKE = []      # 床の走りだけの場合


def yuka2(what, x, y, iri):
    moto["yuka"](what, x, y, iri)
    if not LAST:
        return
    name, f, h = LAST.pop()
    row, r = ROWS[-1], basho()
    d = yuka_oku(r, name, 1e-11, f, h)
    kind = name.split("_")[0]
    ban = MH.miru(d, name, yuka_ban(kind)[0])
    if kind == "S0":
        a, b = tomaru(Z.yomu_s0, d)[0], tomaru(B.load_s0, d)[0]
    else:
        v = tomaru(Z.yomu_p0, r, name.split("_")[1])[0]
        a, b = None if v is None or v[0] is None else v, tomaru(B.load_p0, d, name.split("_")[1])[0]
    kesu(r)
    n = lambda v: v is not None
    ta = [t for t, p, q in (("a", x, a), ("b", y, b)) if n(p) != n(q)]
    YUKA_DAKE.append(dict(what=what, kirei=not ban, soto=sorted(ban), tasenai=ta, hoka=sorted(row["e"]), a=n(a), b=n(b)))
    ATARI[len(ROWS) - 1] = True


G.update(s0_=s0_2, p0_=p0_2, yuka=yuka2)
nagasu(2)
moto["iriguchi"] = G["iriguchi"]


def iriguchi2(what, s, *a, **k):
    global REC
    REC = {}
    try:
        r = moto["iriguchi"](what, s, *a, **k)
        shiraberu(ROWS[-1], s, REC, S0M, "入口")
    finally:
        REC = None
    return r


G["iriguchi"] = iriguchi2
nagasu(3)

# ==================== 6. 照らしと結果 ====================
print(f"\n# 数えた後の照らし（{time.time() - T0:.0f} 秒）", flush=True)
R0 = json.load(open(HERE + "/rows.json", encoding="utf-8"))
R1 = [dict(s=r["s"], what=r["what"], d=sorted(r["d"]), e=sorted(r["e"]), ochi=bool(r.get("ochi"))) for r in ROWS]
R0 = [{k: r[k] for k in ("s", "what", "d", "e", "ochi")} for r in R0]
T.jiko(f"場合の名・割れた欄・落ちが、保存してある rows.json の {len(R0)} 行と同じ（入力も語も替えていない）", R0 == R1, f"{len(R1)} 行、違う行 {[a['what'] for a, b in zip(R0, R1) if a != b][:5]}")


def main_to_kuraberu(s, kae):
    """kae：{走り: 崩れの名}。見張りの main に渡した答えと、この台本の集め方が同じか"""
    r = basho()
    os.makedirs(r + "/hon")
    IJ = {j["n"]: j for j in G["ijou"](s)}
    Q = {}
    for m in WH if s == "Wh" else BN:
        Q[m] = tsukuru(r + "/hon", s, m, [IJ[kae[m]] if m in kae else J0], "D")
        miru(Q[m], f"{r}/hon/{m}", m)
    kind = "S0" if s == "Wh" else "P0"
    yu = ["S0_h_48_1"] if s == "Wh" else ["P0_l_36_1", "P0_h_36_1"]
    y = [x for n in yu for x in ("--yuka", f"{n}={yuka_oku(r + '/yuka', n)}")]
    han = [x for t, b in (("--sha", BAN), ("--yuka-sha", yuka_ban(kind)[0])) for f in T.KAKUSU for x in (t, f"{f}={b.sha(f)}")]
    c, got = T.main_ni_kiku(MH, ["--kumi", s, "--oki", r, "--ban", YV, "--yuka-ban", yuka_ban(kind)[2], "--repo", T.TOP, *y, *han])
    ban = atsumeru(s, Q)
    want = {**{m: ",".join(map(str, sorted(v))) or "きれい" for m, v in ban.items()}, **{n: "きれい" for n in yu}}
    T.jiko(f"見張りの main の答えと同じ（{s}：{kae or '無傷'}）", got == want and c == (4 if any(ban.values()) else 0), f"符号 {c}、違い {[(k, got.get(k), v) for k, v in want.items() if got.get(k) != v]}")
    kesu(r)
    return ban


b = main_to_kuraberu("Wh", {})
b = main_to_kuraberu("Wh", {M6: "使わない歩の状態が無い", "W_h_48_2_120": "始めの曲線の SHA が違う"})
T.jiko("壊した走りと、始めの状態の違う位置だけがきれいでない", {m for m, v in b.items() if v} == {M6, *(m for m in WH if bunkai(m)[2] == "2")}, str(b))
b = main_to_kuraberu("Wh", {"W_h_48_1_120": "y1 が 1e-6 違う"})
T.jiko("y1 の違う位置 1 の 4 本だけが項 6", {m for m, v in b.items() if 6 in v} == {m for m in WH if bunkai(m)[2] == "1"}, str(b))
main_to_kuraberu("B", {})
main_to_kuraberu("B", {BH: "使わない歩の状態が壊れている"})

# 場合の名の字で分けた前の数え方（kirei.py）との食い違い。手がかりだけで、数えには使わない
ns = {"__name__": "kirei_moto", "__file__": HERE + "/kirei.py"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(open(HERE + "/kirei.py", encoding="utf-8").read(), "kirei.py", "exec"), ns)
mae = lambda r: ns["kirei"](r["what"], (ns["SEMAI"],))
print("前の数え方（場合の名の字）ではきれい、見張りではきれいでない：" + T.namae(f"{r['what']} 項 {r['soto']}" for r in KIROKU if mae(r) and not r["kirei"]))
print("前の数え方ではきれいでない、見張りではきれい：" + T.namae(r["what"] for r in KIROKU if not mae(r) and r["kirei"]))

nokori = [r for i, r in enumerate(ROWS) if i not in ATARI]
print(f"\n突き合わせの行 {len(ROWS)}：組 {sum(r['men'] == '組' for r in KIROKU)}、入口（main を端から端まで） {sum(r['men'] == '入口' for r in KIROKU)}、床の走りだけ {len(YUKA_DAKE)}、見張りを当てられない {len(nokori)}")
print("見張りを当てられない行（訳：走りの置き場を作らない照らし。流す版の数の紙の欄、W との差の数、見張りが床に認めない名 S0_l を渡す引数）：" + T.namae((r["what"] for r in nokori), 60))
c = [r for r in YUKA_DAKE if r["kirei"]]
print(f"床の走りだけの場合（語は無い）：きれい {len(c)}（{T.namae(r['what'] for r in c)}）、きれいな物で 2 本の読む・止まるが割れた {sum(r['a'] != r['b'] for r in c)}、足して読む・止まるが替わった：{T.namae(r['what'] for r in YUKA_DAKE if r['tasenai'])}")
print("床の版：" + "、".join(f"{k} は {v[2][:8]}" for k, v in YB.items()))
if G["OCHI"]:
    print("落ちた：" + T.namae(G["OCHI"], 10))
OK = [T.matome(na, [r for r in KIROKU if r["kumi"] == s]) for s, na in (("Wh", "重い W（12 本）"), ("B", "B（2 本）"))]
import resource
print(f"\n{time.time() - T0:.0f} 秒、メモリの最大 {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024:.0f} MB")
sys.exit(T.owari("kazoe_wh", KIROKU, all(OK), dict(yuka=YUKA_DAKE, ataranai=[r["what"] for r in nokori])))
