"""作り物だけの試し。使い方：tameshi.py TREE RUN N。TREE ＝ T の台本の木、RUN ＝ 新しい作業の場所。実の置き場は開けない（許した場所の外の open は止まる）。"""
import sys, os, math, json, io, itertools, time, contextlib
TREE, RUN, N = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), int(sys.argv[3]); os.makedirs(RUN)
import numpy as np, sympy, scipy.sparse, scipy.linalg, importlib.util, fractions, subprocess, traceback
OKP = [TREE, RUN, os.path.realpath(sys.prefix), "/usr/lib", "/usr/local/lib", "/dev/null"]; OPENS = []; POP = []
def hook(ev, a):
    if ev == "open" and isinstance(a[0], (str, bytes)):
        p = os.path.realpath(os.fsdecode(a[0]))
        if not any(p == q or p.startswith(q + os.sep) for q in OKP): raise PermissionError("許した場所の外：" + p)
        OPENS.append((p, a[1]))
    elif ev in ("os.listdir", "os.scandir", "glob.glob"): 
        p = os.path.realpath(os.fsdecode(a[0] if a[0] is not None else "."))
        if not any(p == q or p.startswith(q + os.sep) for q in OKP): raise PermissionError("許した場所の外（一覧）：" + p)
    elif ev == "subprocess.Popen":
        POP.append(list(a[1]))
        if a[1][0] != "git": raise PermissionError("git のほかの命令")
sys.addaudithook(hook)
bad = 0
def ck(n, ok, info=""):
    global bad; bad += not ok; print(("合 " if ok else "外 ") + n + (f"  [{info}]" if info != "" else ""), flush=True)
# 0. 止まる事を先に確かめる
dec = os.path.join(os.path.dirname(RUN), "otori.txt")
try: open(dec); ck("許した場所の外の open が止まる", False)
except PermissionError: ck("許した場所の外の open が止まる", True)
except FileNotFoundError: ck("おとりが無い", False)
for d in (os.path.dirname(RUN), os.path.dirname(os.path.dirname(RUN))):
    try: os.listdir(d); ck("外の一覧が止まる", False)
    except PermissionError: ck("外の一覧が止まる", True)
sp = importlib.util.spec_from_file_location("t1", os.path.join(TREE, "design/checks/930/t1.py")); t1 = importlib.util.module_from_spec(sp); n0 = len(OPENS); sp.loader.exec_module(t1)
ck("t1 の import で読む物は t1.py だけ", {os.path.basename(p) for p, _ in OPENS[n0:]} <= {"t1.py", "t1.cpython-313.pyc"}, sorted({os.path.basename(p) for p, _ in OPENS[n0:]}))
n0 = len(OPENS); T0 = time.time(); t1.parts(N); K = t1.K; t1.parts = lambda n: None   # 本の走りでは 1 度だけ呼ぶ。2 度目は環境の変数の見張りで止まるので、ここでは済みとする
print("部品を読む時に開いた物（木の中）:", sorted({os.path.relpath(p, TREE) for p, _ in OPENS[n0:] if p.startswith(TREE)}))
print("部品を読む時に開いた、木の外の物の数:", len({p for p, _ in OPENS[n0:] if not p.startswith(TREE)}), "venv と標準の中だけ")
# 1. 札と語：表から自分で書き直した物と照らす
from fractions import Fraction as Fr
def mytag(Et, at, Ei, ai, eta):
    et, ei = math.sqrt(Et), math.sqrt(Ei); p = lambda v: max(v, 0.); lo = (p(et - eta) ** 2 / at) / ((ei + eta) ** 2 / ai); den = p(ei - eta) ** 2 / ai; hi = math.inf if den == 0 else ((et + eta) ** 2 / at) / den
    r = [k for k, c in (("濃", lo >= 16), ("中", lo >= 4 and hi < 16), ("並", lo > .25 and hi < 4), ("薄", hi <= .25)) if c]; assert len(r) <= 1; return (r[0] if r else "不"), lo, hi
def myword(t):
    if "不" in t: return 2
    d = {"薄": 0, "並": 1, "中": 2, "濃": 3}; v = [d[x] for x in t]; a, b = v[:3], v[3:]
    if min(v) == 3: return 3
    if max(v) == 0: return 4
    if min(v) == max(v) == 1: return 5
    if min(v) >= 1 and max(v) == 2: return 6
    if min(a) == max(a) and min(b) == max(b) and abs(a[0] - b[0]) >= 2: return 7
    if a == b and max(a) - min(a) >= 2: return 8
    return 9
ck("語：15625 通りが、自分で書いた語の関数と同じ", all(t1.word(list(t))[0] == myword(t) for t in itertools.product("濃中並薄不", repeat=6)))
rng = np.random.default_rng(20261227); dif_ = 0; cnt = {}
for _ in range(200000):
    at, ai, Ei = 10 ** rng.uniform(-3, 0, 3); Q = 10 ** rng.uniform(-2.5, 3); Et = Q * Ei / ai * at; eta = 10 ** rng.uniform(-7, .3) * math.sqrt(Ei)
    E = [Ei, 0., 9., Et * .3, Et * .7]; a = [ai, 0., 9., at * .4, at * .6]; k = t1.tag(E, a, eta); m, lo, hi = mytag(E[3] + E[4], a[3] + a[4], Ei, ai, eta); cnt[k] = cnt.get(k, 0) + 1
    if k != m and min(abs(lo / L - 1) for L in (16, 4, .25)) > 1e-12 and min(abs(hi / L - 1) for L in (16, 4, .25)) > 1e-12: dif_ += 1
ck("札：乱数 20 万組が、自分で書いた札の関数と同じ", dif_ == 0, cnt)
# 2. 記録の読み：同じ行の形の作り物
txt = ""
for h, v in (("d1 = a", 1), ("d2 = b", 2), ("d3 = c", 3), ("床の行：d(x)", 7), ("標本の比べ：d(y)", 8)):
    txt += h + "\n" + "".join(f"  {t}/{n}: {v}.{i}{j}0000e-05\n" for i, t in enumerate(("T/3", "2T/3", "T")) for j, n in enumerate("LHI")) + ("  許し d3/10 に対する比（最大）: 1.0\n" if v > 6 else "")
g0 = t1.git; t1.git = lambda *a: (txt + "bits_equal(48, DEEP): x\n").encode(); r = t1.recorded(); t1.git = g0
ck("記録の読み：L・H の 18 個だけ、床と標本の比べの行は入らない", len(r) == 18 and all(abs(r[j, p, k] - float(f"{k}.{j - 1}{'LH'.index(p)}0000e-05")) < 1e-20 for (j, p, k) in r))
# 3. 領域：表の 2.2・2.3 を升ごとの輪で書き直した物と照らす。面積の割合は P0 の値とも
def label(S, p):
    ci, ti = S.ext_rows[p]; o = {k: "内" for k in ci if k[0] != "const"}
    for nd, l in ti.items(): o[nd] = ("外", l[0][0])
    return o
T = {}; REG = {}
for j in (1, 2, 3):
    W = [t1.space(K.curve_at(N, .075 * j / 3 - m * .075 / 96)) for m in range(9)]; T[j] = W[0]
    for p in "LH":
        Ls = [label(S, p) for S in W]; reg = {}
        for i in range(N):
            for k in range(N):
                tb = [tuple(L.get(((i + a - 2) % N, (k + b - 2) % N), "無") for a in range(6) for b in range(6)) for L in Ls]
                reg[i, k] = "内" if all(v == "内" for v in tb[0]) else ("古" if all(t == tb[0] for t in tb[1:]) else "新")
        REG[p, j] = reg
CT = lambda j: np.array([.5473, .5119]) + np.array([.6, .8]) * .075 * j / 3
def regions(S, p, j):
    x, z, w = S.pts[p]; c = CT(j); dx, dz = x - c[0], z - c[1]; r = np.hypot(dx - np.round(dx), dz - np.round(dz)); cel = [REG[p, j][int(math.floor(u * N)), int(math.floor(v * N))] for u, v in zip(x, z)]
    lab = np.array(cel); 
    if p == "H": lab = np.where(lab == "内", np.where(r < .32, "内 a", np.where(r < .45, "内 b", "外")), lab)
    return np.where(lab == "古", "結び・古い", np.where(lab == "新", "結び・新しい", lab))
same = True; AL = {"L": [], "H": []}
for p in "LH":
    for j in (1, 2, 3):
        S = T[j]; lab = regions(S, p, j); code = t1.codes(S, p, j); nm = np.array([t1.NAME[p].get(c, "?") for c in range(5)])[code]; same &= bool((nm == lab).all()); w = S.pts[p][2]
        t = w[(lab == "結び・古い") | (lab == "結び・新しい")].sum(); i = w[np.char.startswith(lab, "内")].sum(); AL[p].append(float(t / (t + i)))
ck("領域：点ごとに、自分で書いた升の輪と同じ（6 組の全部の点）", same)
PF = os.path.join(TREE, "design/checks/930/t1_p0_out.txt"); P0 = json.loads([l for l in open(PF).read().splitlines() if l.startswith("P0JSON ")][0][7:])
if N == 48: ck("面積の割合 α：自分の領域の和が、P0 の 6 個と同じ", max(abs(AL[p][j] - P0["alpha"][p][j]) for p in "LH" for j in range(3)) < 1e-12, AL)
else: P0 = dict(alpha=AL, split=True, control=True); print("α（格子 24。道具の試し）", AL)
# 4. 表が替わらない余裕：円の縁と、格子の角・格子の線
for j in (1, 2, 3):
    c = CT(j); g = np.arange(N + 1) / N; X, Z = np.meshgrid(g, g, indexing="ij"); v = np.abs(np.hypot(X - c[0], Z - c[1]) - .26).min(); e = min(abs(q * N - round(q * N)) / N for q in (c[0] - .26, c[0] + .26, c[1] - .26, c[1] + .26)); print(f"時刻 {t1.TN[j - 1]}：格子の角と円の縁の一番近い距離 {v:.2e}、円の端と格子の線 {e:.2e}")
print(f"（{time.time() - T0:.0f} 秒）", flush=True)
# 5. 端から端まで：走りごとに違う曲線と、違う節点の空間。場は節点の値の関数で作る（どの空間でも同じ場）
TE = .075; RUNS = (12, 24, 48, 96); Nc = 2 * N // 3; eps = 2e-6
CV = {(M, j): K.curve_at(N, TE * j / 3) + eps * (12 / M) ** 2 * (np.exp(1j * (4 * np.pi * np.arange(Nc) / Nc)) + .7) for M in RUNS for j in (1, 2, 3)}
SPC = {k: t1.space(c) for k, c in CV.items()}
def psi3(kind, p, j, nd):
    c = CT(j) * N; tab = T[j].tab[p]; d = math.hypot(nd[0] - c[0], nd[1] - c[1])
    if kind == "ichiyou": return (nd[0] * .8 - nd[1] * .3) / N if p == "L" else 0.
    if kind == "musubi": return HV[nd] / N if tab[nd] >= 0 else 0.
    if kind == "naka": return HV[nd] / N if (d < .13 * N if p == "L" else .36 * N < d < .40 * N) else 0.
HV = np.random.default_rng(5).standard_normal((N, N))
def state(kind, M, j):
    S = SPC[M, j]; y = np.zeros(S.ndof); h = TE / M; A = 40.
    for p in "LH":
        for nd, i in S.nodes[p].items(): y[S.off[p] + i] = (math.sin(2 * np.pi * nd[0] / N + j) * math.cos(2 * np.pi * nd[1] / N) + (.3 if p == "L" else 0)) / 6 + h ** 2 * 5 * math.cos(2 * np.pi * (nd[0] + nd[1]) / N) + h ** 3 * (1e6 if kind == "musubi" else 1e3) * psi3(kind, p, j, nd)
    n = len(S.nodes["H"]); y[S.off["H"] + n:S.off["H"] + n + 2] = [.6 + h ** 3 * 1e3 * (.5 if kind == "ichiyou" else 0), .8]; return y
def put(tag, kind, edit=None):
    ds = [os.path.join(RUN, tag, "256", f"kk{N}_{M}") for M in RUNS]; sts = {(M, j): dict(c1=CV[M, j], y1=state(kind, M, j)) for M in RUNS for j in (1, 2, 3)}
    dd = {(j, p, i + 1): v for j in (1, 2, 3) for i, (A, B) in enumerate(zip(RUNS[:-1], RUNS[1:])) for p, v in K.vel_diff(SPC[A, j], sts[A, j]["y1"], SPC[B, j], sts[B, j]["y1"], SPC[96, j]).items()}
    if edit: edit(sts, dd)
    for M, d in zip(RUNS, ds):
        os.makedirs(d)
        for n in ("log", "gate.jsonl", "st_%03d.npz" % (M // 3), "s_%03d.npz" % (M // 3 + 1), "s_000.npz"):
            with open(os.path.join(d, n), "w") as f: f.write("otori")
        for j in (1, 2, 3):
            if sts[M, j] is not None: np.savez(os.path.join(d, "s_%03d.npz" % (M * j // 3)), **sts[M, j])
    return ds, sts, {k: float("%.6e" % v) for k, v in dd.items()}
def go(tag, ds, rec):
    mark, out = os.path.join(RUN, tag, "opened.json"), os.path.join(RUN, tag, "out.txt"); n0 = len(OPENS); b = io.StringIO()
    with contextlib.redirect_stdout(b), contextlib.redirect_stderr(b):
        if N == 48: t1.MARK = mark; t1.recorded = lambda: dict(rec); rc = t1.open_once("bd63874717630cf9852b3936fb748941e705dce0", PF, out, ds)
        else: rc = t1.read_run(ds, rec, P0, mark, ["作り物"], out)[0]
    got = [os.path.relpath(p, os.path.join(RUN, tag)) for p, m in OPENS[n0:] if p.startswith(os.path.join(RUN, tag))]
    return rc, (open(out).read() if os.path.exists(out) else None), got, b.getvalue(), os.path.exists(mark)
WANT = sorted(f"256/kk{N}_{M}/s_{M * j // 3:03d}.npz" for M in RUNS for j in (1, 2, 3))
def flip():
    """12 歩・T/3 の曲線だけを、一番近い格子の角をまたぐだけずらす（門 2 の「違う升」が 0 でなく .01 以下の道）。"""
    c = CT(1); g = np.arange(N + 1) / N; X, Z = np.meshgrid(g, g, indexing="ij"); s = np.hypot(X - c[0], Z - c[1]) - .26; i = np.unravel_index(np.abs(s).argmin(), s.shape); n = complex(X[i] - c[0], Z[i] - c[1]); CV[12, 1] = K.curve_at(N, TE / 3) + 1.5 * s[i] * n / abs(n); SPC[12, 1] = t1.space(CV[12, 1])
KEEP = CV[12, 1], SPC[12, 1]
def excl(p, j):
    A = label(T[j], p); d = np.zeros((N, N), bool)
    for M in RUNS:
        B = label(SPC[M, j], p); m = {nd for nd in set(A) | set(B) if A.get(nd) != B.get(nd)}
        for i in range(N):
            for k in range(N): d[i, k] |= any(((i + a - 2) % N, (k + b - 2) % N) in m for a in range(6) for b in range(6)) if m else False
    return d
for kind, w in (("ichiyou", 5), ("musubi", 3), ("naka", 4), ("kado", 5)):
    if kind == "kado": flip()
    ds, sts, rec = put(kind, "ichiyou" if kind == "kado" else kind); rc, txt, got, so, mk = go(kind, ds, rec); rd = sorted(g for g in got if g.startswith("256"))
    ck(f"{kind}：開いた物は 12 個だけ（おとりの log・gate・st_・ほかの歩を開かない）", rd == WANT and set(got) - set(rd) <= {"out.txt", "opened.json"}, len(rd))
    R = [json.loads(l[2:]) for l in (txt or "").splitlines() if l.startswith("行 ")]; ck(f"{kind}：12 行", len(R) == 12)
    if len(R) != 12: print(so[-1500:]); continue
    wd = [l for l in txt.splitlines() if l.startswith(("語", "札", "添え", "対照"))]; print("   " + " / ".join(wd)); ck(f"{kind}：作った場から見込む語（順 {w}）が出る", t1.WORDS[w] in wd[1], "")
    ok = True; mt = []; NX = []
    for r in R:                                     # 状態から、自分の領域と式で作り直す
        p = "L" if r["相"] == "軽い相" else "H"; j = t1.TN.index(r["時刻"]) + 1; S = SPC[96, j]; x, z, wt = S.pts[p]; U = {M: K.vel_at(SPC[M, j], p, sts[M, j]["y1"], x, z)[:2] for M in RUNS}
        i = 0 if r["ρ"] == "ρ_a" else 1; q = 0.
        for cc in (0, 1): D = [U[a][cc] - U[b][cc] for a, b in zip(RUNS[:-1], RUNS[1:])]; q = q + (D[i] - 4 * D[i + 1]) ** 2
        lab = regions(S, p, j); a = {n: float(wt[lab == n].sum()) for n in r["a"]}; E = {n: float((wt * q)[lab == n].sum()) for n in r["E"]}
        big = max(E.values()); ok &= all(abs(a[n] - r["a"][n]) < 1e-12 for n in a) and all(abs(E[n] - r["E"][n]) < 1e-9 * big for n in E) and abs(r["η"] - 1e-4 * rec[j, p, 3]) < 1e-18
        f = lambda d, s: sum(v for n, v in d.items() if n.startswith(s)); k, lo, hi = mytag(f(E, "結び"), f(a, "結び"), f(E, "内"), f(a, "内"), 1e-4 * rec[j, p, 3]); dx = excl(p, j)[np.floor(x * N).astype(int), np.floor(z * N).astype(int)]; ok &= bool(dx.any()) == ("除いた札" in r)
        if dx.any():
            aa, EE = ({n: float(v[(lab == n) & ~dx].sum()) for n in r["a"]} for v in (wt, wt * q)); k9 = mytag(f(EE, "結び"), f(aa, "結び"), f(EE, "内"), f(aa, "内"), 1e-4 * rec[j, p, 3])[0]; ok &= k9 == r["除いた札"]; NX.append((p, j, k, k9)); k = k if k9 == k else "不"
        ok &= k == r["札"]; mt.append((p, r["ρ"], j, k))
        ok &= abs(lo / r["Q_下"] - 1) < 1e-8 if r["Q_下"] else lo < 1e-300
    ck(f"{kind}：12 行の a・E・η・Q_下・札が、自分の作り直しと同じ", ok, "違う升を除いた行：" + str(NX) if NX else "")
    for p, ph in (("L", "語（軽い相）"), ("H", "語（重い相、対照）")):
        t = [k for q in ("ρ_a", "ρ_b") for j in (1, 2, 3) for (a, b, c, k) in mt if (a, b, c) == (p, q, j)]; ck(f"{kind}：{ph} が、自分の語と同じ", f"{ph}：{t1.WORDS[myword(t)]}" in txt)
    if N == 48 and kind == "ichiyou": rc, _, got, so, _ = go(kind, ds, rec); ck("2 度目は、状態を 1 つも開かずに止まる", rc == 3 and not [g for g in got if g.startswith("256")], so.strip()[:60])
# 6. 落ちる形
CV[12, 1], SPC[12, 1] = KEEP
def e_nan(s, d): s[24, 2]["y1"][5] = np.nan
def e_len(s, d): s[48, 1]["y1"] = s[48, 1]["y1"][:-1]
def e_key(s, d): s[12, 1] = dict(c1=s[12, 1]["c1"])
def e_miss(s, d): s[96, 3] = None
def e_d(s, d): d[2, "L", 2] *= 1 + 3e-6
def e_dh(s, d): d[2, "H", 2] *= 1 + 3e-6
def e_cur(s, d):
    c = t1.K.curve_at(N, TE / 3 + .004); o = SPC[12, 1]; SPC[12, 1] = t1.space(c); s[12, 1] = dict(c1=c, y1=state("ichiyou", 12, 1)); SPC[12, 1] = o
for tag, ed, w in (("nan", e_nan, "門 0"), ("naga", e_len, "門 0"), ("kagi", e_key, "門 0"), ("nai", e_miss, "門 0"), ("d_L", e_d, "門 3"), ("d_H", e_dh, "対照は読まない（門 3"), ("kyokusen", e_cur, "読まない（門 2")):
    ds, sts, rec = put(tag, "ichiyou", ed); rc, txt, got, so, mk = go(tag, ds, rec); rows = (txt or "").count("\n行 "); ck(f"落ちる形 {tag} → {w}", w in (txt or so) and rows == (6 if tag == "d_H" else 0) and (tag != "nai" or (not mk and not [g for g in got if g.startswith("256")])), [l for l in (txt or so).splitlines() if "語（" in l or "読まない" in l])
ds, sts, rec = put("koware", "ichiyou"); open(os.path.join(ds[1], "s_%03d.npz" % 8), "wb").write(b"kowareta"); rc, txt, got, so, mk = go("koware", ds, rec); ck("壊れたファイル → 走りが落ちた、の語と出力が残る", txt is not None and "読まない（走りが落ちた）" in txt and mk and "\n行 " not in txt)
if N == 48:
    for nm, ds2 in (("64 点の名", [d.replace("/256/", "/_64/") for d in ds]), ("DEEP の名", ds[:2] + [ds[2] + "f"] + ds[3:]), ("格子 60 の名", [d.replace("kk48", "kk60") for d in ds]), ("順の入れ替え", ds[::-1])):
        n9 = len(OPENS); rc, _, got, so, mk = go("nai", ds2, rec); ck(f"{nm} は、開かずに止まる", rc == 3 and not mk and not [g for g, _ in OPENS[n9:] if "kk" in os.path.relpath(g, RUN)], so.strip()[:50])
    t1.MARK = os.path.join(RUN, "x"); b = io.StringIO()
    with contextlib.redirect_stdout(b): rc = t1.open_once("0" * 40, PF, os.path.join(RUN, "y"), ds)
    ck("commit の版が違えば開かない", rc == 3)
print("走った git の命令の種類:", sorted({" ".join(c[3:5]) for c in POP}))
print("結び：外れ", bad, f"（{time.time() - T0:.0f} 秒）")
