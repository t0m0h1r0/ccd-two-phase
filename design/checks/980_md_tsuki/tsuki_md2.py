"""#980 M4 の d：直った読みの台本 a（49864e32）と b（f9f12905）の突き合わせ（2 回目）。期待の語と札は P 統括 8172514032 に合わせた。作った入力と偽の門だけ。本物の記録は読まない。台本は 1 字も替えない（git show の写し）。
環境変数：TSUKI_KI（写しと偽の門の木）、TSUKI_KOTEI（36db5408 の kotei980.json）、TSUKI_HYOU（5085c57b の表）、TSUKI_OKI（空の置き場）、TSUKI_OUT（結果の json）
720 歩、head・rec の欄は run980.py（36db5408）の字から。場合ごとに (札の期待, 組の語の期待, 表の引いた所) を、流す前にここに書く。"""
import os
os.environ["PATH"] = "/nai"
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
import sys, json, math, random, hashlib, importlib.util, copy, traceback, numpy as np
KI, KOTEI, HYOU, OKI, OUT = (os.path.abspath(os.environ["TSUKI_" + k]) for k in ("KI", "KOTEI", "HYOU", "OKI", "OUT"))
os.makedirs(OKI)
sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
def load(p, n):
    s = importlib.util.spec_from_file_location(n, p); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
YA = load(KI + "/design/checks/980_md_yomi_a/yomi_md_a.py", "ya"); YB = load(KI + "/design/checks/980_md_yomi_b/yomi_md_b.py", "yb")
CALLS = KI + "/tools/ops/calls.txt"
open(CALLS, "w").close(); YA.gate(); YB.mon()("x", "y")
assert open(CALLS).read().split("\n")[:2] == ["NISE 5085c57baeff86bb292e09b184e67c7971ea7cf8 980-M4d-256", "NISE x y"], "偽の門でない"
NA, NB = "MD_l_36_1", "MD_h_36_1"; M, G, TAU = 720, .1, 1 / 720; NAN, INF = float("nan"), float("inf")
HS, KS = sha(HYOU), sha(KOTEI); KZ = json.load(open(KOTEI))
C1 = .5 + .5j + .26 * (1 + .03 * np.cos(2 * np.arange(24) * 2 * math.pi / 24)) * np.exp(2j * math.pi * np.arange(24) / 24)
C1SHA = hashlib.sha256(C1.tobytes()).hexdigest(); AREA = YB.menseki(C1); L_0 = 2 * math.sqrt(math.pi * AREA) + .006

# ---- 状態のファイル（場合で共有。cells が動く組は別）
def joutai(hon, cells):
    for n in (NA, NB):
        os.makedirs(f"{hon}/{n}")
        for k in range(M + 1):
            np.savez(f"{hon}/{n}/s_{k:03d}.npz", c1=C1, y1=np.zeros(3), cells=np.array(cells(k)))
            if k: np.savez(f"{hon}/{n}/st_{k:03d}.npz", cm=C1, ym=np.zeros(3))
HON, HON2 = OKI + "/hon", OKI + "/hon2"
joutai(HON, lambda k: [0, 0]); joutai(HON2, lambda k: [3, -1] if k >= 300 else [0, 0])

# ---- 作る
def taira(n=NA):
    """乱れの無い入力：d・s は 0（丸めだけ）"""
    c = [math.cos(2 * math.pi * 2.5 * (i + .5) / M + .3) for i in range(M)]; sei = sum(max(q, 0) for q in c); e, p = (.03, .0617) if n == NA else (.009, .0166); z = lambda: [0.] * M
    v = e + G * .006 + p
    return dict(E0=e, P=[p * q / sei for q in c], phi=[.21 * v / M] * M, amari=z(), seam=z(), ws=z(), we=z(), drop=z(), dA=z(), n_pts=400000, L0=[L_0] * M, L1=[L_0] * M)
def futsuu(n=NA, tane=1, seam=1e-9, L=1e-5):
    """乱れた入力：曲線の長さ・継ぎ目・残りが歩ごとに動く"""
    r = random.Random(tane * 10 + (n == NB)); s = taira(n)
    for i in range(M):
        s["L1"][i] = s["L0"][i] + L * r.uniform(-1, 1)
        if i + 1 < M: s["L0"][i + 1] = s["L1"][i] + 1e-9 * r.uniform(-1, 1)
        s["seam"][i] = seam * r.uniform(-1, 1); s["ws"][i] = 1e-13 * r.uniform(-1, 1); s["we"][i] = 1e-13 * r.uniform(-1, 1); s["dA"][i] = 1e-15 * r.uniform(-1, 1); s["drop"][i] = 1e-16 * r.random(); s["phi"][i] *= r.uniform(.5, 1.5)
    return s
def gyou(n, s, cells=lambda k: [0, 0]):
    l = n.split("_")[1] == "l"
    head = dict(name=n, kind="MD", drop="l" if l else "h", pos="1", kazu=None, hyou=HS, notes={}, ten=256, kn=True, U=[0., 0.], N=36, Nc=24, M=M, r=1000. if l else .001, rL=.001 if l else 1., rH=1. if l else .001, muL=.01, muH=.01, theta=.08, NTH=6144, WT="mass", WL=.5, SGM=G, R=.26, center=[.5, .5], start_sha256=C1SHA, T=1., tau=TAU, force=True, load=False, CQ=.01, DEEP=1, sha256={"kotei980.json": KS})
    R = lambda k, E, **o: dict(k=k, **o, E=E, area=AREA, mass_L=AREA, e_L=NAN if k == 0 else .1, u_rho=.02, umax_L=.1, umax_H=.1, kin_U=E, surf_U=0.)
    E = s["E0"]; o = [dict(head=head), dict(lines=dict(curve=1e-12, solve=1e-12, theta=1e-12, map=1e-12), CQ=.01), dict(rec=R(0, E))]
    for i in range(M):
        ds = G * (s["L1"][i] - s["L0"][i]); em = E - 2 * s["ws"][i] - s["we"][i] - s["drop"][i] + G * .7 * s["dA"][i] + s["amari"][i] - ds + s["P"][i] - s["phi"][i]; nx = em + s["seam"][i]
        o.append(dict(rec=dict(R(i + 1, nx, cells=cells(i + 1), stop=dict(theta=1e-13, map=1e-13, solve=1e-13, curve=1e-13)), dsurf=ds, work=s["P"][i], E_step=dict(before=E, after=em, visc=s["phi"][i]),
            kn=dict(work_s=s["ws"][i], work_e=s["we"][i], drop=s["drop"][i], mu=.7, dA=s["dA"][i], dual_s=1e-16, dual_e=1e-16, L0=s["L0"][i], L1=s["L1"][i], sg=G, n_pts=s["n_pts"], n_curve=3072), step_secs=20.))); E = nx
    return o + [dict(done=True, secs=1., cpu=1., peak_GB=2., E_next=[E, 0.])]
def kaku(d, q, gate=None, dg=None):
    open(d + "/log", "w").writelines((x if isinstance(x, str) else json.dumps(x)) + "\n" for x in q)
    open(d + "/gate.jsonl", "w").writelines(json.dumps(dict(k=k)) + "\n" for k in (gate or [1, *range(10, M + 1, 10)]))
    o = dict(name=d.split("/")[-1], steps=M, log_sha256=sha(d + "/log"), gate_sha256=sha(d + "/gate.jsonl")); o.update(dg or {}); json.dump({k: v for k, v in o.items() if v is not None}, open(d + "/deguchi.json", "w"))

# ---- 量（場合の大きさを決めるだけ）
Vk = lambda s, k: s["E0"] + G * (s["L0"][0] - 2 * math.sqrt(math.pi * AREA)) + sum(max(p, 0) for p in s["P"][:k])
def Es(s):
    E = [s["E0"]]
    for i in range(M): E.append(E[-1] - 2 * s["ws"][i] - s["we"][i] + s["amari"][i] - G * (s["L1"][i] - s["L0"][i]) + s["P"][i] - s["phi"][i] + s["seam"][i])
    return E
def Kn(s, i): E = Es(s); return (2 * E[i] + s["P"][i] - s["phi"][i] + 2 * G * L_0 + abs(s["P"][i]) + s["phi"][i]) * (s["n_pts"] + 6144) * 2. ** -53
def S(n, *f):
    s = taira(n)
    for g in f: g(s)
    return s
def oku(k, i, v):
    def g(s): s[k][i] = v(s) if callable(v) else v
    return g

# ---- 場合
BA = []      # (名, 走り, 作る, 期待の札, 期待の語（相手は線の内）, 表の所, 壊れた入力か, 線の外の期待)
def ba(na, tsukuru, fuda, go, moto, kowa, soto=None, n=NA): BA.append((na, n, tsukuru, fuda, go, moto, kowa, soto))
rows = lambda f, s=None, n=NA: (lambda: dict(q=f(gyou(n, s() if s else futsuu(n)))))
spec = lambda n, *f: (lambda: dict(q=gyou(n, S(n, *f))))
F2, F5, IV, NR, SET, IN, R3, R4 = "FAIL2", "FAIL5", "INVALID", "NOT RUN", "SETTEI", "UCHI", "ROW3", "ROW4"; MI, HU = "未達", "判定不能"
G7 = "決め 8170934305"
# 1. そろった記録：線の内外、行 3〜5
for n in (NA, NB):
    ba(f"普通 {n}", rows(lambda q: q, n=n), IN, None, "3.1 行 6・7", 0, "", n)
    for t in range(2, 7): ba(f"乱れ {t} {n}", (lambda n=n, t=t: dict(q=gyou(n, futsuu(n, t, 10. ** -(10 - t), 10. ** -(8 - t))))), None, "?", "a と b の比べだけ", 0, None, n)
    for sg, w in ((-1, "すぐ内"), (1, "すぐ外")):
        c = 1 + sg * 1e-6; k = 1 + sg * 1e-3; f = lambda x: (F5, MI, "3.1 行 5・2.2", 0, x) if sg > 0 else (IN, None, "3.1 行 6・7・2.2", 0, "")
        ba(f"線 1 {w} {n}", spec(n, oku("phi", 9, 0.), oku("seam", 9, lambda s, k=k: k * Kn(s, 9))), *f("1"), n)
        ba(f"線 1a {w} {n}", spec(n, oku("amari", 9, lambda s, k=k: k * Kn(s, 9))), *f("1a"), n)
        ba(f"線 2・4 {w} {n}", spec(n, oku("seam", 9, lambda s, c=c: c * Vk(s, 10) / 1000), oku("phi", 9, lambda s: 1.1 * s["seam"][9])), *f("2 4"), n)
        ba(f"線 3 {w} {n}", spec(n, oku("seam", 9, lambda s, c=c: -c * Vk(s, 10) / 100)), *f("3"), n)
        ba(f"線 4 {w} {n}", spec(n, oku("seam", 8, lambda s: -2 * Vk(s, 10) / 1000), oku("seam", 9, lambda s, c=c: c * Vk(s, 10) / 1000), oku("phi", 9, lambda s: 1.1 * s["seam"][9])), *f("4"), n)
def fu(c):
    def g(s): w = sum(max(-p, 0) for p in s["P"]); s["P"] = [p if p > 0 else p * c * Vk(s, M) / 10 / w for p in s["P"]]
    return g
def haba(c):
    """P が 1 歩ごとに正と負。E の幅だけを V/10 の c 倍に"""
    def g(s):
        v = s["E0"] + G * .006 + .02; s["phi"] = [.12 * v / M] * M
        def w(x): s["P"] = [-x if i % 2 else .02 / 360 for i in range(M)]; E = Es(s); return (max(E) - min(E)) / (v / 10) - c
        lo, hi = .3 * .02 / 360, .02 / 360           # x が大きい程、下がりが大きい
        a = [w(lo + (hi - lo) * j / 40) for j in range(41)]; j = next(j for j in range(40) if a[j] * a[j + 1] <= 0); lo, hi = lo + (hi - lo) * j / 40, lo + (hi - lo) * (j + 1) / 40; t = w(lo) > 0
        for _ in range(60):
            m = (lo + hi) / 2
            if (w(m) > 0) == t: lo = m
            else: hi = m
        w(lo if c > 1 and t or c < 1 and not t else hi)
    return g
def sumk(c):
    def g(s): x = (c * Vk(s, M) / 1e4 - math.fsum(Kn(s, 0) if 0 else (2 * e) * 0 for e in [0]) - maruwa(s)) / M; s["we"] = [x] * M
    return g
def maruwa(s):
    E = Es(s); return math.fsum((E[i] + E[i] + s["P"][i] - s["phi"][i] + 2 * G * L_0 + abs(s["P"][i]) + s["phi"][i]) for i in range(M)) * (s["n_pts"] + 6144) * 2. ** -53
SOTO1 = lambda s: (oku("phi", 9, 0.)(s), oku("seam", 9, 1e-9)(s))
for c, w in ((1 - 1e-6, "すぐ下"), (1 + 1e-6, "すぐ上")):
    e = (R3, HU, "3.1 行 3", 0, "") if c < 1 else (IN, None, "3.1 行 6・7", 0, "")
    ba("負の仕事の和 V/10 " + w, spec(NA, fu(c)), *e); ba("負の仕事の和 V/10 " + w + "（中が重い）", spec(NB, fu(c)), *e, NB)
    ba("散逸の和 V/10 " + w, spec(NA, lambda s, c=c: s.update(phi=[c * Vk(s, M) / 10 / M] * M)), *e); ba("E の幅 V/10 " + w, spec(NA, haba(c)), *e)
ba("ΣK_n V/10000 の内（1e-4 下）", spec(NA, sumk(1 - 1e-4)), IN, None, "3.1 行 6・7", 0, ""); ba("ΣK_n V/10000 の外（1e-4 上）", spec(NA, sumk(1 + 1e-4)), R4, HU, "3.1 行 4", 0, "")
ba("行 3 と線 1 の外：行 3 が先", spec(NA, fu(.9), SOTO1), R3, HU, "3.1 行 3 → 5 の順", 0, "1"); ba("行 4 と線 4 の外：行 4 が先", spec(NA, sumk(1.5), oku("seam", 9, lambda s: 2 * Vk(s, 10) / 1000)), R4, HU, "3.1 行 4 → 5 の順", 0, None)
def ato(s): x = 2 * Vk(s, 10) / 1000; s["seam"][8], s["seam"][9], s["phi"][9] = -x * 1.01, x, 1.1 * x; s["P"] = [p if i < 360 else 3 * p for i, p in enumerate(s["P"])]
ba("終わりの V なら線 4 の内、V_k で外", spec(NA, ato), F5, MI, "2.2 の V_k", 0, "4")
ba("P を落とした記録（work = 0）", rows(lambda q: [x if "rec" not in x or x["rec"]["k"] == 0 else dict(rec=dict(x["rec"], work=0.)) for x in q]), R3, HU, "3.1 行 3", 0, None)
ba("P の符号を逆", rows(lambda q: [x if "rec" not in x or x["rec"]["k"] == 0 else dict(rec=dict(x["rec"], work=-x["rec"]["work"])) for x in q]), F5, MI, "3.1 行 5", 0, None)
ba("cells が動く（記録と状態は同じ）", lambda: dict(q=gyou(NA, futsuu(), lambda k: [3, -1] if k >= 300 else [0, 0]), hon=HON2), IN, None, "G7 の足す字 1", 0, "")
ba("paused・resumed を挟んで done", rows(lambda q: q[:100] + [dict(paused=97, secs=1., E_next=[1., 0.]), dict(resumed=97)] + q[100:]), IN, None, "run980.py の続き", 0, "")
def R(q, k): return q[2 + k]["rec"]
def rk(k, f): return lambda q: (f(R(q, k)), q)[1]
def hd(**o): return lambda q: (q[0]["head"].update(o), q)[1]
def pop(k): return lambda q: (q[0]["head"].pop(k), q)[1]
def ryou(*f):
    def g(q):
        for h in f: q = h(q)
        return q
    return g
shinu = lambda q: q[:3 + 40] + [dict(died=41, why="RuntimeError: stop line not reached")]
kire = lambda q: q[:3 + 40]
E30 = "3.1 の前書き（行 2）"
# 2. 頭の ten・hyou
W1 = "3.1 行 1（ten・hyou）"
for na, f in (("ten = 64", hd(ten=64)), ("ten = 64・NTH = 1536（64 点の走りの頭）", hd(ten=64, NTH=1536)), ("hyou が違う", hd(hyou="0" * 64)), ("hyou と muL が違う", hd(hyou="0" * 64, muL=1e-4)), ("ten が無い", pop("ten")), ("hyou が無い", pop("hyou")), ("ten が字", hd(ten="256")), ("ten 違い ＋ died", ryou(hd(ten=64), shinu)), ("hyou 違い ＋ work が NaN", ryou(hd(hyou="x"), rk(7, lambda r: r.update(work=NAN)))), ("ten 違い ＋ 切れ", ryou(hd(ten=64), kire))):
    ba(na, rows(f), IV, HU, W1, 1)
ba("ten = 256.0（小数の形）", rows(hd(ten=256.)), IN, None, W1 + "（値は同じ）", 1)
# 3. 頭のほかの設定
W2 = "決め 8172514032 の 1"
for k, v in dict(muL=1e-4, muH=.001, SGM=.2, N=24, M=320, NTH=1536, rL=1., R=.3, T=2., tau=1 / 320, force=False, kn=False, name="MD_l_24_1", sha256={"kotei980.json": "0" * 64}, kind="MA", drop="h", pos="2", kazu=dict(file="x"), Nc=16, center=[.51, .5], U=[1., 0.], load=True).items(): ba(f"頭の {k} が違う", rows(hd(**{k: v})), SET, None, W2, 0)
for k in ("NTH", "center", "load", "muL"): ba(f"頭の {k} が違う ＋ 線 1 の外", rows(hd(**{k: dict(NTH=1536, center=[.51, .5], load=True, muL=1e-4)[k]}), lambda: S(NA, SOTO1)), SET, None, W2, 0)
ba("頭の muL が違う ＋ died", rows(ryou(hd(muL=1e-4), shinu)), F2, None, W2, 1); ba("頭の muL が違う ＋ work が NaN", rows(ryou(hd(muL=1e-4), rk(7, lambda r: r.update(work=NAN)))), F2, None, W2, 1); ba("頭の NTH が違う ＋ died", rows(ryou(hd(NTH=1536), shinu)), F2, None, W2, 1)
ba("頭の muL が違う ＋ 切れ", rows(ryou(hd(muL=1e-4), kire)), None, None, W2, 1); ba("頭の muL が違う ＋ 歩の欠け", rows(ryou(hd(muL=1e-4), lambda q: q[:50] + q[51:])), None, None, W2, 1)
for k in ("muL", "force", "name", "sha256", "NTH", "kind", "center", "load", "kazu", "start_sha256"): ba(f"頭の {k} が無い", rows(pop(k)), IV, HU, "決め 8172514032 の 2", 1)
ba("kn.sg が 1 歩だけ違う", rows(rk(5, lambda r: r["kn"].update(sg=.2))), IV, HU, G7 + "（done の食い違い）", 1)
# 4. died・有限でない数
ba("died", rows(shinu), F2, MI, "3.1 行 2", 1); ba("died（中が重い）", rows(shinu, n=NB), F2, MI, "3.1 行 2", 1, None, NB)
ba("died ＋ 線 1 の外の記録", rows(shinu, lambda: S(NA, SOTO1)), F2, MI, E30, 1)
for na, f in (("壊れた行", lambda q: q[:10] + ["{kowareta"] + q[10:]), ("歩の欠け", lambda q: q[:10] + q[11:]), ("欄の欠け", rk(7, lambda r: r["kn"].pop("mu"))), ("頭の muL が無い", pop("muL")), ("同じ歩が 2 度", lambda q: q[:10] + [q[9]] + q[10:]), ("dsurf の食い違い", rk(7, lambda r: r.update(dsurf=r["dsurf"] + 1e-6)))): ba("died ＋ " + na, rows(ryou(shinu, f)), F2, MI, E30, 1)
ba("died の行が途中で切れる", rows(lambda q: q[:43] + ['{"died": 41, "why": "Runt']), F2, MI, E30, 1); ba("died の行の前が壊れる", rows(lambda q: q[:43] + ['xx"died": 41, "why": "x"}']), F2, MI, E30, 1)
for p in YA.SEN:

    def f(r, p=p): (r[p[0]] if len(p) == 2 else r).__setitem__(p[-1], NAN)
    ba(f"線の欄 {'.'.join(p)} が NaN", rows(rk(7, f)), F2, MI, E30, 1)
ba("線の欄 kn.L1 が inf", rows(rk(720, lambda r: r["kn"].update(L1=INF))), F2, MI, E30, 1); ba("記録 0 の area が NaN", rows(rk(0, lambda r: r.update(area=NAN))), F2, MI, E30, 1); ba("E_next[0] が NaN", rows(lambda q: q[:-1] + [dict(done=True, E_next=[NAN, 0.])]), F2, MI, E30, 1)
nan = rk(7, lambda r: r.update(work=NAN))
for na, f in (("切れ", kire), ("歩の欠け", lambda q: q[:50] + q[51:]), ("壊れた行", lambda q: q[:50] + ["{x"] + q[50:]), ("頭の muL が無い", pop("muL")), ("同じ歩が 2 度", lambda q: q[:10] + [q[9]] + q[10:])): ba("work が NaN ＋ " + na, rows(ryou(nan, f)), F2, MI, E30, 1)
def kowasu(k, f, kiru=-6):
    def g(q): r = copy.deepcopy(q[2 + k]); f(r["rec"]); return q[:2 + k] + [json.dumps(r)[:kiru]] + q[3 + k:]
    return g
W3 = E30 + "・決め 8171322057"
ba("壊れた行の中の work が NaN（done 有り）", rows(kowasu(7, lambda r: r.update(work=NAN))), F2, MI, W3, 1); ba("壊れた行の中の kn.L1 が NaN（done 有り）", rows(kowasu(7, lambda r: r["kn"].update(L1=NAN))), F2, MI, W3, 1); ba("壊れた行の中の visc が inf（切れ）", rows(ryou(kowasu(7, lambda r: r["E_step"].update(visc=INF)), kire)), F2, MI, W3, 1)
ba("壊れた done の行の中の E_next[0] が NaN", rows(lambda q: q[:-1] + ['{"done": true, "secs": 1.0, "E_next": [NaN, 0.']), F2, MI, W3, 1)
ba("壊れた行の中の u_rho だけが NaN（done 有り）", rows(kowasu(7, lambda r: r.update(u_rho=NAN))), IV, HU, "決め 8171322057", 1); ba("壊れた行の、欄の名の読めない NaN（done 有り）", rows(lambda q: q[:9] + ['s": NaN, "x": 1}}'] + q[10:]), IV, HU, "決め 8171322057", 1)
W4 = "決め 8171322057・8171699064（記録だけの欄）"
for na, f in (("歩の後の area", lambda r: r.update(area=NAN)), *((f"stop.{x}", lambda r, x=x: r["stop"].update({x: NAN})) for x in ("curve", "solve", "theta", "map"))): ba(f"{na} が NaN", rows(rk(7, f)), F2, MI, "決め 8172514032 の 5・6", 1); ba(f"{na} が NaN ＋ 切れ", rows(ryou(rk(7, f), kire)), F2, MI, "決め 8172514032 の 5・6", 1)
W4 = "決め 8172514032 の 5"
for na, f in (("u_rho", lambda r: r.update(u_rho=NAN)), ("umax_L", lambda r: r.update(umax_L=NAN)), ("umax_H", lambda r: r.update(umax_H=INF)), ("E（meas）", lambda r: r.update(E=NAN)), ("kin_U", lambda r: r.update(kin_U=NAN)), ("kn.dual_e", lambda r: r["kn"].update(dual_e=NAN)), ("kn.dual_s", lambda r: r["kn"].update(dual_s=NAN)), ("kn.drop", lambda r: r["kn"].update(drop=NAN))): ba(f"記録だけの欄 {na} が NaN", rows(rk(7, f)), IV, HU, W4, 1)
for na, f in (("mass_L", lambda r: r.update(mass_L=NAN)), ("surf_U", lambda r: r.update(surf_U=NAN)), ("e_L", lambda r: r.update(e_L=NAN)), ("E_next[1]", None)): ba(f"線にも両辺にも出ない欄 {na} が NaN", rows(rk(7, f) if f else (lambda q: q[:-1] + [dict(done=True, E_next=[q[-1]["E_next"][0], NAN])])), IN, None, W4 + "（比の欄は並べるだけ）", 0)
ba("dsurf が無い", rows(rk(7, lambda r: r.pop("dsurf"))), IV, HU, "3.1 行 1", 1); ba("dsurf が γ(L1 − L0) と 1e-6 違う", rows(rk(7, lambda r: r.update(dsurf=r["dsurf"] + 1e-6))), IV, HU, "決め 8172514032 の 3", 1)
ba("work が 1e308 で 2 歩（有限、和があふれる）", rows(ryou(rk(7, lambda r: r.update(work=1e308)), rk(8, lambda r: r.update(work=1e308)))), F2, MI, "3.1 行 2（発散）", 0)
ba("n_pts が 10^400", rows(rk(7, lambda r: r["kn"].update(n_pts=10 ** 400))), F2, MI, E30, 1)
# 5. 切れ
W5 = G7 + "（NOT RUN）"
ba("切れ", rows(kire), NR, HU, W5, 1); ba("切れ ＋ 書きかけの行", rows(lambda q: kire(q) + [json.dumps(q[43])[:200]]), NR, HU, W5, 1); ba("切れ ＋ 線 1 の外の記録", rows(kire, lambda: S(NA, SOTO1)), NR, HU, W5, 1); ba("paused で終わり", rows(lambda q: kire(q) + [dict(paused=40, E_next=[1., 0.])]), NR, HU, W5, 1)
ba("log が空", rows(lambda q: []), NR, HU, W5, 1); ba("log が無い（相手は在る）", lambda: dict(q=[], nai=["log"]), NR, HU, W5, 1); ba("done だけが無い", rows(lambda q: q[:-1]), NR, HU, W5, 1)
# 6. done で欠け・食い違い
W6 = "3.1 行 1・" + G7
for na, f in (("歩の欠け", lambda q: q[:50] + q[51:]), ("最後の歩の欠け", lambda q: q[:-2] + q[-1:]), ("kn.work_s の欠け", rk(7, lambda r: r["kn"].pop("work_s"))), ("work が null", rk(7, lambda r: r.update(work=None))), ("work が字", rk(7, lambda r: r.update(work="1"))), ("kn.dual_s の欠け", rk(7, lambda r: r["kn"].pop("dual_s"))), ("u_rho の欠け", rk(7, lambda r: r.pop("u_rho"))),
              ("E_next の欠け", lambda q: q[:-1] + [dict(done=True)]), ("壊れた行", lambda q: q[:50] + ["{x"] + q[50:]), ("head の欠け", lambda q: q[1:]), ("lines の行の欠け", lambda q: q[:1] + q[2:]), ("中身の違う同じ歩", lambda q: q[:50] + [dict(rec=dict(q[50]["rec"], work=1.))] + q[50:]), ("rec が null の行", lambda q: q[:50] + [dict(rec=None)] + q[50:]), ("記録の cells の欠け", rk(7, lambda r: r.pop("cells"))), ("kn の欠け", rk(7, lambda r: r.pop("kn"))), ("始めの area が負", rk(0, lambda r: r.update(area=-1.)))): ba("done で " + na, rows(f), IV, HU, W6, 1)
ba("done の行が途中で切れる", rows(lambda q: q[:-1] + ['{"done": true, "secs": 1']), None, HU, W6, 1)
ba("done で 歩の欠け ＋ 線 1 の外", rows(lambda q: q[:50] + q[51:], lambda: S(NA, SOTO1)), IV, HU, W6 + " の差 3", 1)
f0 = lambda **o: (lambda: dict(q=gyou(NA, futsuu()), **o))
for na, o in (("s_200.npz の欠け", dict(nai=["s_200.npz"])), ("st_720.npz の欠け", dict(nai=["st_720.npz"])), ("gate.jsonl の欠け", dict(nai=["gate.jsonl"])), ("deguchi.json の欠け", dict(nai=["deguchi.json"])), ("deguchi の log_sha256 が違う", dict(dg=dict(log_sha256="0" * 64))), ("deguchi の gate_sha256 が違う", dict(dg=dict(gate_sha256="0" * 64))), ("deguchi の log_sha256 が無い", dict(dg=dict(log_sha256=None))), ("deguchi の steps が違う", dict(dg=dict(steps=700))), ("deguchi の name が違う", dict(dg=dict(name=NB))), ("門の歩の欠け（SHA は合う）", dict(gate=[1, *range(10, 700, 10)])),
              ("s_200.npz が壊れている", dict(kae={"s_200.npz": b"PK"})), ("s_200.npz の c1 に NaN", dict(npz=("s_200.npz", dict(c1=C1 * NAN, y1=np.zeros(3), cells=np.array([0, 0]))))), ("記録の area と状態の曲線が 1e-6 違う", dict(npz=("s_200.npz", dict(c1=(C1 - C1.mean()) * (1 + 5e-7) + C1.mean(), y1=np.zeros(3), cells=np.array([0, 0]))))), ("記録の cells と状態の cells が違う", dict(npz=("s_200.npz", dict(c1=C1, y1=np.zeros(3), cells=np.array([1, 0])))))): ba("done で " + na, f0(**o), IV, HU, W6 + ("・足す字 1" if "cells" in na else ""), 1)
# 7. 余りの行（表に字が無い）
W7 = "決め 8172514032 の 4"
for na, f in (("721 歩目の記録", lambda q: q[:-1] + [dict(rec=dict(q[-2]["rec"], k=721))] + q[-1:]), ("同じ中身の歩が 2 度", lambda q: q[:50] + [q[50]] + q[50:]), ("done の後の知らない行", lambda q: q + [dict(x=1)]), ("done の後に rec", lambda q: q + [q[-2]]), ("lines が 2 つ", lambda q: q[:2] + q[1:]), ("head が 2 つ（同じ）", lambda q: q[:1] + q), ("done が 2 つ", lambda q: q + q[-1:]), ("記録の並びが逆の 2 歩", lambda q: q[:50] + [q[51], q[50]] + q[52:]), ("知らない行", lambda q: q[:50] + [dict(shiranai=1)] + q[50:])): ba("余り：" + na, rows(f), IV, HU, W7, 1); ba("余り：" + na + " ＋ work が NaN", rows(ryou(nan, f)), F2, MI, W7, 1)
ba("余り：s_721.npz", f0(npz=("s_721.npz", dict(c1=C1, y1=np.zeros(3), cells=np.array([0, 0])))), None, "?", W7, 1)
ba("物差し V が負（L が等周の下）", lambda: dict(q=gyou(NA, dict(taira(), E0=1e-3, L0=[1.] * M, L1=[1.] * M, P=[p * 1e-3 for p in taira()["P"]], phi=[1e-6] * M))), None, HU, "3.1 行 3・4・8", 1)

# 8. 2 回目に足した場合（直しの字を読んで、割れそうな所を狙った物）
K1 = "決め 8172514032 の "
for na, f in (("died", shinu), ("work が NaN", nan)): ba(f"head の行が無い ＋ {na}", rows(ryou(f, lambda q: q[1:])), IV, HU, K1 + "2（ten・hyou が無い時は INVALID が先）", 1); ba(f"head の行が途中で切れる（ten・hyou の字は読める）＋ {na}", rows(ryou(f, lambda q: [json.dumps(q[0])[:-60]] + q[1:])), F2, MI, "3.1 の前書き（壊れた行が在っても FAIL）", 1); ba(f"head の行が ten の前で切れる ＋ {na}", rows(ryou(f, lambda q: [json.dumps(q[0])[:40]] + q[1:])), IV, HU, K1 + "2", 1)
ba("head の行が無い ＋ 切れ", rows(ryou(kire, lambda q: q[1:])), None, HU, K1 + "2", 1)
ba("頭の muL が違う ＋ 頭の NTH が無い", rows(ryou(hd(muL=1e-4), pop("NTH"))), None, None, K1 + "1（設定の違う走りが在る）", 1); ba("頭の muL が違う ＋ 発散", rows(ryou(hd(muL=1e-4), rk(7, lambda r: r.update(work=1e308)), rk(8, lambda r: r.update(work=1e308)))), None, None, K1 + "1", 1)
ba("done の後に resumed", rows(lambda q: q + [dict(resumed=720)]), IN, None, K1 + "4（resumed・paused は余りに数えない）", 0); ba("done の後に paused", rows(lambda q: q + [dict(paused=720, secs=1.)]), IN, None, K1 + "4", 0)
ba("resumed だけが途中に 3 度", rows(lambda q: q[:50] + [dict(resumed=47)] + q[50:60] + [dict(resumed=57)] * 2 + q[60:]), IN, None, K1 + "4", 0)
ba("頭の start_sha256 が s_000 と違う", rows(hd(start_sha256="0" * 64)), IV, HU, "3.1 行 1（食い違い）", 1)
ba("done で 門の歩が 1 つ多い", f0(gate=[1, 5, *range(10, M + 1, 10)]), IV, HU, "3.1 行 1。dan980.py は歩の並びの一致を求める", 1); ba("done で 門の歩が 2 度", f0(gate=[1, 10, *range(10, M + 1, 10)]), IV, HU, "同じ", 1)
ba("done で deguchi の gate_sha256 が無い", f0(dg=dict(gate_sha256=None)), IV, HU, "3.1 行 1", 1)
wa = ryou(rk(7, lambda r: r.update(work=1e308)), rk(8, lambda r: r.update(work=1e308)))
ba("発散 ＋ 切れ", rows(ryou(wa, kire)), F2, MI, "3.1 の前書き・行 2（発散）", 1); ba("発散 ＋ 歩の欠け", rows(ryou(wa, lambda q: q[:50] + q[51:])), F2, MI, "3.1 の前書き・行 2（発散）", 1)
ba("before の 1 つが 1e300（有限、あふれない）", rows(rk(7, lambda r: r["E_step"].update(before=1e300))), None, "?", "a と b の比べだけ", 0)
ba("壊れた行の前が欠け、kn の名だけが読めない（work_e が NaN）", rows(lambda q: q[:9] + ['ork_s": 1e-13, "work_e": NaN, "drop": 0.0}}}'] + q[10:]), F2, MI, "決め 8171322057（欄の名が字で読める）", 1)
ba("壊れた行の前が欠け、stop の中の solve が NaN", rows(lambda q: q[:9] + ['eta": 1e-13, "solve": NaN, "curve": 0.0}}}'] + q[10:]), F2, MI, "決め 8171322057・" + K1 + "5", 1)
ba("壊れた lines の行の curve が NaN", rows(lambda q: q[:1] + ['{"lines": {"curve": NaN, "sol'] + q[2:]), IV, HU, "線に使う欄は歩の記録の stop の欄", 1); ba("lines の行の curve が NaN", rows(lambda q: (q[1]["lines"].update(curve=NAN), q)[1]), None, "?", "字が無い", 1)
ba("died の行の、名の字が半分欠ける（why は読める）", rows(lambda q: q[:43] + ['ied": 41, "why": "RuntimeError: x"}']), None, "?", "3.1 の前書き。died の字が読めない", 1); ba("died の行が名の直後で切れる", rows(lambda q: q[:43] + ['{"died"']), F2, MI, "3.1 の前書き", 1)
ba("余り ＋ 切れ（同じ歩が 2 度）", rows(ryou(kire, lambda q: q[:10] + [q[9]] + q[10:])), None, HU, K1 + "4", 1); ba("頭の NTH が無い ＋ 切れ", rows(ryou(kire, pop("NTH"))), None, HU, K1 + "2", 1)
for c, e in ((.9, (IN, None, "決めの幅 1e-12 の内", 0)), (1.1, (IV, HU, K1 + "3（幅の外）", 1))): ba(f"dsurf の違いが幅の {c} 倍", rows(rk(7, lambda r, c=c: r.update(dsurf=r["dsurf"] + c * 1e-12 * G * (r["kn"]["L0"] + r["kn"]["L1"])))), *e)
def zure(q): r = R(q, 10); r["dsurf"] += .9e-12 * G * (r["kn"]["L0"] + r["kn"]["L1"]); return q
ba("線 1a のすぐ内（.99 K）＋ dsurf が幅の .9 倍ずれる", rows(zure, lambda: S(NA, oku("amari", 9, lambda s: .99 * Kn(s, 9)))), None, "?", "2.1（γ(L1 − L0) か dsurf か）", 0)
ba("kn.sg が 1 ulp だけ違う", rows(rk(7, lambda r: r["kn"].update(sg=math.nextafter(G, 1)))), None, "?", "幅の字が無い", 1)

# ---- 流す
FA = {"NOT RUN": NR, "INVALID": IV, "ATAMA": SET, "試しにならない": R3, "読めない": R4, "行 8": "ROW8", "PASS": IN}; FB = {"NOT RUN": NR, "INVALID": IV, "設定違い": SET, "線の内": IN}
norm = lambda f, row, D: f"FAIL{row}" if f == "FAIL" else D.get(f) or f"ROW{row}"
LN = ("1", "1a", "2", "3", "4")
def yomu(hon, n):
    try: a = YA.ippon(f"{hon}/{n}", n); json.dumps(a, allow_nan=False)
    except Exception as e: a = "落ちる：" + repr(e)[:120]
    try: b = YB.Hashiri(hon, n, HS, KZ, KS); json.dumps(b.lines, allow_nan=False)
    except Exception as e: b = "落ちる：" + repr(e)[:120]
    return a, b
fa = lambda a: a if isinstance(a, str) else norm(a["fuda"], a["row"], FA); fb = lambda b: b if isinstance(b, str) else norm(b.fuda, b.row, FB)
def kumi(x, y):
    """x：中が軽い滴、y：中が重い滴の (a, b)"""
    f = lambda i, g: "落ちる" if any(isinstance(q[i], str) for q in (x, y)) else g(x[i], y[i])
    return f(0, lambda p, q: YA.kumi({NA: p, NB: q})["word"]), f(1, lambda p, q: YB.kumi_no_go([p, q])["word"])
def ireru(n, t):
    o = t(); hon = o.get("hon", HON); d = f"{hon}/{n}"; kaku(d, o["q"], o.get("gate"), o.get("dg")); modosu = []
    for f in o.get("nai", []): os.rename(f"{d}/{f}", f"{d}/{f}.aside"); modosu.append(f)
    for f, v in [(f, v) for f, v in o.get("kae", {}).items()] + ([o["npz"]] if "npz" in o else []):
        if os.path.exists(f"{d}/{f}"): os.rename(f"{d}/{f}", f"{d}/{f}.aside")
        modosu.append(f)
        if isinstance(v, bytes): open(f"{d}/{f}", "wb").write(v)
        else: np.savez(f"{d}/{f}", **v)
    r = yomu(hon, n)
    for f in modosu:
        if os.path.exists(f"{d}/{f}"): os.remove(f"{d}/{f}")
        if os.path.exists(f"{d}/{f}.aside"): os.rename(f"{d}/{f}.aside", f"{d}/{f}")
    return r
YOI = {n: ireru(n, lambda n=n: dict(q=gyou(n, futsuu(n)))) for n in (NA, NB)}
T, KEI, sa = [], {}, dict(sen=0., ryou=0., ryouhen=0.)
for na, n, t, efu, ego, moto, kowa, esoto in BA:
    a, b = ireru(n, t); x = {n: (a, b), (NB if n == NA else NA): YOI[NB if n == NA else NA]}; ga, gb = kumi(x[NA], x[NB]); la = lb = None
    if not isinstance(a, str) and a["lines"]: la = " ".join(k for k in LN if not a["lines"][k]["pass"])
    if not isinstance(b, str) and b.complete: lb = " ".join(k for k in LN if not b.lines[k]["pass"])
    o = dict(ba=na, run=n, fuda_a=fa(a), fuda_b=fb(b), go_a=ga, go_b=gb, soto_a=la, soto_b=lb, kitai_fuda=efu, kitai_go=ego, kitai_soto=esoto, hyou=moto, kowareta=bool(kowa), wake_a=None if isinstance(a, str) else a["wake"][:2], wake_b=None if isinstance(b, str) else b.wake[:2],
             narabi_sen_a=not isinstance(a, str) and any("線 " in w for w in a["naraberu"]), narabi_sen_b=not isinstance(b, str) and any("線 " in w or "線の外" in w for w in b.chui))
    if la is not None and lb is not None and a["ryou"]["V"] > 0 and a["ryou"]["V"] < 1:
        o["sa_sen"] = max(abs(a["lines"][k]["worst"] - b.lines[k]["worst"]) for k in LN); q, s = a["ryou"], b.sai
        o["sa_ryou"] = max(abs(u - v) for u, v in ((q["V"], s["V"]), (q["V_uchiwake"]["E_0"], s["E0"]), (q["V_uchiwake"]["hyoumen"], s["hyoumen_yobun"]), (q["V_uchiwake"]["sei_no_shigoto"], s["sei_no_shigoto"]), (q["Phi_wa"], s["sumPhi"]), (q["E_haba"], s["E_haba"]), (q["fu_no_shigoto"], s["fu_no_shigoto"]), (q["K_wa"], s["sumK"]), (q["hi_V"]["s_sei_wa"] * q["V"], s["tsugime_hi"] * s["V"])))
        o["ho_onaji"] = all(a["lines"][k]["worst_k"] == s["sen"][k]["aru_ho"] for k in LN); o["sa_ryouhen"] = abs((q["ryouhen"]["sa_saidai"] or 0) - b.ident)
    T.append(o)
    KEI.setdefault({"ten = 64": "ten 違い", "普通 " + NA: "内", "ΣK_n V/10000 の外（1e-4 上）": "行 4", "負の仕事の和 V/10 すぐ下": "行 3", "線 1 すぐ外 " + NA: "行 5", "died": "died", "切れ": "切れ", "log が無い（相手は在る）": "log 無し", "log が空": "log 空", "done で 歩の欠け": "欠け", "頭の muL が違う": "設定", "頭の muL が違う ＋ died": "設定+died", "頭の muL が違う ＋ 切れ": "設定+切れ", "頭の muL が違う ＋ 線 1 の外": "設定+行 5", "頭の muL が違う ＋ 頭の NTH が無い": "設定+頭の欠け", "work が 1e308 で 2 歩（有限、和があふれる）": "発散", "頭の muL が無い": "頭の欠け"}.get(na, None), (a, b))
KEI.pop(None, None); TADASHII = lambda x: "設定" not in x and x in ("行 5", "died", "発散"); TOMARU = lambda x: x.startswith("設定")
def kitai_kumi(p, q):
    """表 3.2 節と 8172514032 の 1"""
    if TADASHII(p) or TADASHII(q): return MI
    if TOMARU(p) or TOMARU(q): return None
    if p == q == "log 無し": return None
    return None if p == q == "内" else HU
KU = [dict(l=p, h=q, kitai=kitai_kumi(p, q), go_a=g[0], go_b=g[1]) for p in KEI for q in KEI for g in [kumi(KEI[p], KEI[q])]]
# main も 1 度ずつ（門・SHA・書き出し）
for n in (NA, NB): kaku(f"{HON}/{n}", gyou(n, futsuu(n)))
for d in ("MD_l_24_1", "MA_l_36_1"): os.makedirs(f"{HON}/{d}"); os.mkfifo(f"{HON}/{d}/log")
open(CALLS, "w").close(); YA.main(HON, KOTEI, HYOU, OKI + "/a.json"); YB.main(HON, KOTEI, HYOU, OKI + "/b.json"); A, B = json.load(open(OKI + "/a.json")), json.load(open(OKI + "/b.json"))
MAIN = dict(mon=open(CALLS).read().split("\n")[:-1], go=[A["kumi"]["word"], B["sheets"]["MD"]["word"]], fuda={n: [A["runs"][n]["fuda"], B["runs"][n]["fuda"]] for n in (NA, NB)})
json.dump(dict(baai=T, kumi=KU, main=MAIN, sha=dict(a=sha(YA.__file__), b=sha(YB.__file__), hyou=HS, kotei=KS)), open(OUT, "w"), ensure_ascii=False, indent=1)
print("written", len(T), len(KU))
