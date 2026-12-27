"""#930 の T1：残りの場 ρ_a = Δ1 - 4Δ2、ρ_b = Δ2 - 4Δ3 が、結びの升と切れていない升のどちらに濃いか。
読み方の表（正本。線・領域・門・語は全部ここから写した）：539b39dfb4ddb5cda1126f5d110b7063a4e813f8 の design/checks/V_930_t1_LINES.md
  t1.py --p0 DIR OUT            前の走り P0（格子 48）。状態を開かない。DIR（新しく作る）に作り物の状態を書く
  t1.py --p0-24 DIR             同じ物を格子 24 で（道具の試し。門 1 の線は格子 48 の物なので、数だけ見る）
  t1.py --record                記録の d が読めるかだけ（数は出さない）
  t1.py --open COMMIT P0OUT OUT D12 D24 D48 D96   本の走り。1 度だけ。COMMIT ＝ V 検証が「成る」とした台本の commit
開く状態：12 歩 s_004・008・012、24 歩 s_008・016・024、48 歩 s_016・032・048、96 歩 s_032・064・096 の c1・y1 だけ（FILES）。
部品：8c469bae の real_kink1.py の lib・curve_at・space_of・vel_at（git の中身をそのまま読む）と、r2space.build_ext(S, 1)。scipy が要る。
点ごとの ρ の場は、保存も印字もしない。"""
import os, sys, io, json, math, time, types, hashlib, itertools, subprocess, traceback
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..")); ME = os.path.abspath(__file__)
TABLE = "539b39dfb4ddb5cda1126f5d110b7063a4e813f8"; TABLE_FILE = "design/checks/V_930_t1_LINES.md"
PARTS = "8c469baec3e2c7e88fb2bf385f4814ac2bf4ab7f"; KFILE = "design/checks/842_kink_1/real_kink1.py"; DFILE = "design/checks/842_kink_1/READ256_d_values.txt"
MARK = os.path.join(HERE, "t1_opened.json")
RUNS = (12, 24, 48, 96); TN = ("T/3", "2T/3", "T"); J = (1, 2, 3); TEND = .075; WIN = 8
FILES = {(M, j): "s_%03d.npz" % (M * j // 3) for M in RUNS for j in J}
INA, INB, OUT, OLD, NEW = range(5)          # 点の領域。軽い相の「内」は INA だけを使う
NAME = {"L": {INA: "内", OLD: "結び・古い", NEW: "結び・新しい"}, "H": {INA: "内 a", INB: "内 b", OUT: "外", OLD: "結び・古い", NEW: "結び・新しい"}}
PH = {"L": "軽い相", "H": "重い相"}; RHO = ("ρ_a", "ρ_b")
sha = lambda b: hashlib.sha256(b).hexdigest()
def git(*a): return subprocess.run(["git", "-C", ROOT, *a], check=True, capture_output=True).stdout


# ---------- 部品 ----------
K = None
def parts(N):
    """real_kink1.py を PARTS の版のまま読む。crest/step の .py が PARTS と同じ中身である事を先に見る。"""
    global K
    if subprocess.run(["git", "-C", ROOT, "diff", "--quiet", PARTS, "--", "crest/step/*.py"]).returncode: raise SystemExit("crest/step の部品が、表の名指す版と違う：流さない")
    if any(k in os.environ for k in ("NG", "R2ETA", "RV", "OFF", "UDIR", "NONORMAL", "FCURVE", "SWAP")): raise SystemExit("部品の環境の変数が先に置かれている：流さない")
    src = git("show", f"{PARTS}:{KFILE}"); K = types.ModuleType("real_kink1"); K.__file__ = os.path.join(ROOT, KFILE); K.SHA = sha(src); exec(compile(src, KFILE, "exec"), K.__dict__); K.STEP = os.path.join(ROOT, "crest", "step"); K.lib(N); K.N = N


def shas():
    o = {"t1.py": sha(open(ME, "rb").read()), "real_kink1.py": K.SHA}; d = os.path.join(ROOT, "crest", "step")
    for m in list(sys.modules.values()):
        f = getattr(m, "__file__", None)
        if f and os.path.dirname(os.path.abspath(f)) == d: o["crest/step/" + os.path.basename(f)] = sha(open(f, "rb").read())
    return dict(sorted(o.items()))


SP = {}
def space(c):
    """space_of と build_ext(S, 1)。節点の表（相ごと N×N）：-2 無し、-1 内の節点、0 以上 ＝ 外の節点の塊の角 lx N + ly。"""
    k = np.asarray(c).tobytes()
    if k in SP: return SP[k]
    S = K.space_of(K.N, c); K.lib(K.N)["R"].build_ext(S, 1); S.tab = {}
    for p in "LH":
        t = np.full((S.N, S.N), -2); cidx, ties = S.ext_rows[p]
        for nd in cidx:
            if nd[0] != "const": t[nd] = -1
        for nd, l in ties.items(): t[nd] = l[0][0][0] * S.N + l[0][0][1]
        S.tab[p] = t
    S.M = S.A = S.E = S.cvel = None; SP[k] = S; return S          # 大きい行列は使わないので放す


def around(m):
    """升 (i, k) の 36 節点 (i + a - 2, k + b - 2)、a, b = 0..5 のどれかで m が真か。"""
    o = np.zeros_like(m)
    for a in range(6):
        for b in range(6): o |= np.roll(m, (2 - a, 2 - b), (0, 1))
    return o


RG = {}
def cells(j):
    """時刻 jT/3：厳密な円の並進から作る升の札。tie ＝ 36 個が全部「内の節点」ではない。new ＝ 9 つの時刻のどれかで表が違う。was ＝ 直前の 8 つの時刻のどれかで「結び」。"""
    if j not in RG:
        t = TEND * j / 3; T = [space(K.curve_at(K.N, t - m * TEND / 96)).tab for m in range(WIN + 1)]; o = {}
        for p in "LH":
            new = np.zeros((K.N, K.N), bool); was = new.copy()
            for w in T[1:]: new |= around(w[p] != T[0][p]); was |= around(w[p] != -1)
            o[p] = dict(tab=T[0][p], tie=around(T[0][p] != -1), new=new, was=was)
        RG[j] = o
    return RG[j]


def cell_of(S, p): x, z, _ = S.pts[p]; return np.floor(x * S.N).astype(int), np.floor(z * S.N).astype(int)
def polar(S, p, j):
    x, z, _ = S.pts[p]; c = K.centre(TEND * j / 3); dx, dz = x - c[0], z - c[1]; dx -= np.round(dx); dz -= np.round(dz); return dx, dz, np.hypot(dx, dz)
def codes(S, p, j):
    q = cells(j)[p]; ij = cell_of(S, p); r = polar(S, p, j)[2]; ins = np.zeros(len(r), int) if p == "L" else np.where(r < .32, INA, np.where(r < .45, INB, OUT))
    return np.where(q["tie"][ij], np.where(q["new"][ij], NEW, OLD), ins)


# ---------- 量・札・語（表の 2.4・2.5・6 節）----------
def sums(code, w, f=None):
    q = w if f is None else w * (f ** 2).sum(0); return [float(q[code == r].sum()) for r in range(5)]
def pair(a): return a[OLD] + a[NEW], a[INA] + a[INB]               # （結び、内）。重い相の外は入れない
def alpha(a): t, i = pair(a); return t / (t + i)
def ends(E1, a1, E0, a0, eta):
    """(下, 真ん中, 上) を、割らない形 (分子, 分母) で。"""
    e1, e0 = math.sqrt(E1), math.sqrt(E0); return ((max(e1 - eta, 0.) ** 2 * a0, (e0 + eta) ** 2 * a1), (E1 * a0, E0 * a1), ((e1 + eta) ** 2 * a0, max(e0 - eta, 0.) ** 2 * a1))
def quot(x): return x[0] / x[1] if x[1] > 0 else (math.inf if x[0] > 0 else None)
def tag(E, a, eta):
    """濃・中・並・薄・不。"""
    (Et, Ei), (at, ai) = pair(E), pair(a)
    if not (at > 0 and ai > 0 and eta > 0 and all(map(math.isfinite, (Et, Ei, eta)))): return "不"
    lo, _, hi = ends(Et, at, Ei, ai, eta); up = lambda L: hi[1] > 0 and hi[0] < L * hi[1]
    if lo[0] >= 16 * lo[1]: return "濃"
    if lo[0] >= 4 * lo[1] and up(16): return "中"
    if lo[0] > lo[1] / 4 and up(4): return "並"
    if hi[1] > 0 and hi[0] <= hi[1] / 4: return "薄"
    return "不"
def tag_new(E, a, eta):
    """甲の添えの行：Q′ = (E_新/a_新) ÷ (E_古/a_古)。"""
    if not (a[NEW] > 0 and a[OLD] > 0 and eta > 0): return "ほか"
    lo, _, hi = ends(E[NEW], a[NEW], E[OLD], a[OLD], eta); return "新" if lo[0] >= 16 * lo[1] else "古" if hi[1] > 0 and hi[0] <= hi[1] / 16 else "ほか"


STEP = {"薄": 0, "並": 1, "中": 2, "濃": 3}
WORDS = {2: "言えない（線の上か床）", 3: "甲：結びの升に偏る", 4: "丙：切れていない升に偏る", 5: "乙：結びの升に偏っていない", 6: "庚：分かれない（端で濃いが、滑らかな場でも出る大きさ）", 7: "丁：在りかが刻みで替わる", 8: "戊：在りかが時刻で替わる", 9: "己：言えない（そろわない）"}
def hits(t):
    """札 6 つ（ρ_a の 3 時刻、ρ_b の 3 時刻）が当たる行（順 2〜8）を全部。無ければ順 9。"""
    a, b = t[:3], t[3:]; s = set(t); o = []
    if "不" in s: return [2]
    if s == {"濃"}: o.append(3)
    if s == {"薄"}: o.append(4)
    if s == {"並"}: o.append(5)
    if s <= {"並", "中"} and "中" in s: o.append(6)
    if len(set(a)) == len(set(b)) == 1 and abs(STEP[a[0]] - STEP[b[0]]) >= 2: o.append(7)
    if list(a) == list(b) and max(STEP[x] for x in a) - min(STEP[x] for x in a) >= 2: o.append(8)
    return o or [9]
def word(t): n = hits(t)[0]; return n, WORDS[n]


# ---------- 走り（作り物も実の状態も、同じ道筋）----------
def rows(F, S, p, j, d3, skip):
    """門を通った後だけ呼ぶ。F ＝ (Δ1, Δ2, Δ3)。skip ＝ 表の違う升に在る点。"""
    w = S.pts[p][2]; code = codes(S, p, j); a = sums(code, w); eta = 1e-4 * d3; f = (F[0] - 4 * F[1], F[1] - 4 * F[2]); out = []; Es = [sums(code, w, g) for g in f]; x = sums(code, w * (f[0] * f[1]).sum(0))
    for n, g, E in zip(RHO, f, Es):
        (Et, Ei), (at, ai) = pair(E), pair(a); q = [quot(v) for v in ends(Et, at, Ei, ai, eta)]; q2 = [quot(v) for v in ends(E[NEW], a[NEW], E[OLD], a[OLD], eta)] if a[NEW] > 0 and a[OLD] > 0 else [None] * 3; k, k2 = tag(E, a, eta), tag_new(E, a, eta)
        r = {"相": PH[p], "ρ": n, "時刻": TN[j - 1], "a": {NAME[p][c]: a[c] for c in NAME[p]}, "E": {NAME[p][c]: E[c] for c in NAME[p]}, "d3": d3, "η": eta, "α": alpha(a), "Q_下": q[0], "Q": q[1], "Q_上": q[2], "σ": Et / (Et + Ei) if Et + Ei > 0 else None, "Q′_下": q2[0], "Q′": q2[1], "Q′_上": q2[2]}
        if skip.any():
            c2 = np.where(skip, -1, code); a_, E_ = sums(c2, w), sums(c2, w, g); r["除いた a"] = {NAME[p][c]: a_[c] for c in NAME[p]}; r["除いた E"] = {NAME[p][c]: E_[c] for c in NAME[p]}; r["除いた札"] = tag(E_, a_, eta)
            if tag(E_, a_, eta) != k: k = "不"
            if tag_new(E_, a_, eta) != k2: k2 = "ほか"
        r["札"], r["添えの札"] = k, k2; out.append(r)
    out[0]["余弦（記録だけ）"] = {NAME[p][c]: x[c] / math.sqrt(Es[0][c] * Es[1][c]) if Es[0][c] * Es[1][c] > 0 else None for c in NAME[p]}; return out


def read_run(dirs, rec, p0, mark, head, outfile):
    """12 個の状態を 1 度だけ読む。門 0 → 2 → 3 の結果を先に印字し、落ちたら ρ を計算せずに終わる。返り値 (順, 語, 行)。"""
    P = dict(zip(RUNS, dirs)); miss = [f"kk48_{M}/{FILES[M, j]}" for M, j in FILES if not os.path.isfile(os.path.join(P[M], FILES[M, j]))]
    if miss: print("読まない（門 0：入力）。足りない：" + "、".join(miss) + "。状態は 1 つも開いていない"); return 1, "読まない（門 0：入力）", None
    h = os.open(mark, os.O_CREAT | os.O_EXCL | os.O_WRONLY); os.write(h, json.dumps(dict(table=TABLE, at=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))).encode()); os.close(h)
    buf = []; t0 = time.time()
    def say(s): print(s, flush=True); buf.append(s)
    for l in head: say(l)
    try: r = _read(P, rec, p0, say)
    except Exception: traceback.print_exc(); say("語（軽い相）：読まない（走りが落ちた）"); r = (1, "読まない（走りが落ちた）", None)
    print(f"（{time.time() - t0:.0f} 秒）")
    with open(outfile, "x") as f: f.write("\n".join(buf) + "\n")
    return r


def _read(P, rec, p0, say):
    end = lambda g: (say(f"語（軽い相）：{g}"), (1, g, None))[1]; N = K.N; st = {}; bad = []
    for (M, j), name in FILES.items():                                 # 門 0
        with open(os.path.join(P[M], name), "rb") as f: b = f.read()
        say(f"入力 kk48_{M}/{name} SHA-256 {sha(b)}")
        with np.load(io.BytesIO(b), allow_pickle=False) as z:
            if not {"c1", "y1"} <= set(z.files): bad.append((M, j, "鍵")); continue
            c, y = z["c1"], z["y1"]
        if c.shape != (2 * N // 3,) or not np.isfinite(c).all() or y.ndim != 1 or not np.isfinite(y).all(): bad.append((M, j, "形か有限")); continue
        S = space(c)
        if len(y) != S.ndof: bad.append((M, j, "自由度の数")); continue
        st[M, j] = (S, y)
    dok = all(math.isfinite(rec.get((j, p, i), math.nan)) and rec[j, p, i] > 0 for j in J for p in "LH" for i in J); say(f"門 0：状態 {len(st)}/12、記録の d が 18 個とも有限で正 {dok}、外れ {bad}")
    if bad or not dok: return end("読まない（門 0：入力）")
    down = {"L": [], "H": []}; skip = {}; F = {}
    for j in J:                                                        # 門 2
        S = st[96, j][0]
        for p in "LH":
            x, z, w = S.pts[p]; q = cells(j)[p]; dif = np.zeros((N, N), bool); n = {}
            for M in RUNS: d = around(st[M, j][0].tab[p] != q["tab"]); dif |= d; n[M] = int(d.sum())
            a = sums(codes(S, p, j), w); base = sum(pair(a)); sk = dif[cell_of(S, p)]; area = float(w[sk].sum()) / base; da = abs(alpha(a) - p0["alpha"][p][j - 1]); U = {}; lost = {}
            for M in RUNS: u, v, no = K.vel_at(*[st[M, j][0], p, st[M, j][1]], x, z); U[M] = np.stack([u, v]); lost[M] = float(w[no].sum())
            fin = all(np.isfinite(u).all() for u in U.values()); ok = area <= .01 and da <= .001 and not any(lost.values()) and fin
            say(f"門 2 {PH[p]} {TN[j - 1]}：表の違う升 {n}（どれか 1 本でも：{int(dif.sum())}）、その面積の割合 {area!r}、α の P0 との差 {da:.1e}、係数の外の重み {lost}、有限 {fin} → {'通る' if ok else '外れ'}")
            if not ok: down[p].append("門 2：表と点")
            skip[p, j] = sk; F[p, j] = [U[A] - U[B] for A, B in zip(RUNS[:-1], RUNS[1:])]
    if down["L"]: return end("読まない（門 2：表と点）")
    for j in J:                                                        # 門 3
        w = {p: st[96, j][0].pts[p][2] for p in "LH"}
        for p in "LH":
            e = [abs(math.sqrt(float((w[p] * (F[p, j][i] ** 2).sum(0)).sum())) / rec[j, p, i + 1] - 1) for i in range(3)]; ok = max(e) <= 1e-6; say(f"門 3 {PH[p]} {TN[j - 1]}：d1・d2・d3 の、記録との相対の差 {['%.1e' % v for v in e]} → {'通る' if ok else '外れ'}")
            if not ok: down[p].append("門 3：記録と合わない")
    if down["L"]: return end("読まない（門 3：記録と合わない）")
    if not p0["control"]: down["H"].insert(0, "門 1")
    R = {p: [r for j in J for r in rows(F[p, j], st[96, j][0], p, j, rec[j, p, 3], skip[p, j])] for p in "LH" if not down[p]}
    for p in R:
        R[p].sort(key=lambda r: (r["ρ"], TN.index(r["時刻"])))
        for r in R[p]: say("行 " + json.dumps(r, ensure_ascii=False))
    n, W = word([r["札"] for r in R["L"]]); say("札（軽い相。ρ_a の T/3・2T/3・T、ρ_b の T/3・2T/3・T）：" + "・".join(r["札"] for r in R["L"])); say(f"語（軽い相）：{W}")
    if n == 3:
        k = {r["添えの札"] for r in R["L"]}; say("添え：" + ("新旧は分けていない" if not p0["split"] else "甲′：うち、直前の T/12 に表が替わった升に濃い" if k == {"新"} else "甲″：うち、替わっていない升に濃い" if k == {"古"} else "新旧の別は言えない"))
    if down["H"]: m, X = 1, f"対照は読まない（{down['H'][0]}）"
    else: m, X = word([r["札"] for r in R["H"]]); say("札（重い相）：" + "・".join(r["札"] for r in R["H"]))
    say(f"語（重い相、対照）：{X}"); say("対照の文：" + ("対照からは何も言えない" if m in (1, 2, 9) else "重い相も同じ語。軽い相だけの印ではない" if m == n else f"重い相の語は〔{X}〕"))
    say("限り：事後の量。1 つの問題、格子 48、1 区間 256 点の設定、3 時刻だけ。残りは 2 次の項だけを引いた物（滑らかな 3 次・4 次の項も入る）。合否の根拠にしない。原因と次数は言えない。読みの語「読めない」は替えない。"); return n, W, R


# ---------- P0（表の 4・5 節）----------
def p0(N, D, outfile):
    parts(N); buf = []; t0 = time.time(); fail = []; full = N == 48
    def say(s): print(s, flush=True); buf.append(s)
    def chk(n, ok, info=""): say(("合 " if ok else "外 ") + n + (f"  [{info}]" if info else "")); fail.append(n) if not ok else None
    os.makedirs(D); say(f"# #930 T1 の P0（格子 {N}）。状態・log・記録は開いていない"); say(f"読み方の表 {TABLE}:{TABLE_FILE}"); say("台本の commit " + (commit() if full else "（道具の試し）"))
    S = {j: space(K.curve_at(N, TEND * j / 3)) for j in J}; al = {"L": [], "H": []}; two = True
    for k, v in shas().items(): say(f"SHA-256 {k} {v}")
    for j in J:
        for p in "LH":
            w = S[j].pts[p][2]; q = cells(j)[p]; ij = cell_of(S[j], p); code = codes(S[j], p, j); a = sums(code, w); T = sum(a); cnt = {NAME[p][c]: len(set(zip(*(v[code == c].tolist() for v in ij)))) for c in NAME[p]}; al[p].append(alpha(a))
            has = np.zeros((N, N), bool); has[ij] = True; cut = np.zeros((N, N), bool); cut[tuple(np.array(sorted(S[j].cut)).T % N)] = True; ci = cut & has & ~q["tie"]; wi = has & ~q["tie"] & q["was"]; ar = lambda m: float(w[m[ij]].sum()) / T
            say(f"{PH[p]} {TN[j - 1]}：面積 {T!r}、割合 {json.dumps({NAME[p][c]: a[c] / T for c in NAME[p]}, ensure_ascii=False)}、升の数 {json.dumps(cnt, ensure_ascii=False)}、α {al[p][-1]!r}、切れた升 {int((cut & has).sum())}（うち「内」{int(ci.sum())}、面積の割合 {ar(ci):.3e}）、「内」で直前の T/12 に「結び」だった升 {int(wi.sum())}（面積の割合 {ar(wi):.5f}）")
            if p == "L": two &= min(a[OLD], a[NEW]) / T >= .02
    g1 = all(.07 <= v <= .14 for v in al["L"]); ctl = all(.03 <= v <= .08 for v in al["H"])
    say(f"門 1（軽い相の α が 3 時刻とも .07〜.14）：{'通る' if g1 else '外れ'}"); say(f"門 1 の付（新・古が各 3 時刻とも .02 以上）：{'分ける' if two else '新旧は分けない'}"); say(f"門 1 の対照（重い相の α が .03〜.08）：{'通る' if ctl else '対照は読まない（門 1）'}"); say(f"（空間 {len(SP)} 個、{time.time() - t0:.0f} 秒）")
    # 門 4 の行 1〜4
    for j in J:
        for p in "LH":
            w = S[j].pts[p][2]; code = codes(S[j], p, j); a = sums(code, w); dx, dz, r = polar(S[j], p, j); tie = code >= OLD; ins = (code == INA) | (code == INB); one = lambda m: np.stack([m * 1., m * 0.]); at, ai = pair(a); T = f"{PH[p]} {TN[j - 1]}"
            def q(f, eta=None): E = sums(code, w, f); e = 1e-12 * math.sqrt(sum(E)) if eta is None else eta(math.sqrt(sum(E))); (Et, Ei) = pair(E); return tag(E, a, e), quot((Et * ai, Ei * at))
            chk(f"4-1 {T} 結びだけ → 濃、内だけ → 薄", (q(one(tie))[0], q(one(ins))[0]) == ("濃", "薄")); k, v = q(one(np.ones(len(w)))); chk(f"4-2 {T} 全部 1 → 並", k == "並" and abs(v - 1) <= 1e-10, f"|Q-1| = {abs(v - 1):.1e}")
            if p == "L": v1, v3 = q(np.stack([-dz, dx]))[1], q(r ** 2 * np.stack([-dz, dx]))[1]; chk(f"4-3 {T} 剛体の回転 Q < 4、速度の形 Q < 8", v1 < 4 and v3 < 8, f"{v1:.4f}、{v3:.4f}")
            else: say(f"（記録）4-3 {T} 速度の形の Q = {q(K.gfun('H', r, TEND * j / 3)[0] * np.stack([-dz, dx]))[1]:.4f}")
            got = [q(one(ins) + math.sqrt(L * (1 + s * 1e-6)) * one(tie))[0] for L in (16, 4, .25) for s in (1, -1)]; z = np.zeros((2, len(w)))
            chk(f"4-4 {T} 線のすぐ上と下、床、0 の場", got == ["濃", "中", "中", "並", "並", "薄"] and q(one(np.ones(len(w))), lambda n: n)[0] == "不" and q(z, lambda n: 1.)[0] == "不", "・".join(got))
    # 行 5：同じ空間の上の y_M = y_0 + (T/M)² y_1。y_1 は、(T/12)² y_1 が y_0 と同じ大きさになる目盛り（丸めの大きさを測りの線から離すため）
    rng = np.random.default_rng(930); nrm = lambda f, w: math.sqrt(float((w * (f ** 2).sum(0)).sum()))
    def fields(ys, j, p): x, z, w = S[j].pts[p]; U = [np.stack(K.vel_at(S[j], p, y, x, z)[:2]) for y in ys]; return [a - b for a, b in zip(U[:-1], U[1:])], w
    y0 = {j: rng.standard_normal(S[j].ndof) for j in J}; y1 = {j: rng.standard_normal(S[j].ndof) * (12 / TEND) ** 2 for j in J}; y2 = {j: rng.standard_normal(S[j].ndof) * (12 / TEND) ** 3 for j in J}
    for j in J:
        for p in "LH": d, w = fields([y0[j] + (TEND / M) ** 2 * y1[j] for M in RUNS], j, p); v = nrm(d[0] - 4 * d[1], w) / nrm(d[0], w), nrm(d[1] - 4 * d[2], w) / nrm(d[1], w); chk(f"4-5 {PH[p]} {TN[j - 1]} 2 次の項だけなら残りは丸め", max(v) <= 1e-10, f"{v[0]:.1e}、{v[1]:.1e}")
    n = [len(hits(t)) for t in itertools.product("濃中並薄不", repeat=6)]; chk("4-6 札の 15625 通りが、どれもちょうど 1 行に当たる", len(n) == 15625 and set(n) == {1})
    # 端から端まで：作り物の 12 個（2 次 ＋ 3 次の乱数の項）と、行 7（12 歩と 24 歩の置き場の入れ替え）
    state = {(M, j): y0[j] + (TEND / M) ** 2 * y1[j] + (TEND / M) ** 3 * y2[j] for M in RUNS for j in J}; rec = {}
    for j in J: rf = S[j]; dd = [K.vel_diff(rf, state[A, j], rf, state[B, j], rf) for A, B in zip(RUNS[:-1], RUNS[1:])]; rec.update({(j, p, i + 1): dd[i][p] for i in range(3) for p in "LH"})
    res = dict(alpha=al, split=two, control=ctl); see = dict(res, control=True)
    def fake(tag_, swap):
        ds = [os.path.join(D, tag_, "256", f"kk48_{M}") for M in RUNS]
        for M, d in zip(RUNS, ds):
            os.makedirs(d)
            for j in J: np.savez(os.path.join(d, FILES[M, j]), c1=S[j].c, y1=state[swap.get(M, M), j])
        o = os.path.join(D, tag_, "out.txt"); say(f"--- 作り物の走り（{tag_}）。ここから下の印字は OUT に入れない"); r = read_run(ds, rec, see, os.path.join(D, tag_, "opened.json"), ["作り物"], o); return r, open(o).read()
    r, txt = fake("tooshi", {}); chk("端から端まで：作り物の 12 個で、門を通り、12 行と語が 1 つ出る", r[0] in WORDS and txt.count("\n行 ") == 12 and txt.count("語（軽い相）") == 1, f"{r[1]}")
    r, txt = fake("irekae", {12: 24, 24: 12}); chk("4-7 置き場の入れ替えで、門 3 が落ち、ρ の行が 1 つも出ない", r[1] == "読まない（門 3：記録と合わない）" and "\n行 " not in txt, r[1])
    extra(S, y0, y1, y2, chk); ok4 = not fail; res["pass"] = g1 and ok4
    say(f"門 4（作り物）：{'通る' if ok4 else '外れ：' + '、'.join(fail)}"); say("P0 の結び：" + ("門を全部通った" if res["pass"] else "流さない（" + "、".join((["門 1：領域の大きさが見積もりと違う"] if not g1 else []) + (["門 4：道具"] if not ok4 else [])) + "）")); say("P0JSON " + json.dumps(res)); print(f"（全部で {time.time() - t0:.0f} 秒）")
    if outfile:
        with open(outfile, "x") as f: f.write("\n".join(buf) + "\n")
    return 0 if res["pass"] else 1


def extra(S, y0, y1, y2, chk):
    """表に無い道具の照らし：違う升を除いた和の枝が動く事。結びの升だけに大きい値を足し、その升を除くと札が替わる → 不。"""
    j = 1; s = S[j]; w = s.pts["L"][2]; code = codes(s, "L", j); tie = code >= OLD; f = np.stack([np.where(tie, 100., 1.), 0 * w]); z = 0 * f; none = np.zeros(len(w), bool)
    a = rows((f, z, z), s, "L", j, 1e-6, none); half = tie & (np.arange(len(w)) % 2 == 0); g = np.stack([np.where(half, 100., 1.), 0 * w]); b = rows((g, z, z), s, "L", j, 1e-6, half); c = rows((f, z, z), s, "L", j, 1e-6, half)
    chk("除いた和：除いても札が同じなら保ち、替わるなら不", (a[0]["札"], c[0]["札"], b[0]["札"], b[0]["除いた札"]) == ("濃", "濃", "不", "並"), str((a[0]["札"], c[0]["札"], b[0]["札"], b[0]["除いた札"])))


# ---------- 記録・本の走り ----------
def recorded():
    """記録の d1・d2・d3 の、軽い相（L）と重い相（H）の行だけ。"""
    d, k = {}, None
    for l in git("show", f"{PARTS}:{DFILE}").decode().splitlines():
        if l[:2] in ("d1", "d2", "d3"): k = int(l[1])
        elif not l.startswith("  "): k = None
        elif k:
            a, b = l.split(":"); t, n = a.strip().rsplit("/", 1)
            if n in "LH": d[TN.index(t) + 1, n, k] = float(b)
    return d


def commit():
    if git("status", "--porcelain", "--", ME).strip(): raise SystemExit("台本が commit と違う：流さない")
    return git("log", "-1", "--format=%H", "--", ME).decode().strip()


def open_once(want, pfile, outfile, dirs):
    c = commit()
    if c != want: print("台本の commit が、V 検証の「成る」の版と違う：開かない"); return 3
    b = open(pfile, "rb").read(); t = b.decode().splitlines(); p = json.loads([l for l in t if l.startswith("P0JSON ")][-1][7:]); parts(48)
    if git("status", "--porcelain", "--", os.path.abspath(pfile)).strip() or not p["pass"] or not all(f"SHA-256 {k} {v}" in t for k, v in shas().items()): print("P0 の出力が、この台本と部品の、門を通った物でない：開かない"); return 3
    if len(dirs) != 4 or [os.path.basename(os.path.normpath(d)) for d in dirs] != [f"kk48_{M}" for M in RUNS] or any(os.path.basename(os.path.dirname(os.path.normpath(d))) != "256" for d in dirs): print("置き場の名が、256 点の kk48_12・24・48・96 の順でない：開かない"); return 3
    if os.path.exists(MARK) or os.path.exists(outfile): print("もう 1 度開いた印か、出力が在る：開かない"); return 3
    rec = recorded()
    if len(rec) != 18: print("記録の d が 18 個読めない：開かない"); return 3
    head = ["# #930 T1 の本の走り。1 区間 256 点の設定で。事後の読み（合否の根拠にしない）", f"読み方の表 {TABLE}:{TABLE_FILE}", f"台本の commit {c}", f"P0 の出力 SHA-256 {sha(b)}", f"記録の d {PARTS}:{DFILE}"] + [f"SHA-256 {k} {v}" for k, v in shas().items()]
    n, W, _ = read_run(dirs, rec, p, MARK, head, outfile); return 0 if n > 1 else 1


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["--p0"] and len(a) == 3: sys.exit(p0(48, a[1], a[2]))
    if a[:1] == ["--p0-24"] and len(a) == 2: sys.exit(p0(24, a[1], None))
    if a == ["--record"]: r = recorded(); print("記録の d：%d 個、全部が有限で正 %s" % (len(r), all(math.isfinite(v) and v > 0 for v in r.values()))); sys.exit(0 if len(r) == 18 else 1)
    if a[:1] == ["--open"] and len(a) == 8: sys.exit(open_once(a[1], a[2], a[3], a[4:]))
    print(__doc__); sys.exit(2)
