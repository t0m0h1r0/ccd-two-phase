"""#980：波 W（中が重い滴、12 本、256 点。--shu Wh）と、流れに乗せた波 B（2 本、256 点。--shu B）を読む台本 a。値の前に書いた。読みは README.md。
  python yomu_wh.py ROOT --shu Wh|B [--dan 1]                                   値を出さない：札・歩の数・外れの訳だけ（--dan 1 は Wh の段 1 の 4 本）
  python yomu_wh.py ROOT --shu Wh --hiraku --ki KI --y Y --s0 DIR --out F                 開く（許しの行の組の名は 980-Wh-256-dan2）
  python yomu_wh.py ROOT --shu B  --hiraku --ki KI --y Y --p0 DIR --g7yomi 番号 --out F [--w 読みの出力.json …]      開く（980-B-256）
  --kime 番号：流していない・途中の走りが在るまま開く時の P 統括の決め。--aa 番号：Y の crest/step が (あ) の版と違う時の、(あ) と同じ形の 1 本が「合う」の投稿
  --g7yomi 番号：G7 の段 2 を読み終えた投稿。無ければ B は開かない
  --s0 DIR：S0_h_48_1 の走り。使えなければ、同じ親の S0_h_24_1 へ移る（親が違えば --s0 を 2 度書く）
値の前の決め 11 件は P 統括 8191451683（案は 8191437534）。固定の表の「読みの順」とぶつかれば、表が先。
後の決め 3 件（番号 5・8・13。README の「後の決め 3 件」）は、下で「後 5」「後 8」「後 13」と書く。
土台は yomu_wla.py（c4594271 の物。SHA-256 で照らして読み込み、記録の字の読み・当てはめ・曲線の積分・e_n・両端の式を使う）。"""
import sys, os, re, json, math, hashlib, argparse, itertools, subprocess
sys.dont_write_bytecode = True      # 借りる木（--ki）に物を書かない
for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"): os.environ.setdefault(k, "1")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import yomu_wla as A
DODAI = "dee632d022646fa3f641aab8962e3bc9b309294d4c034da75b4b82ce6cdd45b3"
def sha(f): return hashlib.sha256(open(f, "rb").read()).hexdigest()
if sha(A.__file__) != DODAI: raise SystemExit("止まる：土台の yomu_wla.py が、名指した版と違う")
ji, fin, isnum, gyou, tsuzuri, toru, nijou = A.ji, A.fin, A.isnum, A.gyou, A.tsuzuri, A.toru, A.nijou

# ---------- 固定の表の数（値を見て替えない） ----------
HYOU = "f02234a8672d408ecd2569a40c387ce7d24baaec"
KAMI = {"Wh": "design/checks/980_LINES_Wh_256.md", "B": "design/checks/980_LINES_B_256.md"}
HYOU_SHA = {"Wh": "990679831d645f5b8c41eba543db4c34b245b45e0dd876845a51cf4426c2c36c", "B": "37aa935c1e42005f82bfc018f96a0b6ea1965eba562cef18e4ddb389a9f34115"}      # 紙の SHA-256（頭の hyou）
MOTO = {"Wh": "8ac8341019bfb706747d916b5d6772e36c19daa9", "B": "2032a2a4d65e9ddea9ab43a7c0ca9e031ec6ff39"}
G7_SHA = "8c738eb8383bac42355b060465c7cc7af584dbc279668c63300b2e60e5d52bc7"      # P0 の走りの表（980_LINES_G7_256.md、ea294080）
CREST_AA = "ac216ce456f7f2872295358e4b956b1b650b760e"                             # (あ) を流した版の crest/step の木
REPO = HERE                                                                       # Y の中身を引く git の木（試しで替える）
KUMI = {"Wh": "980-Wh-256-dan2", "B": "980-B-256"}; KUMI_DAN1 = "980-Wh-256-dan1"      # 許しの行の組の名（決め 9）。段 1 は、元の表の 5.4 節の 1 で値を開かないので、この台本に開く口は無い
HABA = 1e-10                                                                      # y1 の「同じ」の幅（決め 1、8189024269 の 1）
TEN, T, R, GAM = 256, .375, .26, .1
EPS = {"l": .02, "h": .025}
S_HAJIME = {"l": complex(-3.51323226, 9.73412177), "h": complex(-2.572124, 10.969089)}
SEN_OMEGA = {"l": .035/100, "h": .07/100}; SEN_GENSUI, SEN_A0 = .7/100, 1e-3
ICHI, FUTOI, HOSOI = A.ICHI, A.FUTOI, A.HOSOI
def namae(p, M): return f"W_h_48_{p}" + ("" if M == 480 else f"_{M}")
WH1 = [namae("1", M) for M in HOSOI]
WH = [namae(p, M) for p in "123" for M in HOSOI]
BB = ["B_l_48_1", "B_h_48_1"]
FUTO3 = [namae(p, 480) for p in "123"]
def waru(drop): return EPS[drop]*math.sqrt(8*math.pi*GAM*R)
def toku(name):
    a = name.split("_"); n = int(a[2]); return a[0], a[1], n, a[3], int(a[4]) if len(a) == 5 else FUTOI[n]

# ---------- 版の照らし ----------
SHA17 = list(A.Y_SHA)
SHA_WB = ["design/checks/980_dai/" + f for f in ("wb980.py", "nami_omoi980.py", "kotei_wb980.json")]
KARI = list(A.KI_SHA) + ["design/checks/980_dai/nami_omoi980.py"]
def git(*a):
    r = subprocess.run(["git", "-C", REPO, *a], capture_output=True)
    if r.returncode: raise SystemExit(f"開かない：git {a[0]} が失敗（{a[-1]}）")
    return r.stdout
def han(y, shu, aa=None):
    """流す版 Y の中身。戻り：{道: SHA-256}。紙の欄が合わなければ止まる"""
    if not re.fullmatch("[0-9a-f]{40}", y or ""): raise SystemExit("開かない：--y は 40 桁の commit")
    g = lambda f: git("show", f"{y}:{f}")
    k = json.loads(g("design/checks/980_dai/kotei980.json")); w = json.loads(g("design/checks/980_dai/kotei_wb980.json"))
    ran = lambda j, *p: toru(j, p + ("v",))
    for na, ok in ((f"hyou.{shu} が、この紙の SHA-256", ran(w, "hyou", shu) == HYOU_SHA[shu]), (f"ten.{'W' if shu == 'Wh' else 'B'} が 256", ran(k, "ten", "W" if shu == "Wh" else "B") == TEN), ("ten.V が空でない", bool(ran(k, "ten", "V")))):
        if not ok: raise SystemExit(f"開かない：Y の数のファイル：{na}、でない")
    h = str(ran(k, "hyou_han", shu))
    if not re.fullmatch(r"[0-9a-f]{40}:" + re.escape(KAMI[shu]), h) or hashlib.sha256(git("show", h)).hexdigest() != HYOU_SHA[shu]: raise SystemExit(f"開かない：Y の hyou_han.{shu} が、この紙の版と道でない")
    tree = git("rev-parse", f"{y}:crest/step").decode().strip()
    if tree != CREST_AA and not re.fullmatch(r"\d{6,}", aa or ""): raise SystemExit("開かない：Y の crest/step が (あ) の版と違う。(あ) と同じ形の 1 本が「合う」の投稿（--aa）が要る")
    return {f: hashlib.sha256(g(f)).hexdigest() for f in dict.fromkeys(SHA17 + SHA_WB + KARI)}

# ---------- 木から借りる物：答え ----------
NAMI = {}
def kariru(ki, Y):
    for f in KARI:
        if sha(os.path.join(ki, f)) != Y[f]: raise SystemExit(f"開かない：木の {f} が、流す版 Y と違う")
    sys.path[:0] = [os.path.join(ki, "crest/step"), os.path.join(ki, "design/checks/980_dai")]
    import curve
    A.EVALZ = curve.evalz
def nami(drop):
    if drop not in NAMI:
        if drop == "l": import nami980; NAMI[drop] = nami980.Nami(48, R, .02, 1e-3, 1., .01, GAM, A.SOU, A.SOTO, A.KAI, (.5, .5))
        else: import nami_omoi980; NAMI[drop] = nami_omoi980.NamiO(48, R, .025, 1., 1e-3, .01, GAM, (.5, .5))
    return NAMI[drop]
def a_kyokusen(c, z0, drop): return A.a_kyokusen(c, z0)*A.EPS/EPS[drop]           # 土台の積分は eps = .02 で割る
def a_kotae(t, drop, n=1024):
    th = 2*math.pi*np.arange(n)/n; rho = np.sqrt(R*R + 2*R*nami(drop).zeta(th, t)); return float(np.sum(rho*np.cos(3*(th - A.TH0)))*(2*math.pi/n)/(math.pi*R*EPS[drop]))
def juushin(c, z0):
    """面積の重心 − z0（横、縦）"""
    n = len(c); s = (np.arange(n)[:, None] + (A._g + 1)/2).ravel(); w = np.tile(A._w/2, n); z = A.EVALZ(c, s) - z0; dz = A.EVALZ(c, s, 1)
    S = float(np.sum(w*(z.real*dz.imag - z.imag*dz.real)))/2
    return float(np.sum(w*z.real**2*dz.imag))/(2*S), float(-np.sum(w*z.imag**2*dz.real))/(2*S)
def atehame(y, t, s0):
    """土台の atehame と同じ手順。始めの s だけを引数にする"""
    y, t = np.asarray(y, float), np.asarray(t, float); p = np.array([math.sqrt(.5), -math.sqrt(.5), s0.real, s0.imag])
    if not np.isfinite(y).all(): return None
    for _ in range(60):
        with np.errstate(all="ignore"):
            g, c, s = np.exp(p[2]*t), np.cos(p[3]*t), np.sin(p[3]*t); f = g*(p[0]*c - p[1]*s); h = g*(p[0]*s + p[1]*c); J = np.column_stack([g*c, -g*s, t*f, -t*h])
        if not np.isfinite(J).all(): return None
        try: d = np.linalg.lstsq(J, y - f, rcond=None)[0]
        except np.linalg.LinAlgError: return None
        p = p + d
        if not np.isfinite(p).all() or max(abs(p[2]), abs(p[3])) > 1e3: return None
        if np.abs(d).max() < 1e-12*max(1., np.abs(p).max()): return complex(p[2], p[3])
    return None

# ---------- 走り 1 本 ----------
def atama(name):
    kind, drop, n, p, M = toku(name); nc = 2*n//3; z = A.chuushin(n, p); rL, rH = (1e-3, 1.) if drop == "l" else (1., 1e-3); b = kind == "B"
    return dict(name=name, kind=kind, drop=drop, pos=p, kazu=None, kn=True, U=[1.2, .6] if b else [0., 0.], N=n, Nc=nc, M=M, r=rH/rL, rL=rL, rH=rH, muL=.01, muH=.01, theta=.08, NTH=TEN*nc, WT="mass", WL=rL/(rL + rH), SGM=GAM, R=R, center=[z.real, z.imag], T=T, tau=T/M, force=True, load=True, CQ=.01, DEEP=0)
NAI_OK = {("lines",), ("head",), ("done",)}
def hoka_ran(p):
    """後 5：Wh の、線に使う欄のほかの欄（`E` ほか）か。頭・lines と、正しい走りでも毎歩 Infinity の欄（A.HAJIME_INF）と、名の読めない所は除く"""
    return bool(p) and p[0] not in ("head", "lines") and not A.tsukau(p) and not set(p[:2]) & A.HAJIME_INF
def hashiri(root, name, hiraku=True, Y=None):
    """札：INVALID（番号 1 頭の ten・hyou／2 止まった／3 有限でない数／4 cells／5 設定・版／7 欠け）、FAIL（B の行 2）、NOT RUN（6）、読める"""
    d = os.path.join(root, name); kind, drop, n, pos, M = toku(name); B = kind == "B"; shu = "B" if B else "Wh"; nc = 2*n//3; tau = T/M; L = gyou(d)
    W = {i: [] for i in range(1, 8)}; chui = []; r = dict(name=name, drop=drop, ryou={}, kiroku=bool(L), ari=os.path.exists(os.path.join(d, "log")), hajime={}, sha_chigau=[], y1=None, atama_yomenai=False, settei=False, wake_fail=[], kire_kake=False)
    koware = [(i, l) for i, l, q in L if q is None]; ok = [(i, q) for i, _, q in L if q is not None]; kk = {i: A.michi(l) for i, l in koware}
    # --- 頭
    heads = [(i, q["head"]) for i, q in ok if isinstance(q.get("head"), dict)]; h = heads[0][1] if heads else {}
    r["atama_yomenai"] = bool(ok or koware) and not heads
    for _, hh in heads:
        for k, v in (("ten", TEN), ("hyou", HYOU_SHA[shu])):
            if not A.onaji(hh.get(k), v): W[1].append(f"頭の {k} が" + ("無い" if k not in hh else f"違う（{hh[k]}）" if k == "ten" else "この紙の SHA-256 と違う"))
    W[1][:] = list(dict.fromkeys(W[1]))
    if r["atama_yomenai"]: W[7].append("頭が読めない"); W[1].extend([] if B else ["頭が読めない（ten・hyou を照らせない）"])
    for _, hh in heads:
        w = atama(name); nai = [k for k in w if k not in hh]; chi = [k for k in w if k in hh and not A.onaji(hh[k], w[k])]
        s17 = hh.get("sha256") if isinstance(hh.get("sha256"), dict) else {}; wb = toru(hh, ("notes", "wb980")); wb = wb if isinstance(wb, dict) else {}
        got = {os.path.basename(f): s17.get(os.path.basename(f)) for f in SHA17}; got.update({os.path.basename(f): wb.get(os.path.basename(f)) for f in SHA_WB})
        nai += ["sha " + f for f, v in got.items() if v is None]
        if Y: r["sha_chigau"] += [os.path.basename(f) for f in SHA17 + SHA_WB if got[os.path.basename(f)] not in (None, Y[f])]
        if hh.get("start_sha256") is None: nai.append("start_sha256")
        else: r["hajime"]["atama"] = str(hh["start_sha256"])
        if chi: W[5].append("頭の設定が違う：" + "・".join(chi)); r["settei"] = True
        if nai: W[7].append("頭の欄が無い：" + "・".join(nai))
    r["sha_chigau"] = sorted(set(r["sha_chigau"]))
    if r["sha_chigau"]: W[5].append("版の照らし：台本の SHA が流す版 Y と違う：" + "・".join(r["sha_chigau"]))
    if len(heads) > 1:      # B は P 統括 8190009453 の 1（同じ頭 2 本と同じ lines、間に歩の記録が無い）
        i1, i2 = heads[0][0], heads[-1][0]; ls = [q["lines"] for _, q in ok if "lines" in q]
        same = B and all(x == h for _, x in heads) and all(x == ls[0] for x in ls[1:]) and not any("rec" in q and i1 < i < i2 for i, q in ok)
        if not same: W[7].append(f"頭が {len(heads)} つ在る" + ("（中身か間の記録が違う。P 統括へ）" if B else "")); r["atama_2"] = True
    if heads and ok[0][1].get("head") is not h: W[7].append("頭が始めの行でない")
    # --- 終わり方
    died = [(q["died"], str(q.get("why", ""))) for _, q in ok if "died" in q] + [("？", "壊れた行の中") for i, _ in koware if ("died",) in kk[i][0]]
    done = any(q.get("done") is True for _, q in ok)
    for k, why in died: W[2].append(f"この組で止まった：{name} の歩 {k}（{why[:200]}）")
    recs, juu, kari = {}, [], []
    for i, q in ok:
        if "rec" not in q: continue
        a = q["rec"]; k = a.get("k") if isinstance(a, dict) else None
        if not isinstance(k, int) or isinstance(k, bool): W[7].append(f"行 {i}：歩の番号が読めない"); continue
        kari.append(k); juu.append(k) if k in recs else recs.setdefault(k, a)
        if not B and not died and not done:      # P 統括 8190287283 の丑（Wh にも当てる。README の一覧）
            x = [t for t, y in (("area が有限でない", isnum(a.get("area")) and not fin(a["area"])), ("bad_w が 0 でない", isnum(a.get("bad_w")) and not a["bad_w"] == 0)) if y]
            if x: W[2].append(f"この組で止まった：{name} の歩 {k}（{'・'.join(x)}。died の行を書く前に切れた。log の行 {i}）")
    if juu: W[7].append(f"同じ歩が 2 度：{tsuzuri(set(juu))}")
    if kari != sorted(kari): W[7].append("歩の順が違う")
    if any(k < 0 or k > M for k in recs): W[7].append(f"歩が {M} を越える")
    nai = [k for k in range(M + 1) if k not in recs]
    if nai: W[7].append(f"歩の記録が欠ける：{tsuzuri(nai)}")
    if koware: W[7].append(f"壊れた行 {len(koware)} つ（行 {tsuzuri([i for i, _ in koware])}）")
    amari = [i for i, q in ok if not {"head", "lines", "rec", "resumed", "paused", "done", "died"} & set(q)]
    if amari: W[7].append(f"知らない行：{tsuzuri(amari)}")
    i_done = [i for i, q in ok if q.get("done") is True]
    if i_done and L[-1][0] != i_done[0]: W[7].append("done の後に行が在る")
    # --- 有限でない数
    n3, n5, n7, n8, kire = {}, {}, {}, {}, not done and not died      # kire：done も died も無い（途中で切れた）
    for i, l, q in L:
        for p in A.michi(l)[1]:
            na_ = ".".join(p) or "（欄の名が読めない）"; a = toru(q, ("rec", "k")) if q else None; doko = f"歩 {a}" if a is not None else f"行 {i}" + ("（壊れた行）" if q is None else "")
            if B:      # 線 14・15 の欄は stop の 4 つと bad_w。ほかは全部「ほかの欄」（どちらも行 2）
                (n3 if p[-1:] == ("bad_w",) or p[-2:-1] == ("stop",) else n7).setdefault(na_, []).append(doko)
            elif A.tsukau(p): n3.setdefault(na_, []).append(doko)
            elif kire and hoka_ran(p): n5.setdefault(na_, []).append(doko if a is None else f"{doko}（log の行 {i}）")      # 後 5：NOT RUN にして続け直さない
            elif p[:1] == ("rec",) and p[1:] in A.KIROKU_RAN: n7.setdefault(na_, []).append(doko)
            elif p[1:2] and p[1] in A.HAJIME_INF: r["hajime_inf"] = r.get("hajime_inf", 0) + 1
            else: n8.setdefault(na_, []).append(doko)
    matome = lambda v: "、".join(v[:4]) + (f"…（{len(v)} 個）" if len(v) > 4 else "")
    W[3] += [f"線に使う欄 {k} が有限でない：{matome(v)}" for k, v in n3.items()] + [f"線に使わない欄 {k} が有限でない：{matome(v)}（died の行を書く前に切れた。続け直さない）" for k, v in n5.items()]
    hoka = [f"{'ほかの欄' if B else '記録だけの欄'} {k} が有限でない：{matome(v)}" for k, v in n7.items()]
    if not B: W[7] += hoka; hoka = []
    chui += [f"線にも表の記録にも使わない所の、有限でない数：{k}（{matome(v)}）" for k, v in n8.items()]
    # --- 欄の欠け、cells、停止の線
    kake, kake2, en, koeta, soto, c0, rc, LI = {}, {}, {}, [], [], [], {}, A.teishi(n, tau)
    li = [q["lines"] for _, q in ok if isinstance(q.get("lines"), dict)]
    lines_ok = bool(li) and all(all(isnum(x.get(q)) and fin(x[q]) and abs(x[q]/v - 1) < 1e-9 for q, v in LI.items()) for x in li)
    if not li: W[7].append("lines の行が無い")
    elif not lines_ok: W[7].append("lines が、停止の線の式と違う")
    need = [("area",)] + ([] if B else [("u_rho",)]) + A.KAZU_RAN + [("bad_w",)]      # B も、床の記録 F_B に要る kn.dual_s・kn.dual_e・E_step.visc を含む（後 8。元の表の 3.3・3.4 節「どれも必ず書く」）
    for k, a in sorted(recs.items()):
        for p in need:
            if (k or p in (("area",), ("u_rho",))) and not isnum(toru(a, p)): kake.setdefault(".".join(p), []).append(k)
        if k:
            c = a.get("cells")
            if not (isinstance(c, list) and len(c) == 2): kake.setdefault("cells", []).append(k)
            else: rc[k] = c; c0.append(k) if c != [0, 0] else None
        for q in LI:
            v = toru(a, ("stop", q)); sen = li[0].get(q) if li else None
            if k and isnum(v) and (v > sen if B and isnum(sen) else v > LI[q]*(1 + 1e-9)): koeta.append(f"歩 {k} の {q}")
        if isnum(a.get("bad_w")) and not a["bad_w"] == 0: soto.append(k)
        if B and k and not isnum(a.get("kin_U")): kake2.setdefault("kin_U", []).append(k)      # 元の表が求める kin_U は P0 の物だけ
        if k and all(fin(toru(a, p)) for p in A.KAZU_RAN if p not in (("stop", "curve"), ("stop", "solve"))): en[k] = A.nokori(a, tau)
    chui += [f"札に使わない記録の欄 {p} が欠ける：歩 {tsuzuri(k)}" for p, k in kake2.items()]
    bad_e = [k for k, v in en.items() if not fin(v)] or (sorted(en) if not fin(float(sum(en.values()))) else [])
    if bad_e and not B: W[3].append(f"1 歩の残り e_n が有限でない：歩 {tsuzuri(bad_e)}")
    for p, k in kake.items(): W[7].append(f"欄 {p} が欠ける：歩 {tsuzuri(k)}")
    sen15 = ([f"停止の線を超えた：{'、'.join(koeta[:6])}" + (f"…（{len(koeta)} 個）" if len(koeta) > 6 else "")] if koeta else []) + ([f"外の点（bad_w が 0 でない）：歩 {tsuzuri(soto)}"] if soto else [])
    if not B: W[7] += ["停止の線を超えた・外の点が在るのに died が無い：" + "、".join(sen15)] if sen15 else []
    # --- 状態
    C, cells, ys = {}, {0: [0, 0]}, None; f_nai, f_yo, f_kata, f_ce, f_c1, f_nan, f_cw, f_fugou = [], [], [], [], [], [], [], []
    for k in range(M + 1):
        f = os.path.join(d, f"s_{k:03d}.npz")
        if not os.path.exists(f): f_nai.append(k); continue
        if not hiraku: continue
        try:
            with np.load(f, allow_pickle=False) as q: c, ce, y = np.asarray(q["c1"]), np.asarray(q["cells"]) if "cells" in q else None, np.asarray(q["y1"]) if "y1" in q else None
        except Exception: f_yo.append(k); continue
        if k == 0: r["hajime"]["nakami"] = hashlib.sha256(c.tobytes()).hexdigest(); ys = y
        if y is None: f_kata.append(k)
        elif y.dtype.kind == "f" and not np.isfinite(y).all() and B: f_nan.append(k)
        if c.shape != (nc,) or not np.iscomplexobj(c): f_kata.append(k); continue
        if not np.isfinite(c).all(): f_nan.append(k)
        else: C[k] = c
        if ce is None or ce.shape != (2,) or ce.dtype.kind not in "iu": f_ce.append(k); C.pop(k, None) if B else None; continue
        cells[k] = [int(ce[0]), int(ce[1])]
        if not B and (ce != 0).any(): f_c1.append(k)
        if B and k in rc and rc[k] != cells[k]: f_fugou.append(k)
    r["y1"] = ys
    if f_nan: (W[3]).append(f"状態（s_*.npz）に有限でない数：歩 {tsuzuri(f_nan)}")
    if not B:
        if c0: W[4].append(f"cells が 0 でない：歩 {tsuzuri(c0)}")
        if f_c1: W[4].append(f"状態の cells が 0 でない：歩 {tsuzuri(f_c1)}")
    for t, k in (("状態のファイルが無い", f_nai), ("状態のファイルが読めない", f_yo), ("c1 の形が違うか y1 が無い", f_kata), ("状態に cells が無い・整数でない", f_ce), ("記録の cells と状態の cells が違う", f_fugou)):
        if k: W[7].append(f"{t}：歩 {tsuzuri(k)}")
    if len(set(r["hajime"].values())) > 1: W[5].append("始めの状態が違う：s_000 の曲線が、頭の start_sha256 と合わない"); r["settei"] = True
    if not done and not died: W[6].append("記録が無い" if not L else f"done も died も無い（歩の記録 {len(recs)} / {M + 1}" + ("、paused で終わる" if ok and "paused" in ok[-1][1] else "") + "）")
    # --- a(t)（中心：B は X0 + U t_j - cells/N。cells はその歩の状態の数）
    z0 = A.chuushin(n, pos); a16, zure = [None]*16, [None]*16
    if hiraku:
        for j in range(16):
            k = M*j//15
            if k not in C or (B and k not in cells): continue
            z = z0 + (complex(1.2, .6)*(j/40) - complex(*cells[k])/n if B else 0)
            a16[j] = a_kyokusen(C[k], z, drop)
            if B: zure[j] = list(juushin(C[k], z))
        x = [j for j, v in enumerate(a16) if v is not None and not fin(v)]
        if x: W[3].append(f"a(t_j) が有限でない：j = {tsuzuri(x)}"); a16 = [None if j in x else v for j, v in enumerate(a16)]
    # --- 札
    r["chigai"] = list(W[5])
    if B:      # 表の「読みの順」が先：died か有限でない数（どの欄でも）が在れば、欠け・壊れた行・版や設定の違いが在っても FAIL。INVALID が先になるのは頭の ten・hyou だけ（決め 2・3・6・7）
        r["sen15"] = sen15; kuichigai = (["記録の cells と状態の cells が違う"] if f_fugou else []) + (["lines が、停止の線の式と違う"] if li and not lines_ok else [])
        kake8 = bool(kake or f_ce or recs and not li)      # 後 8：書いてある歩に、表が求める欄が無い（切れて歩が無い事は数えない）
        if W[1] and heads: fuda, ban = "INVALID", 1
        elif died or W[3] or hoka: fuda, ban = "FAIL", 2
        elif kuichigai: fuda, ban = "INVALID", 7      # 決め 7。途中で切れた走りでも
        elif done and W[7] or kake8 or r["atama_yomenai"] or r.get("atama_2"): fuda, ban = "INVALID", 7; r["kire_kake"] = kire and kake8
        elif W[5]: fuda, ban = "INVALID", 5
        elif sen15: fuda, ban = "FAIL", 2
        elif not done: fuda, ban = "NOT RUN", 6
        else: fuda, ban = "読める", None
        r["wake"] = list(dict.fromkeys(W[1] + W[2] + W[3] + hoka + sen15 + W[5] + (W[7] if fuda in ("FAIL", "INVALID") or done else []) + W[6]))
    else:
        ban = next((i for i in range(1, 8) if W[i]), None); fuda = "読める" if ban is None else "NOT RUN" if ban == 6 else "INVALID"
        r["wake"] = [w for i in (range(1, 8) if done or died else (1, 2, 3, 4, 5, 6)) for w in W[i]]
    r.update(fuda=fuda, ban=ban, chui=chui, aruita=len([k for k in recs if k]))
    if not hiraku: return r
    o = r["ryou"]; o["a"] = a16
    e = [v for k, v in sorted(en.items()) if 1 <= k <= M] if not bad_e else [v for k, v in sorted(en.items()) if 1 <= k <= M and fin(v)]
    o["e_kazu"] = len(e); o["e_wa"] = math.fsum(e) if e and fin(float(sum(e))) else (0. if not e else None)
    ar = [recs[k]["area"] for k in sorted(recs) if isnum(recs[k].get("area"))]
    o["menseki"] = max(abs(x/ar[0] - 1) for x in ar) if 0 in recs and len(ar) == len(recs) and ar[0] and all(map(fin, ar)) else None
    if B:
        o["juushin_zure"] = zure; o["cells_owari"] = cells.get(M); seq = [cells[k] for k in sorted(cells)]; o["home_kai"] = sum(a != b for a, b in zip(seq, seq[1:]))
    return r

# ---------- 床の S0 と P0 ----------
S0_JUN = ("S0_h_48_1", "S0_h_24_1")      # この順（8189479882）
def yomu_s0(d):
    """床の S0 を選ぶ。d：走りの道か、その並び。戻り：(名, 時刻 .375 までの |u|_rho の最大, 使えなかった走りと訳の並び)。
    後 13：died か歩の欠けが在る走りは、時刻 .375 の後でも使わず、次の S0 へ（48 だけを渡した時は、同じ親の 24）。1 本も使えなければ止まる"""
    ds = [d] if isinstance(d, str) else [x for x in d or [] if x]; na = {os.path.basename(os.path.normpath(x)): x for x in ds}
    if not na or set(na) - set(S0_JUN) or len(na) != len(ds): raise SystemExit(f"開かない：床の S0 の走り {'・'.join(na) or '（渡されていない）'}：S0_h_48_1 か S0_h_24_1 を --s0 で渡す（S0_l で代えない）")
    if S0_JUN[0] in na: na.setdefault(S0_JUN[1], os.path.join(os.path.dirname(os.path.normpath(na[S0_JUN[0]])), S0_JUN[1]))
    dame = []
    for name in [x for x in S0_JUN if x in na]:
        v, wake = s0_1(na[name], name, dame)
        if v is not None: return name, v, dame
        dame.append(f"{name}：{wake}")
    raise SystemExit("開かない：床の S0 の走りが 1 本も使えない：" + "／".join(dame))
def s0_1(d, name, dame):
    """S0 の 1 本。戻り：(最大, None) か (None, 使えない訳)。頭が無い・違う、同じ歩が 2 度の時は、次へ移らずに止まる"""
    def tomeru(t): raise SystemExit(f"開かない：床の S0 の走り {name}：{t}" + (f"（先の走りも使えない：{'／'.join(dame)}）" if dame else ""))
    n = int(name.split("_")[2]); L = gyou(d); ok = [q for _, _, q in L if q is not None]; h = next((q["head"] for q in ok if isinstance(q.get("head"), dict)), None)
    if h is None: tomeru("頭が無い")
    nc = 2*n//3; tau = 1.8/n**2; K = round(T/tau)
    w = dict(atama("W_h_48_1"), name=name, kind="S0", N=n, Nc=nc, M=round(1/tau), NTH=64*nc, center=[.5, .5], T=1., tau=tau, force=False, load=False, ten=64, hyou=A.SM_SHA); chi = [k for k in w if not A.onaji(h.get(k), w[k])]
    if chi: tomeru("頭が違う：" + "・".join(chi))
    u, M = {}, w["M"]
    for q in ok:
        a = q.get("rec")
        if isinstance(a, dict) and isinstance(a.get("k"), int):
            if a["k"] in u: tomeru(f"歩 {a['k']} が 2 度")
            u[a["k"]] = a.get("u_rho")
    if any("died" in q for q in ok) or any(q is None and ("died",) in A.michi(l)[0] for _, l, q in L): return None, "止まった（died が在る）"
    if sorted(u) != list(range(M + 1)): return None, f"歩が欠ける（{len(u)} / {M + 1}。時刻 .375 は歩 {K}）"
    x = [k for k, v in u.items() if not fin(v)]
    if x: return None, f"歩 {tsuzuri(x)} の u_rho が読めない"
    if not any(q.get("done") is True for q in ok): return None, "済んでいない（done が無い）"
    return max(u[k] for k in range(K + 1)), None
def yomu_p0(root, drop):
    """P0_{drop}_36_1 の、時刻 .375（歩 270）までの √(2 kin_U) の最大。読めなければ (None, 訳)"""
    name = f"P0_{drop}_36_1"; L = gyou(os.path.join(root, name)); ok = [q for _, _, q in L if q is not None]; h = next((q["head"] for q in ok if isinstance(q.get("head"), dict)), None)
    if h is None: return None, f"{name} の頭が無い"
    w = dict(name=name, drop=drop, N=36, M=720, T=1., ten=TEN, hyou=G7_SHA); chi = [k for k in w if not A.onaji(h.get(k), w[k])]
    if chi: return None, f"{name} の頭が違う：" + "・".join(chi)
    if any("died" in q for q in ok): return None, f"{name} に died が在る"
    u = {a["k"]: a.get("kin_U") for q in ok for a in [q.get("rec")] if isinstance(a, dict) and isinstance(a.get("k"), int) and a["k"] <= 270}
    if sorted(u) != list(range(271)) or not all(fin(v) and v >= 0 for v in u.values()): return None, f"{name} の歩 0〜270 の kin_U がそろわない"
    return math.sqrt(2*max(u.values())), name

# ---------- 中断の際の珍しい形（P 統括 8191212943）：実の走りに在れば、開かずに走りの名と形の名だけを P へ ----------
def katachi(root, name):
    """log の字だけを見る。終わった走りの壊れた行も含む（決め 10）。戻り：(形の名の並び, 候補の訳の並び)"""
    f = os.path.join(root, name, "log"); L = gyou(os.path.join(root, name)); B = name.startswith("B_"); o = []
    if not os.path.exists(f): return o, []
    s = open(f, "rb").read(); ok = [(i, q) for i, _, q in L if q is not None]; heads = [(i, q["head"]) for i, q in ok if isinstance(q.get("head"), dict)]; owari = any("died" in q or q.get("done") is True for _, q in ok)
    if not L: o.append("log が空")
    elif not s.endswith(b"\n"): o.append("改行の無い書きかけの行")
    if any(q is None for _, _, q in L): o.append("壊れた行")
    if L and not heads: o.append("頭が無いか読めない")
    elif heads and ok[0][1].get("head") is not heads[0][1]: o.append("頭が始めの行でない")
    if len(heads) > 1:      # B の「同じ頭 2 本・同じ lines・間に歩の記録が無い」は 8190009453 の 1 で決まった形
        ls = [q["lines"] for _, q in ok if "lines" in q]
        if not (B and all(h == heads[0][1] for _, h in heads) and all(x == ls[0] for x in ls) and not any("rec" in q and heads[0][0] < i < heads[-1][0] for i, q in ok)): o.append("頭の重なり")
    rs = [q["rec"] for _, q in ok if isinstance(q.get("rec"), dict)]
    n5 = not B and not owari and any(hoka_ran(p) for _, l, _ in L for p in A.michi(l)[1])      # 後 5
    if n5 or not owari and any(isnum(a.get("area")) and not fin(a["area"]) or isnum(a.get("bad_w")) and a["bad_w"] != 0 for a in rs): o.append("died の行の前に切れた形")
    m = (["died が在る"] if any("died" in q for _, q in ok) or any(q is None and ("died",) in A.michi(l)[0] for _, l, q in L) else []) + (["有限でない数が在る（log）"] if n5 or any((A.michi(l)[1] if B else [p for p in A.michi(l)[1] if A.tsukau(p)]) for _, l, _ in L) else [])
    return o, m
def kouho(root, na):
    """(珍しい形の行, 候補の行)。候補の語は、B が「未達」、W が「判定不能」（決め 10）"""
    x = {m: katachi(root, m) for m in na}
    return [f"{m}：{'・'.join(k)}" for m, (k, _) in x.items() if k], [f"{m}：「{'未達' if m.startswith('B_') else '判定不能'}」の候補（{'・'.join(c)}）" for m, (_, c) in x.items() if c]

# ---------- 組の照らし ----------
def hajime_wakare(Q):
    """Wh：同じ位置の 4 本の、始めの曲線（SHA-256 の一致）と始めの速度 y1（SHA-256 が同じか、max|差|/max(max|y1|, 1) が HABA 以下）。決め 1。
    戻り：違いの訳の並び、対の表、外れた位置の並び"""
    o, tsui, soto = [], [], []
    for p in "123":
        ms = [namae(p, M) for M in HOSOI if namae(p, M) in Q]
        v = {x for m in ms for x in Q[m]["hajime"].values()}
        if len(v) > 1: soto.append(p); o.append(f"始めの状態の SHA が、位置 {p} の中で違う：" + "／".join(f"{x}：{'、'.join(m for m in ms if x in Q[m]['hajime'].values())}" for x in sorted(v)))
        for a, b in itertools.combinations([m for m in ms if Q[m]["y1"] is not None], 2):
            x, y = Q[a]["y1"], Q[b]["y1"]; same = x.shape == y.shape and x.tobytes() == y.tobytes(); d = None
            if x.shape == y.shape:
                with np.errstate(all="ignore"): d = 0. if same else float(np.max(np.abs(x - y), initial=0.)/max(np.max(np.abs(x), initial=0.), np.max(np.abs(y), initial=0.), 1.))
            yes = same or (d is not None and d <= HABA); tsui.append(dict(a=a, b=b, sa=d, sha_onaji=same, onaji=yes))
            if not yes: soto.append(p); o.append(f"始めの速度 y1 が違う：{a} と {b}、差 {ji(d, '.3e') if d is not None else '長さが違う'}")
    return o, tsui, sorted(set(soto))
def ichi_invalid(Q, soto):
    """外れた位置の走りを全部 INVALID にした写し。log が空の走りも（決め 5 の「子」）。log の無い（流していない）走りは NOT RUN のまま"""
    Q = {m: dict(q) for m, q in Q.items()}
    for m in [namae(p, M) for p in soto for M in HOSOI]:
        q = Q[m]
        if not q["ari"]: continue
        q.update(fuda="INVALID", ban=5 if q["ban"] is None or q["ban"] > 5 else q["ban"], wake=q["wake"] + ["始めの曲線か y1 が、同じ位置の中で違う（この位置の走りは全部 INVALID）"])
    return Q
def tsukenai(Q, hj=()):
    """組の語を付けない訳"""
    o = []
    x = [m for m, q in Q.items() if q["sha_chigau"]]
    if x: o.append("版の照らし：頭の台本の SHA が流す版 Y と違う走りが在る（" + "、".join(x) + "）")
    x = [m for m, q in Q.items() if q["settei"]]
    if x: o.append("頭の設定か始めの状態が違う走りが在る（" + "、".join(x) + "）")
    x = [m for m, q in Q.items() if q.get("atama_2") and m.startswith("B_")]
    if x: o.append("中身の違う頭 2 本（" + "、".join(x) + "）")
    x = [m for m, q in Q.items() if m.startswith("B_") and q["atama_yomenai"] and q["fuda"] != "FAIL"]
    if x: o.append("頭が読めない走りが在る（died 無し：" + "、".join(x) + "。8190009453 の 3）")
    return o + list(hj)
def kumi_go(FA, w, hoka):
    """表が先：FAIL が 1 つでも在れば未達（付けない訳がほかの走りに在っても）。次に、付けない訳が在れば付けない"""
    return "未達" if FA else f"付けない（{'。'.join(w)}。P 統括へ）" if w else hoka
def narabe(Q, FA, w):
    """必ず並べる：頭の違う走りと、FAIL と付けない訳が両方在る時の訳"""
    x = [m for m, q in Q.items() if q["ban"] == 1]
    return (["頭の ten・hyou が違うか、照らせない走り（P 統括へ）：" + "、".join(x)] if x else []) + ([f"FAIL が在るので、表の字のとおり未達。ほかに、語を付けない訳が在る（P 統括へ）：{'。'.join(w)}"] if FA and w else [])

def kazu_(Q, drop, m, t):
    """1 本の、答えとの比べと当てはめ"""
    g = dict(fuda=Q[m]["fuda"], ban=Q[m]["ban"], wake=Q[m]["wake"], chui=Q[m]["chui"], chigai=Q[m]["chigai"], aruita=Q[m]["aruita"], **Q[m]["ryou"]); a = g.get("a", [None]*16); g["mi"] = mi = all(x is not None for x in a)
    return g, a, mi
def atehame_(g, a, mi, aa, s_k, drop):
    s = atehame(a[1:], (np.arange(16)/40)[1:], S_HAJIME[drop]) if mi else None; g["s"] = None if s is None else [s.real, s.imag]
    g["omega"], g["gensui"] = (abs(s.imag/s_k.imag - 1), abs(s.real/s_k.real - 1)) if s is not None and s_k is not None else (None, None)
    g["atehame"] = "収束" if g["omega"] is not None else "収束しない" if mi else "無い"
    soto = [f"{j}（{100*g[k]:.4g} %）" for j, k, l in (("角振動数の外れ", "omega", SEN_OMEGA[drop]), ("減衰率の外れ", "gensui", SEN_GENSUI)) if g[k] is not None and not g[k] <= l]
    g["naigai"] = None if g["omega"] is None else "外" if soto else "内"; return soto

def kotae(drop):
    t = np.arange(16)/40; return np.array([a_kotae(x, drop) for x in t])

def hantei_wh(Q, s0, aa=None):
    hj, tsui, soto_ichi = hajime_wakare({m: Q[m] for m in WH}); Q = ichi_invalid({m: Q[m] for m in WH}, soto_ichi); t = np.arange(16)/40; aa = kotae("h") if aa is None else np.asarray(aa, float); s_k = atehame(aa[1:], t[1:], S_HAJIME["h"])
    D, FA, INV, NOT, YOM, CH = {}, [], [], [], [], []
    ireru = lambda f, x: (INV if f == "INVALID" else NOT).append(x)
    o = dict(shu="Wh", hyou=[MOTO["Wh"], HYOU], a_kotae=aa.tolist(), s_kotae=None if s_k is None else [s_k.real, s_k.imag], hashiri=D, tani={}, yuka={})
    o["y1_tsui"], o["hazureta_ichi"] = tsui, soto_ichi
    for m in WH:
        g, a, mi = kazu_(Q, "h", m, t); D[m] = g
        if g["fuda"] != "読める": ireru(g["fuda"], m)
        x = [y for y in a if y is not None]; g["fugou_kawaru"] = (min(x) < 0 < max(x)) if mi else None; g["a0_hazure"] = abs(a[0] - aa[0]) if a[0] is not None else None
        g["gyou2"] = g2 = (["a(t) の符号が 1 度も替わらない"] if g["fugou_kawaru"] is False else []) + (["a(0) が a_答(0) から 1e-3 より外れる"] if g["a0_hazure"] is not None and g["a0_hazure"] > SEN_A0 else [])
        if g["fuda"] == "読める" and g2: YOM.append(f"{m}：試しにならない（{'・'.join(g2)}）")
        g["E"] = nijou(np.array(a[1:]) - aa[1:])/nijou(aa[1:]) if mi else None
        if m in FUTO3:
            soto = atehame_(g, a, mi, aa, s_k, "h")
            if g["fuda"] == "読める" and g["atehame"] == "収束しない": YOM.append(f"{m}：当てはめが収束しない（読めない）")
            g["sen11"] = g["fuda"] if g["fuda"] != "読める" else "試しにならない" if g2 else "読めない" if g["omega"] is None else "FAIL" if soto else "内"
            if g["sen11"] == "FAIL": FA.append(f"線 11 の外：{m} の" + "・".join(soto))
            elif soto: CH.append(f"{m} は {g['sen11']} だが、読めた量は線 11 の外：" + "・".join(soto))
    W_ = waru("h")
    for p in "123":
        na4 = [namae(p, M) for M in HOSOI]; al = [np.array(D[m]["a"][1:]) if D[m]["mi"] else None for m in na4]; yo = [Q[m]["fuda"] == "読める" for m in na4]
        De = [nijou(al[i] - al[i + 1]) if al[i] is not None and al[i + 1] is not None else None for i in range(3)]; Fs = []
        for m, M in zip(na4, HOSOI):
            v = D[m].get("e_wa"); Fs.append(None if v is None or "e_kazu" not in D[m] else (v + 10*s0[1])/W_); D[m].update(F_a=Fs[-1], F_a_zenbu=D[m].get("e_kazu") == M, F_a_nokori=None if v is None else v/W_)
        F = max([f for f, y in zip(Fs, yo) if y and f is not None], default=None); F2 = max([f for f in Fs if f is not None], default=None)
        o["yuka"][p] = dict(F=F, F_yometa_zenbu=F2, F_a=dict(zip(na4, Fs)), S0_bun=10*s0[1]/W_, Delta=De)
        for i in (0, 1):
            m3 = na4[i:i + 3]; f3 = [Q[m]["fuda"] for m in m3]; a1, a2 = De[i], De[i + 1]; g = dict(ichi=p, hi=f"Delta{i + 1}/Delta{i + 2}", A=a1, B=a2, hi_no_kazu=a1/a2 if a1 is not None and a2 else None); o["tani"][f"{p}:{i + 1}"] = g; f = F if F is not None else F2
            if a1 is not None and a2 is not None and f is not None:
                g["ryoutan"], g["shita"], g["ue"] = A.ryoutan(a1, a2, f); g["waru_mae"] = [a1 - 2*f, a2 + 2*f, a1 + 2*f, a2 - 2*f]; g["F"] = f
                if F2 != f and A.ryoutan(a1, a2, F2)[0] != g["ryoutan"]: g["yuka_de_kawaru"] = [[f, g["ryoutan"]], [F2, A.ryoutan(a1, a2, F2)[0]]]; g["yuka_hashiri"] = [m for m, v, y in zip(na4, Fs, yo) if not y and v is not None and v > f]
            else: g["ryoutan"] = None
            g["go"] = "INVALID" if "INVALID" in f3 else "NOT RUN" if "NOT RUN" in f3 else "付けない" if "yuka_de_kawaru" in g else g["ryoutan"]
            x = f"位置 {p} の {g['hi']}"
            if g["go"] == "未達": FA.append(f"線 10t の外：{x}（{', '.join(m3)}）。格子 48 で、時間 2 次と合わない")
            elif g["go"] == "間": YOM.append(f"線 10t が「間」：{x}。次数は読めない")
            elif g["go"] == "付けない": YOM.append(f"{x}：読めない走り（{'、'.join(g['yuka_hashiri'])}）の床を入れると語が替わる（{g['yuka_de_kawaru']}）。合格に数えない（判定不能）。P 統括へ")
            elif g["go"] in ("INVALID", "NOT RUN"):
                ireru(g["go"], x)
                if g["ryoutan"] == "未達": CH.append(f"{x} は {g['go']} だが、読めた量は線 10t の外")
            if any(D[m]["gyou2"] for m in m3): CH.append(f"{x}（語は「{g['go']}」）は、行 2（試しにならない）の走りを使っている")
    w = tsukenai(Q, hj); CH[:0] = narabe(Q, FA, w); o.update(FAIL=FA, INVALID=INV, NOT_RUN=NOT, yomenai=YOM, chui=CH, tsukenai=w, S0=dict(hashiri=s0[0], saidai=s0[1], tsukaenai=list(s0[2]) if len(s0) > 2 else []))
    o["kumi"] = kumi_go(FA, w, "判定不能" if INV or NOT or YOM else "線の内"); o["G4"] = kumi_go(FA, w, "判定不能")
    o["i"] = kumi_go(FA, w, "付けない（軽い滴の 14 本の読みと合わせて 1 つ。P 統括が合わせ、V 検証が照らす）")      # 決め 11
    return o

def hantei_b(Q, aa=None, p0=None, waku=None):
    """aa：{drop: a_答 の 16 点}（試し）。p0：{drop: (最大か None, 名か訳)}。waku：W の読みの出力の hashiri"""
    t = np.arange(16)/40; D, FA, INV, NOT, YOM, CH = {}, [], [], [], [], []
    o = dict(shu="B", hyou=[MOTO["B"], HYOU], hashiri=D)
    for m in BB:
        d = m.split("_")[1]; ak = kotae(d) if aa is None else np.asarray(aa[d], float); s_k = atehame(ak[1:], t[1:], S_HAJIME[d])
        g, a, mi = kazu_(Q, d, m, t); D[m] = g; g["a_kotae"] = ak.tolist(); g["s_kotae"] = None if s_k is None else [s_k.real, s_k.imag]
        x = [y for y in a if y is not None]; g["fugou_kawaru"] = (min(x) < 0 < max(x)) if mi else None
        g["E"] = nijou(np.array(a[1:]) - ak[1:])/nijou(ak[1:]) if mi else None
        soto = atehame_(g, a, mi, ak, s_k, d)
        if g["fuda"] == "FAIL": go = "FAIL"; FA.append(f"行 2（この組で壊れた）：{m}：" + "／".join(g["wake"][:3]) + (f"。版・設定の違い：{'・'.join(g['chigai'])}（P 統括へ）" if g["chigai"] else ""))
        elif g["fuda"] != "読める": go = g["fuda"]; (INV if go == "INVALID" else NOT).append(m)
        elif g["fugou_kawaru"] is False: go = "試しにならない"; YOM.append(f"{m}：a(t) の符号が 1 度も替わらない")
        elif g["omega"] is None: go = "読めない"; YOM.append(f"{m}：当てはめが収束しない（行 8。線 14 は当てない）")
        elif soto: go = "FAIL"; FA.append(f"線 14 の外（行 5）：{m} の" + "・".join(soto))
        else: go = "線の内"
        if go != "FAIL" and soto: CH.append(f"{m} は {go} だが、読めた量は線 14 の外：" + "・".join(soto))
        if go != "FAIL" and Q[m]["sen15"]: CH.append(f"{m} は {go} だが、線 15 の外の記録が在る：" + "、".join(Q[m]["sen15"]))
        g["go"] = go
        v = (p0 or {}).get(d, (None, "渡されていない")); g["F_B_nokori"] = None if g.get("e_wa") is None else g["e_wa"]/waru(d); g["F_B_zenbu"] = g.get("e_kazu") == 480
        g["F_B_P0"] = None if v[0] is None else 10*v[0]/waru(d); g["P0"] = v[1]
        w = (waku or {}).get(m.replace("B_", "W_"))
        if w and mi and w.get("a") and all(y is not None for y in w["a"]):
            g["W_sa"] = dict(a_rms=nijou(np.array(a) - np.array(w["a"])), omega=None if not (g["s"] and w.get("s")) else g["s"][1] - w["s"][1], gensui=None if not (g["s"] and w.get("s")) else g["s"][0] - w["s"][0])
    w = tsukenai(Q); CH[:0] = narabe({m: Q[m] for m in BB}, FA, w); o.update(FAIL=FA, INVALID=INV, NOT_RUN=NOT, yomenai=YOM, chui=CH, tsukenai=w)
    o["kumi"] = kumi_go(FA, w, "判定不能" if INV or NOT or YOM else "2 本は線の内")
    o["G7"] = kumi_go(FA, w, "付けない（P の 14 本の読みと合わせて 16 本で 1 つ。P 統括が合わせ、V 検証が照らす）")      # 決め 11
    o["hassan"] = "行 2 の「発散」は、表に定めが無いので見ていない（見た物：died、有限でない数、停止の線の超え、外の点）"      # 決め 7
    return o

# ---------- 出し ----------
def kai(y, names, shu):
    """流す前に数えた χ（Y の w_chi980.json の写し。走りの値ではない）"""
    try: j = json.loads(git("show", f"{y}:design/checks/980_dai/w_chi980.json"))
    except (SystemExit, ValueError): return []
    return [dict(name=q["name"], eps=q["eps"], **q["chi"]) for q in j if q["name"] in names and q["eps"] == EPS[q["name"].split("_")[1]] and isinstance(q.get("chi"), dict)]
def hyouji(o):
    p = print; D = o["hashiri"]; B = o["shu"] == "B"; p("版：元の表 {}、この紙（固定の表）{}".format(*o["hyou"]) + f"、流す版 Y {o.get('Y')}")
    if o.get("S0"): p(f"床の S0：{o['S0']['hashiri']}（64 点の走り）、|u|_rho の最大 {o['S0']['saidai']:.3e}" + "".join(f"\n使わなかった床の S0：{x}" for x in o["S0"]["tsukaenai"]))
    p("\n| 走り | 札 | 歩 | E | 角振動数の外れ % | 減衰率の外れ % | 語・線 11 | 面積の外れ | 床の残りの和の分 |\n" + "| --- "*9 + "|")
    pc = lambda g, k: ji(None if g.get(k) is None else 100*g[k])
    for m, g in D.items(): p(f"| {m} | {g['fuda']} | {g['aruita']}/{toku(m)[4]} | {ji(g['E'])} | {pc(g, 'omega')} | {pc(g, 'gensui')} | {g.get('go', g.get('sen11', '当てない'))} | {ji(g.get('menseki'))} | {ji(g.get('F_B_nokori' if B else 'F_a_nokori'))}{'' if g.get('F_B_zenbu' if B else 'F_a_zenbu', True) else '（途中まで）'} |")
    for q in o.get("kai", []): p("χ（流す前の数え）{name}（ε = {eps}）：A {ari}、B {nokosu}、C {nashi}".format(**q))
    if not B:
        p("曲線が波を表す誤差は 1.5e-6（格子 48。軽い滴の前の波の数で、重い滴では測っていない）")
        for k, v in o["yuka"].items(): p(f"位置 {k}：Delta " + "・".join(ji(x) for x in v["Delta"]) + f"、床 F {ji(v['F'])}、F_a の 2 つの分：残りの和 " + "・".join(ji(D[m]["F_a_nokori"]) for m in v["F_a"]) + f"、S0 の 10 倍 {ji(v['S0_bun'])}")
        p("\n| 位置 | 比 | Delta_i | Delta_i+1 | 比の値 | 床 F | 合格の端 | 未達の端 | 語 | 読めた量 |\n" + "| --- "*10 + "|")
        for g in o["tani"].values(): p(f"| {g['ichi']} | {g['hi']} | {ji(g['A'])} | {ji(g['B'])} | {ji(g['hi_no_kazu'])} | {ji(g.get('F'))} | {ji(g.get('shita'))} | {ji(g.get('ue'))} | {g['go']} | {g['ryoutan'] or '無い'} |")
    else:
        for m, g in D.items():
            z = g.get("juushin_zure") or []
            p(f"{m}：床の記録 F_B の 2 つの分：残り {ji(g.get('F_B_nokori'))}、P0 の分 " + (f"{g['F_B_P0']:.3e}（{g['P0']} の格子 36 の値で代えた" + ("。密度が 1000 倍の走りの数で代えた" if g["name_drop"] == "h" else "") + "）" if g.get("F_B_P0") is not None else f"は無い（{g.get('P0')}）"))
            p(f"{m}：cells の終わり {g.get('cells_owari')}、home の回数 {g.get('home_kai')}")
            p(f"{m}：重心 − (X0 + Ut − cells/N)（横, 縦）の 16 時刻：" + " ".join("無い" if v is None else f"({v[0]:.3e}, {v[1]:.3e})" for v in z))
            if g.get("W_sa"): p(f"{m}：W との差：a の 2 乗平均の根 {ji(g['W_sa']['a_rms'])}、角振動数の差 {ji(g['W_sa']['omega'])}、減衰率の差 {ji(g['W_sa']['gensui'])}")
    for x in o.get("y1_tsui", []): p(f"y1 の対：{x['a']} と {x['b']}：SHA-256 {'同じ' if x['sha_onaji'] else '違う'}、差 {ji(x['sa'], '.3e')}、{'同じ' if x['onaji'] else '違う'}")
    for m, g in D.items():
        for w in g["wake"] + g.get("gyou2", []): p(f"- {m}：{w}")
        for w in g["chui"][:8]: p(f"- （記録）{m}：{w}")
    for k, t in (("FAIL", "FAIL"), ("INVALID", "INVALID"), ("NOT_RUN", "NOT RUN"), ("yomenai", "読めない"), ("chui", "必ず並べる"), ("tsukenai", "語を付けない訳")):
        for x in o[k]: p(f"【{t}】{x}")
    if B:
        p(f"\nB の 2 本：{o['kumi']}\nG7：{o['G7']}\n{o['hassan']}")
        p("結果には、元の表の 4.4 節の 1〜8 と、256 点の紙の 2 節の足し、固有の形の速度の食い違い 1.0e-5 の 1 行（中が重い滴）を添える。dw_L・dw_H は書かない。1 人の読み（台本 a）で、もう 1 本と合うまで語にしない")
    else:
        p(f"\n中が重い滴の 12 本：{o['kumi']}\n(イ)：{o['i']}　G4：{o['G4']}　項目 16：この台本では動かさない")
        if o["kumi"] == "線の内": p("書いてよい文：中が重い滴の 12 本は線の内。格子 48 で時間 2 次と合い、答えに届いた。空間の次数は、この格子の幅では読めない")
        p("結果には、元の表の 4.4 節と、256 点の紙の 2 節の足し、固有の形の速度の食い違い 1.0e-5 の 1 行を添える。1 人の読み（台本 a）で、もう 1 本と合うまで語にしない")

def main(a=None, nmon=None):
    P = argparse.ArgumentParser(); P.add_argument("root"); P.add_argument("--shu", choices=("Wh", "B"), required=True); P.add_argument("--dan", type=int, choices=(1,)); P.add_argument("--hiraku", action="store_true")
    for k in ("ki", "y", "p0", "g7yomi", "kime", "aa", "out"): P.add_argument("--" + k)
    for k in ("w", "s0"): P.add_argument("--" + k, action="append", default=[])
    a = P.parse_args(a); B = a.shu == "B"
    if a.dan and (B or a.hiraku): raise SystemExit("開かない：--dan 1 は Wh の、値を出さない読みだけ（元の表の 5.4 節の 1：段 1 の後は a・Delta・外れを開かない。別に読むと決まれば、組の名は " + KUMI_DAN1 + "）")
    na = BB if B else WH1 if a.dan else WH
    yo = [x for x in sorted(os.listdir(a.root)) if x.startswith("B_" if B else "W_h_") and x not in (BB if B else WH)]
    if yo: print("数えない置き場（組の名でない）：" + "、".join(yo))
    Q = {m: hashiri(a.root, m, False) for m in na}
    katachi_, kouho_ = kouho(a.root, na)
    for w in kouho_: print(w)
    if not a.hiraku:
        for m, q in Q.items(): print(f"{m}：{q['fuda']}（歩 {q['aruita']}/{toku(m)[4]}）" + "".join("\n  - " + w for w in q["wake"]))
        if not B:
            for w in hajime_wakare(Q)[0]: print(w)
        for w in katachi_: print("中断の際の珍しい形（開かずに P 統括へ）：" + w)
        print("値は開いていない"); return 0
    for k in ("ki", "y", "out") + (("p0",) if B else ("s0",)):
        if not getattr(a, k): raise SystemExit(f"開かない：--{k} が要る")
    if B and not re.fullmatch(r"\d{6,}", a.g7yomi or ""): raise SystemExit("開かない：B は、G7 の段 2 を読み終えた後にだけ開く（8191451683 の 8）。その読みの投稿の番号を --g7yomi で渡す")
    if B and not os.path.isdir(a.p0): raise SystemExit("開かない：--p0 の置き場（P0_*_36_1 の親）が無い。「床なし」と書いて開く口は無い（8191451683 の 8）")
    if katachi_: raise SystemExit("開かない：中断の際の珍しい形が在る走りが在る。走りの名と形の名を P 統括へ（8191212943）：" + "／".join(katachi_) + ("。" + "／".join(kouho_) if kouho_ else ""))
    mada = [m for m in na if Q[m]["fuda"] == "NOT RUN" or Q[m]["kire_kake"]]      # 後 8 で札が INVALID に替わった、途中で切れた B も、番号が無ければ開かない
    if mada and not re.fullmatch(r"\d{6,}", a.kime or ""): raise SystemExit("開かない：終わっていない走りが在る（" + "、".join(mada) + "）。P 統括が止めると決めた後なら --kime 番号")
    if nmon is None: sys.path.insert(0, os.path.abspath(os.path.join(HERE, "../../.."))); from tools.ops.open_gate import require_open as nmon
    yurushi = nmon(HYOU, KUMI[a.shu])
    Y = han(a.y, a.shu, a.aa); s0 = None if B else yomu_s0(a.s0); kariru(a.ki, Y)
    Q = {m: hashiri(a.root, m, True, Y) for m in na}
    if B:
        p0 = {d: yomu_p0(a.p0, d) for d in "lh"}; waku = {}
        for f in a.w: waku.update(json.load(open(f))["hashiri"])
        o = hantei_b(Q, None, p0, waku)
        for m in BB: o["hashiri"][m]["name_drop"] = m.split("_")[1]
    else: o = hantei_wh(Q, s0)
    o.update(mitatsu_kouho=kouho_, Y=a.y, kumi_na=KUMI[a.shu], yurushi=yurushi, kime=a.kime, aa=a.aa, g7yomi=a.g7yomi, y1_haba=None if B else HABA, daihon={"yomu_wh.py": sha(__file__), "yomu_wla.py": DODAI})
    o["kai"] = kai(a.y, BB + [m.replace("B_", "W_") for m in BB] if B else ["W_h_36_1"] + FUTO3, a.shu)
    hyouji(o)
    with open(a.out, "w") as f: json.dump(o, f, ensure_ascii=False, indent=1)
    return 0
if __name__ == "__main__": sys.exit(main())
