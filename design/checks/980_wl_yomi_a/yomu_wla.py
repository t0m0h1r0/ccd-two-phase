"""#980：波 W（中が軽い滴、W1・W2 の 14 本、1 区間 256 点）を読む台本 a。値の前に書いた。読みと、2 通りに読める所は README.md。
  python yomu_wla.py ROOT --dan 1|2 [--s0 DIR]                         値を出さない：走りごとの札・歩の数・外れの訳だけ
  python yomu_wla.py ROOT --dan 1|2 --hiraku --ki KI --s0 DIR --out F  値を開く（main の now.md の許しの行が要る）。語と表を画面に、全部を F（json）に
  --kime 番号：流していない・途中の走りが在るまま開く時の、P 統括の決めの投稿
ROOT：走りの置き場（W_l_24_1 … の親）。KI：走りを流した木（読むのは crest/step の curve ほかと 980_dai の nami980・start145 だけ）。DIR：床の S0 の走り（S0_l_48_1、読めなければ S0_l_24_1）。
別に書いた物：曲線の積分・当てはめ・Delta・F_a・記録の読み。借りた物：答えの zeta(theta, t)（nami980）と、曲線の値 evalz（crest/step/curve.py）だけ。"""
import sys, os, re, json, math, hashlib, argparse
import numpy as np

# ---------- 固定の表の数（値を見て替えない） ----------
HYOU = "ec57618c49f8af9b0fc9b3236569455dbcfa151c"                                        # 980_LINES_W_light_256.md
HYOU_SHA = "83315623e1bacb302e98a7389a23c9032ab8a17041d5d7c87a89b3b8f728d5ae"             # その SHA-256（頭の hyou）
MOTO, HOSOKU = "7ecab9630ec7ca112d382f6013d31371e576154a", "696c4238e110c44523dff289d501048652919d0b"      # 元の表、読みの補い
SM_SHA = "2d697b279ba850b55f1500a20d49d2da3d5614306db6a88e767c0bfa75cbfaa7"               # S0 の走りの表（980_LINES.md、f3e581bf）
KUMI = {1: "980-Wl-256-dan1", 2: "980-Wl-256-dan2"}                                       # 組の名（8173613033 の 6）
TEN, EPS, R, GAM, T, TH0 = 256, .02, .26, .1, .375, .1
RL, RH, MU = 1e-3, 1., .01
SOU, SOTO, KAI = 40., (.33, .49), 9
ICHI = {"1": (0., 0.), "2": (.31, .17), "3": (.5, .23)}
FUTOI = {24: 120, 36: 270, 48: 480}                                                       # 太い道 tau = 1.8 h^2
HOSOI = (60, 120, 240, 480)
SEN_HI, SEN_OMEGA, SEN_GENSUI, SEN_A0 = 3.3, .035/100, .7/100, 1e-3
WARU = EPS*math.sqrt(8*math.pi*GAM*R)                                                     # F_a の割る数 .80836 eps
KYOKUSEN = {24: 3.1e-4, 36: 1.2e-5, 48: 1.5e-6}                                           # 曲線が波を表す誤差（前の波の置き方での数。3.4 節）
def namae(p, M): return f"W_l_48_{p}" + ("" if M == 480 else f"_{M}")
DAN = {1: ["W_l_24_1", "W_l_36_1"], 2: [namae(p, M) for M in HOSOI for p in "123"]}
ZENBU = DAN[1] + DAN[2]
FUTO5 = ["W_l_24_1", "W_l_36_1", "W_l_48_1", "W_l_48_2", "W_l_48_3"]
KI_SHA = {"crest/step/curve.py": "c6066d93de71ee2da66fbefdd221f9ddec38ce097b0a59f3d52ba712beb54b72",      # 読むために借りる物（Y でも 1ac5b366 でも同じ）
          "crest/step/ba.py": "043eaac0565883e18a56978b389f2ad7e51eab60f3bd65769c11d298849bfc8d",
          "crest/step/a14.py": "f5d9de857ba2ef584f60188940f8dde49dab5e06f2dfeb0f1b42e03403367ea1",
          "crest/step/t4.py": "5ae79548d996e65fc464cd1eb53e823b21ac71d3b9abb9f9f44bcd4264c37ce1",
          "design/checks/980_dai/nami980.py": "00801b7736ab1ad0e71c63ea63cb3641f04c702742ac8ae374b0d521e8e303dd",
          "design/checks/980_dai/start145.py": "234ec29b68b6ae1369d1bca100f104c20a6d3d0288684c743300609956b10505"}
Y_HAN = "f14db4ffaba82f4ad487ba5900d69b877bec9f41"                                       # 正しい版（流す版 Y）。頭の sha256 に run980.py が書く 17 のファイルの、この commit での SHA-256
Y_SHA = {"design/checks/980_dai/run980.py": "62607adc174418176d7c6523fa6128b56f0e8851469680e52d1ce4e8861d136a",
         "design/checks/980_dai/kotei980.json": "659f77c9fe956a4fc5e6aaa59a4fa364881da031166818e624dd71ffe3b62eb1",
         "design/checks/980_dai/start145.py": "234ec29b68b6ae1369d1bca100f104c20a6d3d0288684c743300609956b10505",
         "design/checks/980_dai/kotei980.py": "3d531e0a4b3bfc33f1c2c62d5593898a467bc53403cd3d5065494d920a63d8d6",
         "design/checks/980_dai/mondai980.py": "a71927eb3b9f806f30aa5e16e9e59c917b6b9ab6519f17eec21a63e21094d18d",
         "design/checks/980_dai/nami980.py": "00801b7736ab1ad0e71c63ea63cb3641f04c702742ac8ae374b0d521e8e303dd",
         "design/checks/980_dai/kn980.py": "3212fb5e552ae5a2ef1dc0edd7334deeaaacf54659706e6cb3187c8b397b301a",
         "crest/step/setups/stop_tau_h4/stop.py": "fd91f0a4b282cfb90862d7be8f080c0b71fc7e325dc0424dab6fb9ccfccb2709",
         "crest/step/fastA.py": "8e289adfbe029fda83afcd91b718ea607c26331c325ba295b90f77bfea94e380",
         "crest/step/fastpy.py": "e8f24af7364df1de4f7e5fb1928401069a1997260f20d8b140db6c6dd10e24e6",
         "crest/step/r3t.py": "d67a98b2d88d8d742bca500c45438c983752f58d7f063f407734728f839a24a0",
         "crest/step/r3o2.py": "1ff1ebe89e5bd4019b914945d392de981828be258cea6cc9b1eda65b6808e36b",
         "crest/step/r3r_d.py": "1655e5f924594f91a7ad645051bbfbfe6c211e8aa049c5d72f36b9ad8ce4afbb",
         "crest/step/r2space.py": "6e90fd310b5b17a0cf1479cecd2568292647f04a42bd3c7e05ea6a6f97d04412",
         "crest/step/r2move.py": "29e600ef56d4ff4e8bbf48299738bb6d6a79016ea964dea22ba46f14b324773c",
         "crest/step/r3g.py": "d0f04e06beb6425a0ac8a1e4cb0e3fffd39cb524246e5752eb314c9126fb7536",
         "crest/step/theta.py": "521c204f148962763e38c70c04c12848106690b96b9b45f307fce39e87756a2a"}
Y_MEI = {f.rsplit("/", 1)[1]: h for f, h in Y_SHA.items()}
HISSU = ("run980.py", "nami980.py", "start145.py")                                        # 頭に無ければ欠けとする物。ほかの無い名は並べる

def toku(name):
    """名 -> (格子, 位置, 歩の数)"""
    a = name.split("_"); n = int(a[2]); return n, a[3], int(a[4]) if len(a) == 5 else FUTOI[n]
def chuushin(n, p): return complex(.5 + ICHI[p][0]/n, .5 + ICHI[p][1]/n)

# ---------- 木から借りる物 ----------
EVALZ = NAMI = None
def kariru(ki):
    global EVALZ, NAMI
    for f, h in KI_SHA.items():
        if hashlib.sha256(open(os.path.join(ki, f), "rb").read()).hexdigest() != h: raise SystemExit(f"開かない：木の {f} が、読みの台本が見た版と違う")
    sys.path[:0] = [os.path.join(ki, "crest/step"), os.path.join(ki, "design/checks/980_dai")]
    import curve, nami980
    EVALZ = curve.evalz; NAMI = nami980.Nami(48, R, EPS, RL, RH, MU, GAM, SOU, SOTO, KAI, (.5, .5))

# ---------- 量 ----------
_g, _w = np.polynomial.legendre.leggauss(24)
def a_kyokusen(c, z0):
    """(1/(pi R eps)) 閉じた積分 r cos 3(theta - TH0) dtheta。z0 からの r・theta。曲線の片（節点の間）ごとに Gauss 24 点"""
    n = len(c); s = (np.arange(n)[:, None] + (_g + 1)/2).ravel(); w = np.tile(_w/2, n)
    z = EVALZ(c, s) - z0; dz = EVALZ(c, s, 1); r = np.abs(z); th = np.angle(z)
    return float(np.sum(w*np.cos(3*(th - TH0))*(z.real*dz.imag - z.imag*dz.real)/r)/(math.pi*R*EPS))
def a_kotae(t, n=1024):
    """a_答(t)：厳密な界面 rho^2 = R^2 + 2 R zeta に同じ式。theta の台形則 1024 点"""
    th = 2*math.pi*np.arange(n)/n; rho = np.sqrt(R*R + 2*R*NAMI.zeta(th, t)); return float(np.sum(rho*np.cos(3*(th - TH0)))*(2*math.pi/n)/(math.pi*R*EPS))
def nijou(x): x = np.asarray(x, float); return math.sqrt(float(np.dot(x, x))/len(x))
def atehame(y, t):
    """Re(C e^{st}) の最小二乗。read145.py（045f9d66）の fit の手順：始めは C = (1 - i)/sqrt 2、s = -3.51323226 + 9.73412177i、Gauss-Newton を 60 回まで、
    足した後に、数が有限でない・|Re s| か |Im s| が 1e3 超え → 収束しない、替わりの最大 < 1e-12 max(1, 数の最大) → 収束。戻り：s か None"""
    y, t = np.asarray(y, float), np.asarray(t, float); p = np.array([math.sqrt(.5), -math.sqrt(.5), -3.51323226, 9.73412177])
    if not np.isfinite(y).all(): return None
    for _ in range(60):
        with np.errstate(all="ignore"):
            g, c, s = np.exp(p[2]*t), np.cos(p[3]*t), np.sin(p[3]*t); f = g*(p[0]*c - p[1]*s); h = g*(p[0]*s + p[1]*c)      # f + i h = C e^{st}
            A = np.column_stack([g*c, -g*s, t*f, -t*h])
        if not np.isfinite(A).all(): return None
        try: d = np.linalg.lstsq(A, y - f, rcond=None)[0]
        except np.linalg.LinAlgError: return None
        p = p + d
        if not np.isfinite(p).all() or max(abs(p[2]), abs(p[3])) > 1e3: return None
        if np.abs(d).max() < 1e-12*max(1., np.abs(p).max()): return complex(p[2], p[3])
    return None
def nokori(q, tau):
    """e_n = 2 dual_s + dual_e + g_n (theta + map)、g_n = sqrt(rho_重 Phi_n/(tau mu_小))。Phi_n = E_step.visc（負なら 0 とする）"""
    return 2*q["kn"]["dual_s"] + q["kn"]["dual_e"] + math.sqrt(RH*max(q["E_step"]["visc"], 0.)/(tau*MU))*(q["stop"]["theta"] + q["stop"]["map"])
def yuka(sum_e, s0):
    """F_a = (e_n の和 + 10 x S0 の最大)/(eps sqrt(8 pi gamma R))。s0 が無い時は止まる（補いの 2 節）"""
    if s0 is None or not math.isfinite(s0): raise SystemExit("止まる：床 F_a に S0 の分が無い（s0 を渡さない）")
    return (sum_e + 10*s0)/WARU
def ryoutan(A, B, F):
    """線 10t の 1 単位。A = Delta_i、B = Delta_{i+1}。戻り：(語, 合格の端, 未達の端)"""
    u, o = B + 2*F, B - 2*F; lo = (A - 2*F)/u if u != 0 else None; hi = (A + 2*F)/o if o > 0 else None
    if u == 0 or o <= 0: return "間", lo, hi
    return ("合格" if lo >= SEN_HI else "未達" if hi < SEN_HI else "間"), lo, hi

# ---------- 記録 ----------
KAZU_RAN = [("kn", "dual_s"), ("kn", "dual_e"), ("E_step", "visc"), ("stop", "curve"), ("stop", "solve"), ("stop", "theta"), ("stop", "map")]      # 線・語の行 2・5・E に使う欄（曲線 c1 は s_*.npz）
HITORI = {"dual_s", "dual_e", "visc", "solve", "map"}                                     # 名だけで 1 つに決まる欄（切れた行の後ろ半分で使う）
KIROKU_RAN = {("area",), ("u_rho",), ("E",), ("umax_L",), ("umax_H",), ("kin_U",), ("kn", "drop")}      # 記録だけの欄（8172514032 の 5 の一覧の残りと、元の表の 3.4 節の area）。有限でなければ、done が在る時 INVALID
HAJIME_INF = {"e_L", "e_H", "st_L", "st_H", "st11_L", "st11_H"}                           # 流れの相手が 0 の問題では、割る数が 0 で、正しい走りでも毎歩 Infinity（README）
isnum = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool)
def fin(v):
    """有限の数か（1e999 は json で無限になる。桁の多すぎる整数も有限でないとする）"""
    try: return isnum(v) and math.isfinite(float(v))
    except OverflowError: return False
_tok = re.compile(r'"(?:[^"\\]|\\.)*"(\s*:)?|[{}\[\]]|-?\b(?:NaN|Infinity)\b|-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?')
def michi(line):
    """1 行の字から（壊れていてもよい）：(欄の道の並び, 有限でない数の道の並び)"""
    st, keys, bad = [], [], []; here = lambda: tuple(k for k in st if k is not None)
    for m in _tok.finditer(line):
        s = m.group(0)
        if s in "{[": st.append(None)
        elif s in "}]": st and st.pop()
        elif s[0] == '"':
            if m.group(1):
                if not st: st.append(None)
                st[-1] = s[1:s.rindex('"')]; keys.append(here())
        elif s[-1] in "Ny" or not fin(float(s)): bad.append(here())
    return keys, bad
def tsukau(p):
    """道 p が、線に使う欄か"""
    if p[:1] == ("rec",): return p[1:3] in KAZU_RAN
    return p[:1] not in (("lines",), ("head",), ("done",)) and (p[-2:] in KAZU_RAN or p[-1:] and p[-1] in HITORI)
def toru(q, p):
    for k in p: q = q.get(k) if isinstance(q, dict) else None
    return q
def onaji(a, b):
    if isinstance(b, float): return fin(a) and abs(a - b) <= 1e-12*max(abs(b), 1e-300)
    if isinstance(b, list): return isinstance(a, list) and len(a) == len(b) and all(onaji(x, y) for x, y in zip(a, b))
    return type(a) is type(b) and a == b
def yoyaku_atama(name):
    n, p, M = toku(name); nc = 2*n//3; z = chuushin(n, p)
    return dict(name=name, kind="W", drop="l", pos=p, kazu=None, kn=True, U=[0., 0.], N=n, Nc=nc, M=M, r=RH/RL, rL=RL, rH=RH, muL=MU, muH=MU, theta=.08, NTH=TEN*nc, WT="mass", WL=RL/(RL + RH), SGM=GAM, R=R, center=[z.real, z.imag], T=T, tau=T/M, force=True, load=True, CQ=.01, DEEP=0)
def teishi(n, tau):
    """停止の線（stop.py の line の字から）。map だけは、8.9e-16 未満ならいつも通る"""
    u = .01*tau/n**4; return dict(curve=min(1e-13*R, u), solve=u, theta=u/(2*math.sqrt(2*math.pi*R)), map=min(8.9e-16, u))
def gyou(d):
    """log の行：[(番号, 字, dict か None)]"""
    f = os.path.join(d, "log"); o = []
    if not os.path.exists(f): return o
    for i, l in enumerate(open(f, encoding="utf-8", errors="replace"), 1):
        if not l.strip(): continue
        try: q = json.loads(l)
        except ValueError: q = None
        o.append((i, l, q if isinstance(q, dict) else None))
    return o
def tsuzuri(k):
    """歩の並びを短い字に"""
    k = sorted(k); return "・".join(map(str, k[:6])) + (f"…（{len(k)} 個）" if len(k) > 6 else "")
def hashiri(root, name, hiraku=True):
    """走り 1 本。hiraku=False なら s_*.npz の中を読まず、量も出さない。
    札：INVALID（訳の番号 1 頭の ten・hyou／2 止まった／3 有限でない数／4 cells／5 頭の設定）、NOT RUN（6）、INVALID（7 欠け・食い違い）、読める"""
    d = os.path.join(root, name); n, pos, M = toku(name); nc = 2*n//3; tau = T/M; L = gyou(d); W = {i: [] for i in range(1, 8)}; chui = []; r = dict(name=name, ryou={}, kiroku=bool(L), hajime={})
    koware = [(i, l) for i, l, q in L if q is None]; ok = [(i, q) for i, _, q in L if q is not None]; kowa_keys = {i: michi(l) for i, l in koware}
    # --- 頭
    heads = [(i, q["head"]) for i, q in ok if isinstance(q.get("head"), dict)]; h = heads[0][1] if heads else {}
    if ok:
        for k, v in (("ten", TEN), ("hyou", HYOU_SHA)):
            if not onaji(h.get(k), v): W[1].append(f"頭の {k} が" + ("無い" if k not in h else f"違う（{h[k]}）" if k == "ten" else "この表の SHA-256 と違う"))
    if heads:
        w = yoyaku_atama(name); nai = [k for k in w if k not in h]; chi = [k for k in w if k in h and not onaji(h[k], w[k])]; sh = h.get("sha256")
        sh = sh if isinstance(sh, dict) else {}; r["sha"] = {f: str(v) for f, v in sorted(sh.items())}; r["sha_chigau"] = [f for f in Y_MEI if f in sh and sh[f] != Y_MEI[f]]
        nai += ["sha256." + f for f in HISSU if f not in sh]; x = [f for f in Y_MEI if f not in sh and f not in HISSU]; y = [f for f in sh if f not in Y_MEI]
        if r["sha_chigau"]: W[5].append(f"頭の台本の SHA が、流す版 Y（{Y_HAN[:8]}）と違う：" + "・".join(r["sha_chigau"]))
        if x: chui.append("頭の台本の SHA に無いファイル：" + "・".join(x))
        if y: chui.append("頭の台本の SHA に、Y の一覧に無いファイル：" + "・".join(y))
        if h.get("start_sha256") is None: nai.append("start_sha256")
        else: r["hajime"]["atama"] = str(h["start_sha256"])
        if chi: W[5].append("頭の設定が違う：" + "・".join(chi))
        if nai: W[7].append("頭の欄が無い：" + "・".join(nai))
        if len(heads) > 1: W[7].append(f"頭が {len(heads)} つ在る")
        if ok[0][1].get("head") is not h: W[7].append("頭が始めの行でない")
    # --- 終わり方
    died = [(q["died"], str(q.get("why", ""))) for _, q in ok if "died" in q] + [("？", "壊れた行の中") for i, _ in koware if ("died",) in kowa_keys[i][0]]
    done = any(q.get("done") is True for _, q in ok)      # 書きかけの done の行は NOT RUN（8173613033 の 4）
    for k, why in died: W[2].append(f"この組で止まった：{name} の歩 {k}（{why[:200]}）")
    for i, q in ok if not died and not done else ():      # run980.py は、歩の行の次に died を書く。その間で殺された形（続けてまた切れた時は、後ろに歩の行が在る：8190287283 の丑。最後の行に限らない）
        a = q.get("rec")
        if not isinstance(a, dict): continue
        x = [t for t, y in (("area が有限でない", isnum(a.get("area")) and not fin(a["area"])), ("点が外へ出た（bad_w が 0 でない）", isnum(a.get("bad_w")) and not a["bad_w"] == 0)) if y]
        if x: W[2].append(f"この組で止まった：{name} の歩 {a.get('k')}（{'・'.join(x)}。died の行を書く前に切れた。log の行 {i}）")
    # --- 歩の記録
    recs, juu = {}, []; kari = []
    for i, q in ok:
        if "rec" not in q: continue
        a = q["rec"]; k = a.get("k") if isinstance(a, dict) else None
        if not isinstance(k, int) or isinstance(k, bool): W[7].append(f"行 {i}：歩の番号が読めない"); continue
        kari.append(k); juu.append(k) if k in recs else recs.setdefault(k, a)
    if juu: W[7].append(f"同じ歩が 2 度：{tsuzuri(set(juu))}")
    if kari != sorted(kari): W[7].append("歩の順が違う")
    if any(k < 0 or k > M for k in recs): W[7].append(f"歩が {M} を越える")
    nai = [k for k in range(M + 1) if k not in recs]
    if nai: W[7].append(f"歩の記録が欠ける：{tsuzuri(nai)}")
    if koware: W[7].append(f"壊れた行 {len(koware)} つ（行 {tsuzuri([i for i, _ in koware])}）"); r["kowareta_gyou"] = [[i, l.rstrip()[-160:]] for i, l in koware]
    shiru = {"head", "lines", "rec", "resumed", "paused", "done", "died"}; amari = [i for i, q in ok if not shiru & set(q)]
    if amari: W[7].append(f"知らない行：{tsuzuri(amari)}")
    i_done = [i for i, q in ok if q.get("done") is True]
    if i_done and L[-1][0] != i_done[0]: W[7].append("done の後に行が在る")
    # --- 有限でない数
    n3, n7, n8 = {}, {}, {}
    for i, l, q in L:
        for p in michi(l)[1]:
            nani = ".".join(p) or "（欄の名が読めない）"; a = toru(q, ("rec", "k")) if q else None; doko = f"歩 {a}" if a is not None else f"行 {i}" + ("（壊れた行）" if q is None else "")      # 同じ欄は 1 行にまとめる
            if tsukau(p): n3.setdefault(nani, []).append(doko)
            elif p[:1] == ("rec",) and p[1:] in KIROKU_RAN: n7.setdefault(nani, []).append(doko)
            elif p[1:2] and p[1] in HAJIME_INF: r["hajime_inf"] = r.get("hajime_inf", 0) + 1
            else: n8.setdefault(nani, []).append(doko)
    matome = lambda v: "、".join(v[:4]) + (f"…（{len(v)} 個）" if len(v) > 4 else "")
    W[3] += [f"線に使う欄 {k} が有限でない：{matome(v)}" for k, v in n3.items()]; W[7] += [f"記録だけの欄 {k} が有限でない：{matome(v)}" for k, v in n7.items()]; chui += [f"線にも表の記録にも使わない所の、有限でない数：{k}（{matome(v)}）" for k, v in n8.items()]
    # --- 欄の欠け、cells、停止の線
    kake, kake2, en, koeta, soto, f_c0, LI = {}, {}, {}, [], [], [], teishi(n, tau)
    for k, a in sorted(recs.items()):
        for p in [("area",), ("u_rho",)] + (KAZU_RAN + [("bad_w",)] if k else []):
            if not isnum(toru(a, p)): kake.setdefault(".".join(p), []).append(k)
        if k and not (isinstance(a.get("cells"), list) and len(a["cells"]) == 2): kake.setdefault("cells", []).append(k)
        elif a.get("cells", [0, 0]) != [0, 0]: f_c0.append(k)
        for q in LI:
            v = toru(a, ("stop", q))
            if isnum(v) and v > LI[q]*(1 + 1e-9) and not (q == "map" and v < 8.9e-16): koeta.append(f"歩 {k} の {q}")
        if a.get("bad_w") not in (None, 0): soto.append(k)
        for p in KIROKU_RAN - {("area",), ("u_rho",)}:
            if (k or len(p) == 1) and not isnum(toru(a, p)): kake2.setdefault(".".join(p), []).append(k)
        if k and all(fin(toru(a, p)) for p in KAZU_RAN if p not in (("stop", "curve"), ("stop", "solve"))): en[k] = nokori(a, tau)
    chui += [f"札に使わない記録の欄 {p} が欠ける：歩 {tsuzuri(k)}" for p, k in sorted(kake2.items())]; k = [k for k, v in en.items() if not fin(v)] or (sorted(en) if not fin(float(sum(en.values()))) else [])
    if k: W[3].append(f"1 歩の残り e_n が有限でない：歩 {tsuzuri(k)}")
    for p, k in kake.items(): W[7].append(f"欄 {p} が欠ける：歩 {tsuzuri(k)}")
    if koeta: W[7].append("停止の線を超えたのに止まっていない：" + "、".join(koeta[:6]) + (f"…（{len(koeta)} 個）" if len(koeta) > 6 else ""))
    if soto: W[7].append(f"点が外へ出たのに止まっていない：歩 {tsuzuri(soto)}")
    li = [q["lines"] for _, q in ok if isinstance(q.get("lines"), dict)]
    if not li: W[7].append("lines の行が無い")
    elif len(li) > 1 or any(not onaji(li[0].get(q), v) and not (isnum(li[0].get(q)) and abs(li[0][q]/v - 1) < 1e-9) for q, v in LI.items()): W[7].append("lines が、停止の線の式と違う")
    # --- 状態
    C = {}; f_nai, f_yomenai, f_kata, f_cells, f_c1, f_nan = [], [], [], [], [], []
    for k in range(M + 1):
        f = os.path.join(d, f"s_{k:03d}.npz")
        if not os.path.exists(f): f_nai.append(k); continue
        if not hiraku: continue
        try:
            with np.load(f, allow_pickle=False) as q: c, ce = np.asarray(q["c1"]), np.asarray(q["cells"]) if "cells" in q else None
        except Exception: f_yomenai.append(k); continue
        if k == 0: r["hajime"]["nakami"] = hashlib.sha256(c.tobytes()).hexdigest()
        if c.shape != (nc,) or not np.iscomplexobj(c): f_kata.append(k); continue
        if not np.isfinite(c).all(): f_nan.append(k)
        else: C[k] = c
        if ce is None or ce.shape != (2,): f_cells.append(k)
        elif (ce != 0).any(): f_c1.append(k)
    if f_nan: W[3].append(f"曲線（s_*.npz の c1）が有限でない：歩 {tsuzuri(f_nan)}")
    if f_c0: W[4].append(f"cells が 0 でない：歩 {tsuzuri(f_c0)}")
    if f_c1: W[4].append(f"状態の cells が 0 でない：歩 {tsuzuri(f_c1)}")
    for t, k in (("状態のファイルが無い", f_nai), ("状態のファイルが読めない", f_yomenai), ("c1 の形が違う", f_kata), ("状態に cells が無い", f_cells)):
        if k: W[7].append(f"{t}：歩 {tsuzuri(k)}")
    if len(set(r["hajime"].values())) > 1: W[5].append("始めの状態が違う：s_000 の曲線が、頭の start_sha256 と合わない")
    if not done and not died: W[6].append("記録が無い" if not L else f"done も died も無い（歩の記録 {len(recs)} / {M + 1}" + ("、paused で終わる" if ok and "paused" in ok[-1][1] else "") + "）")
    z0 = chuushin(n, pos); a16 = [a_kyokusen(C[M*j//15], z0) if M*j//15 in C else None for j in range(16)] if hiraku else []; k = [j for j, x in enumerate(a16) if x is not None and not fin(x)]
    if k: W[3].append(f"a(t_j) が有限でない：j = {tsuzuri(k)}"); a16 = [None if j in k else x for j, x in enumerate(a16)]
    # --- 札
    ban = next((i for i in range(1, 8) if W[i]), None); r["fuda"] = "読める" if ban is None else "NOT RUN" if ban == 6 else "INVALID"; r["ban"] = ban; r["settei"] = bool(W[5]); r.setdefault("sha", {}); r.setdefault("sha_chigau", [])
    r["wake"] = [w for i in (range(1, 8) if done or died else (1, 2, 3, 4, 5, 6)) for w in W[i]]; r["chui"] = chui + ([] if done or died else ["途中の記録で読めた外れ：" + w for w in W[7] if "欠け" not in w and "無い" not in w]); r["aruita"] = len([k for k in recs if k])
    if not hiraku: return r
    # --- 量（札に依らず、読めた分だけ）
    o = r["ryou"]; o["a"] = a16; e = [v for k, v in sorted(en.items()) if 1 <= k <= M and fin(v) and fin(float(sum(en.values())))] if W[3] else [v for k, v in sorted(en.items()) if 1 <= k <= M]; assert r["fuda"] != "読める" or len(e) == M, "読める走りの e_n が、歩の数だけ無い"
    o["e_kazu"], o["e_wa"] = len(e), math.fsum(e); ar = [recs[k]["area"] for k in sorted(recs) if isnum(recs[k].get("area"))]
    o["menseki"] = max(abs(x/ar[0] - 1) for x in ar) if 0 in recs and len(ar) == len(recs) and ar[0] and all(map(fin, ar)) else None
    return r

# ---------- 床の S0 ----------
def yomu_s0(d):
    """S0 の走りの |u|_rho の、時刻 .375 までの最大。戻り (名, 最大)。読めなければ止まる（値は開かない）"""
    name = os.path.basename(os.path.normpath(d)) if d else ""; tomeru = lambda t: (_ for _ in ()).throw(SystemExit(f"開かない：床の S0 の走り {name or '（渡されていない）'}：{t}"))
    if name not in ("S0_l_48_1", "S0_l_24_1"): tomeru("S0_l_48_1 か S0_l_24_1 を --s0 で渡す")
    n = int(name.split("_")[2]); L = gyou(d); ok = [q for _, _, q in L if q is not None]; h = next((q["head"] for q in ok if isinstance(q.get("head"), dict)), None)
    if h is None: tomeru("頭が無い")
    nc = 2*n//3; tau = 1.8/n**2; K = round(T/tau); w = dict(yoyaku_atama("W_l_24_1"), name=name, kind="S0", pos="1", N=n, Nc=nc, M=round(1/tau), NTH=64*nc, center=[.5, .5], T=1., tau=tau, force=False, load=False, ten=64, hyou=SM_SHA); chi = [k for k in w if not onaji(h.get(k), w[k])]
    if chi: tomeru("頭が違う：" + "・".join(chi))
    u = {}
    for q in ok:
        a = q.get("rec")
        if isinstance(a, dict) and isinstance(a.get("k"), int) and a["k"] <= K:
            if a["k"] in u: tomeru(f"歩 {a['k']} が 2 度")
            if not fin(a.get("u_rho")): tomeru(f"歩 {a['k']} の u_rho が読めない")
            u[a["k"]] = a["u_rho"]
    if sorted(u) != list(range(K + 1)): tomeru(f"時刻 .375 までの歩がそろわない（{len(u)} / {K + 1}）")
    return name, max(u.values())

# ---------- 始めの状態（8184284558・8184337067） ----------
def hajime(Q, na):
    """同じ格子・同じ位置の走りで、始めの状態の SHA-256（頭の start_sha256 と、s_000 の c1 の中身）が 1 つでないか、1 本の中で頭と中身が違えば、その位置の走りを全部 INVALID にする。
    途中で切れた走りも。記録の無い走りは NOT RUN のまま。戻り：(札を直した Q の写し, {位置の名: {SHA: [どの走りの頭／s_000]}})"""
    Q = {m: dict(Q[m]) for m in na}; o = {}
    for kumi in dict.fromkeys(toku(m)[:2] for m in na):
        ms = [m for m in na if toku(m)[:2] == kumi]; v = {}
        for m in ms:
            for k, t in (("atama", "頭"), ("nakami", "s_000")):
                if k in Q[m]["hajime"]: v.setdefault(Q[m]["hajime"][k], []).append(f"{m} の {t}")
        if len(v) < 2: continue
        na_ = f"格子 {kumi[0]}・位置 {kumi[1]}"; o[na_] = v
        for m in ms:
            q = Q[m]
            if not q["kiroku"]: continue
            if q["ban"] is None or q["ban"] > 5: q["ban"] = 5
            q["fuda"] = "INVALID"; q["wake"] = q["wake"] + [f"始めの状態の SHA が {na_} の中で 1 つでない（この位置の走りは全部 INVALID）"]
    return Q, o

# ---------- 語 ----------
def hantei(Q, dan, s0=None, aa=None):
    """Q：{名: hashiri の戻り}。s0：(名, S0 の最大)（段 2 だけ）。aa：a_答 の 16 点（試しで替える時だけ渡す）"""
    na = DAN[1] if dan == 1 else ZENBU; Q, HJ = hajime(Q, na); t = np.arange(16)/40; aa = np.array([a_kotae(x) for x in t]) if aa is None else np.asarray(aa, float); s_k = atehame(aa[1:], t[1:]); D = {}; FA, INV, NOT, YOM, CH = [], [], [], [], []
    o = dict(hyou=[MOTO, HOSOKU, HYOU], dan=dan, a_kotae=aa.tolist(), s_kotae=None if s_k is None else [s_k.real, s_k.imag], hashiri=D, tani={}, yuka={})
    def ireru(f, x): (INV if f == "INVALID" else NOT).append(x)
    for m in na:
        q = Q[m]; n, p, M = toku(m); v = dict(q["ryou"]); a = v.get("a", [None]*16); mi = all(x is not None for x in a); g = dict(fuda=q["fuda"], ban=q["ban"], wake=q["wake"], chui=q["chui"], aruita=q["aruita"], **v); D[m] = g
        if "kowareta_gyou" in q: g["kowareta_gyou"] = q["kowareta_gyou"]
        if q["fuda"] != "読める": ireru(q["fuda"], m)
        # 行 2：14 本の全部
        x = [y for y in a if y is not None]; g["fugou_kawaru"] = (min(x) < 0 < max(x)) if mi else None; g["a0_hazure"] = abs(a[0] - aa[0]) if a[0] is not None else None
        g2 = (["a(t) の符号が 1 度も替わらない"] if g["fugou_kawaru"] is False else []) + (["a(0) が a_答(0) から 1e-3 より外れる"] if g["a0_hazure"] is not None and g["a0_hazure"] > SEN_A0 else []); g["gyou2"] = g2
        if q["fuda"] == "読める" and g2: YOM.append(f"{m}：試しにならない（{'・'.join(g2)}）")
        g["E"] = nijou(np.array(a[1:]) - aa[1:])/nijou(aa[1:]) if mi else None
        # 当てはめと線 11
        if m in FUTO5:
            s = atehame(a[1:], t[1:]) if mi else None; g["s"] = None if s is None else [s.real, s.imag]; g["omega"], g["gensui"] = (abs(s.imag/s_k.imag - 1), abs(s.real/s_k.real - 1)) if s is not None and s_k is not None else (None, None)
            g["atehame"] = "収束" if g["omega"] is not None else "収束しない" if mi else "無い"
            soto = [f"{j}（{100*g[k]:.4g} %）" for j, k, l in (("角振動数の外れ", "omega", SEN_OMEGA), ("減衰率の外れ", "gensui", SEN_GENSUI)) if g[k] is not None and not g[k] <= l]
            if n == 48: g["sen11_naigai"] = None if g["omega"] is None else "外" if soto else "内"
            if q["fuda"] == "読める" and g["atehame"] == "収束しない": YOM.append(f"{m}：当てはめが収束しない（読めない）")
            if n == 48: g["sen11"] = q["fuda"] if q["fuda"] != "読める" else "試しにならない" if g2 else "読めない" if s is None or s_k is None else "FAIL" if soto else "内"
            if g.get("sen11") == "試しにならない" and soto: CH.append(f"{m} は行 2（試しにならない）だが、読めた量は線 11 の外：" + "・".join(soto))
            if g.get("sen11") == "FAIL": FA.append(f"線 11 の外：{m}（W{1 if p == '1' else 2}）の" + "・".join(soto))
    # 線 10t
    for p in "123" if dan == 2 else "":
        na4 = [namae(p, M) for M in HOSOI]; al = [np.array(D[m]["a"][1:]) if all(x is not None for x in D[m].get("a", [None])) else None for m in na4]; yo = [Q[m]["fuda"] == "読める" for m in na4]
        De = [nijou(al[i] - al[i + 1]) if al[i] is not None and al[i + 1] is not None else None for i in range(3)]; Fs = []
        for m, M in zip(na4, HOSOI): Fs.append(yuka(D[m]["e_wa"], s0[1] if s0 else None) if "e_wa" in D[m] else None); D[m]["F_a"] = Fs[-1]; D[m]["F_a_zenbu"] = D[m].get("e_kazu") == M; D[m]["F_a_nokori"] = D[m]["e_wa"]/WARU if "e_wa" in D[m] else None
        F = max([f for f, y in zip(Fs, yo) if y], default=None); F2 = max([f for f in Fs if f is not None], default=None)
        o["yuka"][p] = dict(F=F, F_yometa_zenbu=F2, F_a=dict(zip(na4, Fs)), S0_bun=10*s0[1]/WARU, Delta=De)
        for i in (0, 1):
            m3 = na4[i:i + 3]; f3 = [Q[m]["fuda"] for m in m3]; A, B = De[i], De[i + 1]; g = dict(ichi=p, hi=f"Delta{i + 1}/Delta{i + 2}", A=A, B=B, hi_no_kazu=A/B if A is not None and B else None); key = f"{p}:{i + 1}"; o["tani"][key] = g; f = F if F is not None else F2
            if A is not None and B is not None and f is not None:
                g["ryoutan"], g["shita"], g["ue"] = ryoutan(A, B, f); g["waru_mae"] = [A - 2*f, B + 2*f, A + 2*f, B - 2*f]; g["F"] = f
                if F2 != f and ryoutan(A, B, F2)[0] != g["ryoutan"]: g["yuka_de_kawaru"] = [[f, g["ryoutan"]], [F2, ryoutan(A, B, F2)[0]]]
            else: g["ryoutan"] = None
            g["go"] = "INVALID" if "INVALID" in f3 else "NOT RUN" if "NOT RUN" in f3 else "付けない" if "yuka_de_kawaru" in g else g["ryoutan"]
            if "yuka_de_kawaru" in g: (f1, w1), (f2, w2) = g["yuka_de_kawaru"]; CH.append(f"位置 {p} の {g['hi']}：床で語が替わる（読める走りの床 {f1:.3g} で「{w1}」、読めない走りの読めた分も入れた床 {f2:.3g} で「{w2}」）。{'単位に語を付けず、' if g['go'] == '付けない' else ''}P 統括へ")
            x = f"位置 {p} の {g['hi']}"
            if g["go"] == "未達": FA.append(f"線 10t の外：{x}（{', '.join(m3)}）。格子 48 で、時間 2 次と合わない")
            elif g["go"] == "間": YOM.append(f"線 10t が「間」：{x}。次数は読めない")
            elif g["go"] in ("INVALID", "NOT RUN"): ireru(g["go"], x)
            m2 = [m for m in m3 if D[m]["gyou2"]]
            if m2: CH.append(f"{x}（語は「{g['go']}」）は、行 2（試しにならない）の走りを使っている：" + "、".join(m2))
    sousa = [m for m in na if Q[m]["ban"] == 1]; settei = [m for m in na if Q[m]["settei"]]
    if sousa: CH.insert(0, "頭の ten・hyou が違う走り（P 統括へ）：" + "、".join(sousa))
    if settei: CH.append("頭の設定か始めの状態が違う走り（P 統括へ。その走りを使う単位の外れは FAIL に数えない）：" + "、".join(settei))
    # 頭の台本の SHA（8174091878）：多数決をしない。1 本でも Y と違うか、走りの間で違えば、どれも選ばず、全部を並べ、組の語を付けない
    fs = sorted({f for m in na for f in Q[m]["sha"]}); wakare = {f: {} for f in fs}
    for m in na:
        for f in fs:
            if f in Q[m]["sha"]: wakare[f].setdefault(Q[m]["sha"][f], []).append(m)
    wakare = {f: v for f, v in wakare.items() if len(v) > 1 or f in Y_MEI and Y_MEI[f] not in v}; o["sha_wakare"] = wakare; o["Y"] = Y_HAN
    for f, v in wakare.items():
        for h, ms in v.items(): CH.append(f"台本の SHA：{f} が {h}" + ("（Y と同じ）" if Y_MEI.get(f) == h else "（Y と違う）" if f in Y_MEI else "（Y の一覧に無いファイル）") + f"：{len(ms)} 本（{'、'.join(ms)}）")
    o["hajime_wakare"] = HJ
    for k, v in HJ.items():
        for h, x in v.items(): CH.append(f"始めの状態の SHA：{k} の {h}：{'、'.join(x)}")
    if (wakare or HJ) and FA: CH.append("頭の台本の SHA が Y と同じで、始めの状態もそろった走りだけでできた走り・単位に FAIL が在る（語は付けず、P 統括へ）")
    for m in na:
        if D[m]["fuda"] != "読める" and D[m].get("sen11_naigai") == "外": CH.append(f"{m} は {D[m]['fuda']} だが、読めた量は線 11 の外")
    for g in o["tani"].values():
        if g["go"] in ("INVALID", "NOT RUN") and g["ryoutan"] == "未達": CH.append(f"位置 {g['ichi']} の {g['hi']} は {g['go']} だが、読めた量は線 10t の外")
    o.update(FAIL=FA, INVALID=INV, NOT_RUN=NOT, yomenai=YOM, chui=CH, S0=None if not s0 else dict(hashiri=s0[0], saidai=s0[1]))
    if dan == 1: o["kumi"] = "（段 1 だけ。組の語は段 2 の後）" if not FA else "未達"
    else: o["kumi"] = "未達" if FA else "判定不能" if INV or NOT or YOM else "線の内"
    o["i"] = o["G4"] = "未達" if FA else "判定不能"
    if settei and not FA: o["kumi"] = o["i"] = o["G4"] = "付けない（設定の違う走りが在る。P 統括の 1 行まで）"      # 8173613033 の 2 の ②
    x = (["頭の台本の SHA が、走りの間か Y と違う"] if wakare else []) + (["始めの状態の SHA が、同じ格子・位置の中で違う"] if HJ else [])
    if x: o["kumi"] = o["i"] = o["G4"] = f"付けない（{'。'.join(x)}。P 統括の 1 行まで）"      # FAIL が在っても。8174091878・8184284558
    o["koumoku16"] = "判定不能のまま（中が重い滴の W3・W4 が無い）"
    return o

# ---------- 出し ----------
def kai(ki):
    """流す前に数えた χ の 3 つ（w_chi980.json の写し。走りの値ではない）"""
    f = os.path.join(ki, "design/checks/980_dai/w_chi980.json"); return [dict(name=q["name"], **q["chi"]) for q in json.load(open(f)) if q["name"] in FUTO5 and q["eps"] == EPS and isinstance(q.get("chi"), dict)] if os.path.exists(f) else []
def ji(x, f=".4g"): return "無い" if x is None else format(x, f)
def hyouji(o):
    p = print; D = o["hashiri"]; p("版：元の表 {}、読みの補い {}、この表（256 点）{}".format(*o["hyou"]) + f"、流す版 Y {o['Y']}")
    if o["S0"]: p(f"床の S0：{o['S0']['hashiri']}（64 点の走り）、|u|_rho の最大 {o['S0']['saidai']:.3e}")
    p("\n| 走り | 札 | 歩 | E | 角振動数の外れ % | 減衰率の外れ % | 線 11 | 面積の外れ | e_n の和の分 | F_a |\n" + "| --- "*10 + "|")
    for m, g in D.items(): p(f"| {m} | {g['fuda']} | {g['aruita']}/{toku(m)[2]} | {ji(g['E'])} | {ji(None if g.get('omega') is None else 100*g['omega'])} | {ji(None if g.get('gensui') is None else 100*g['gensui'])} | {g.get('sen11', '当てない')}{'（読めた量は' + g['sen11_naigai'] + '）' if g['fuda'] != '読める' and g.get('sen11_naigai') else ''} | {ji(g.get('menseki'))} | {ji(g.get('F_a_nokori'))} | {ji(g.get('F_a'))}{'' if g.get('F_a_zenbu', True) else '（途中まで）'} |")
    for q in o.get("kai", []): p("χ（流す前の数えの写し）{name}：A {ari}、B {nokosu}、C {nashi}（ε = .02）".format(**q))
    p("曲線が波を表す誤差（前の波の置き方での数）：格子 24・36・48 で " + "・".join(f"{v:.1e}" for v in KYOKUSEN.values()))
    if o["tani"]:
        p("\n| 位置 | 比 | Delta_i | Delta_i+1 | 比の値 | 床 F | 合格の端 | 未達の端 | 語 | 読めた量 |\n" + "| --- "*10 + "|")
        for g in o["tani"].values(): p(f"| {g['ichi']} | {g['hi']} | {ji(g['A'])} | {ji(g['B'])} | {ji(g['hi_no_kazu'])} | {ji(g.get('F'))} | {ji(g.get('shita'))} | {ji(g.get('ue'))} | {g['go']} | {g['ryoutan'] or '無い'} |")
    for m, g in D.items():
        for w in g["wake"] + g["gyou2"]: p(f"- {m}：{w}")
        for w in g["chui"][:8]: p(f"- （記録）{m}：{w}")
    for k, t in (("FAIL", "FAIL"), ("INVALID", "INVALID"), ("NOT_RUN", "NOT RUN"), ("yomenai", "読めない"), ("chui", "必ず並べる")):
        for x in o[k]: p(f"【{t}】{x}")
    p(f"\n中が軽い滴の {'2 本（段 1）' if o['dan'] == 1 else '14 本'}：{o['kumi']}\n(イ)：{o['i']}　G4：{o['G4']}　項目 16：{o['koumoku16']}")
    if o["kumi"] == "線の内": p("書いてよい文：中が軽い滴の 14 本は線の内。格子 48 で時間 2 次と合い、答えに届いた。空間の次数は、この格子の幅では読めない")
    p("結果には、元の表の 4.4 節の 1〜8 と、256 点の表の 2 節の足しを必ず添える。1 人の読み（台本 a）で、もう 1 本と合うまで語にしない")
def main(a=None, nmon=None):
    P = argparse.ArgumentParser(); P.add_argument("root"); P.add_argument("--dan", type=int, choices=(1, 2), required=True); P.add_argument("--hiraku", action="store_true")
    for k in ("ki", "s0", "kime", "out"): P.add_argument("--" + k)
    a = P.parse_args(a); na = DAN[1] if a.dan == 1 else ZENBU; yo = [x for x in sorted(os.listdir(a.root)) if x.startswith("W_l_") and x not in ZENBU]
    if yo: print("数えない置き場（組の名でない）：" + "、".join(yo))
    Q = {m: hashiri(a.root, m, False) for m in na}
    if not a.hiraku:
        for m, q in Q.items(): print(f"{m}：{q['fuda']}（歩 {q['aruita']}/{toku(m)[2]}）" + "".join("\n  - " + w for w in q["wake"]))
        for k, v in hajime(Q, na)[1].items(): print(f"始めの状態の SHA（頭だけを見た）が {k} の中で違う：" + "／".join(f"{h}：{'、'.join(x)}" for h, x in v.items()))
        if a.s0: print("床の S0：" + yomu_s0(a.s0)[0] + " は読める（値は出さない）")
        print("値は開いていない"); return 0
    if not a.ki or not a.out: raise SystemExit("開かない：--ki と --out が要る")
    if a.dan == 2 and not a.s0: raise SystemExit("止まる：床の S0 の走り（--s0）が無い。値は出さない")
    mada = [m for m in na if Q[m]["fuda"] == "NOT RUN"]
    if mada and not re.fullmatch(r"\d{6,}", a.kime or ""): raise SystemExit("開かない：終わっていない走りが在る（" + "、".join(mada) + "）。P 統括が止めると決めた後なら --kime 番号")
    if nmon is None: sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../.."))); from tools.ops.open_gate import require_open as nmon
    yurushi = nmon(HYOU, KUMI[a.dan]); s0 = yomu_s0(a.s0) if a.dan == 2 else None; kariru(a.ki)
    o = hantei({m: hashiri(a.root, m) for m in na}, a.dan, s0); o["kai"] = kai(a.ki); o.update(yurushi=yurushi, kime=a.kime, daihon=hashlib.sha256(open(__file__, "rb").read()).hexdigest()); hyouji(o)
    with open(a.out, "w") as f: json.dump(o, f, ensure_ascii=False, indent=1)
    return 0
if __name__ == "__main__": sys.exit(main())
