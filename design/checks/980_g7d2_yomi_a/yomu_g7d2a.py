"""#980 G7 の段 2（格子 36 の 10 本、1 区間 256 点）の読みの台本 a。段 1 の台本 a（791bedce の 980_g7_yomi_a/yomu_g7a.py）に、走りの版の照らしを足した物。
  yomu_g7d2a.py 置き場 --out 結果.json --mae 段1の結果.json
置き場 = 走りの置き場（この下に <走りの名>/log・s_*.npz。流す版の台本では OUT/hon）。--mae：段 1 の台本 a（791bedce）の結果を重ねて、14 本の語を付ける。段 1 の 4 本は、記録が --mae の物と同じ事を照らし、頭の版だけを見る（札と値は読み直さない）。
値を開く前に tools/ops/open_gate.py の require_open（表の版、組の名 980-G7-256-dan2 と -dan1）を通す。許しの行が無ければ、1 つも開かずに止まる。門を飛ばす引数は無い。
走りの版：頭の sha256（台本ごと）を、流す版 Y の commit の中身と照らす。違いや欠けが在れば、多数を正しいと見ず、段・14 本・G7 の語を付けない（札と線は出し、並べる）。
表：ea294080 の 980_LINES_G7_256.md、元の表 1d153bfa の 980_LINES_G7.md、読みの補い b8b83508 の 980_hosoku_G7.md。足りない所の読みは P 統括の決め 8170934305・8190009453（表の字が正）。2 通りに読める所は README.md。"""
import argparse, hashlib, json, math, os, re, subprocess, sys; os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(HERE + "/../../.."); [sys.path.insert(0, p) for p in (ROOT, HERE) if p not in sys.path]
import numpy as np
from tools.ops import open_gate
HAN, HYOU = "ea294080186557580102c8af618acd27bfdeb43c", "8c738eb8383bac42355b060465c7cc7af584dbc279668c63300b2e60e5d52bc7"
KAMI = {"この紙": HAN + ":design/checks/980_LINES_G7_256.md", "元の表": "1d153bfaca16070163fccf5bc6de7ee43ab3f1e1:design/checks/980_LINES_G7.md", "読みの補い": "b8b83508b60aec1d2f7e7b80d2c72a1eef043180:design/checks/980_hosoku_G7.md"}
KUMI = {1: "980-G7-256-dan1", 2: "980-G7-256-dan2"}      # 組の名（P 統括 8170934305 の「足す字」5 で確定）
HOUSHIKI = dict(theta=.08, WT="mass", CQ=.01, DEEP=0)      # 方式の設定（表に数が無いので、流す版 1ac5b366 の字）。違えば、頭の設定の違いに数える
STEP_KI, KOTEI = "ac216ce456f7f2872295358e4b956b1b650b760e", "75b50249b7e13a89f4f613fb66127b79b756295645f6b77525c81019739d2007"      # 流す版 1ac5b366 の crest/step の木と、kotei980.json の SHA-256
DAN = {1: ["P0_l_24_1", "PS_l_24_1", "PL_l_24_1", "PSe_l_24_1"], 2: [f"{k}_{d}_36_1" for d in "hl" for k in ("P0", "PS", "PL")] + [f"{k}_{d}_36_1" for d in "lh" for k in ("P0m", "PSm")]}
Y_BAN = "1ac5b3661cbaa6545c041132f07030537a9f6276"      # 走りの版（流す版 Y。8182640099。段 2 を流す許しの行が別の版を書けば、値を開く前にこの 1 行を替える）
Y_DOUGU = {**{n: "design/checks/980_dai/" + n for n in ("run980.py", "kotei980.json", "start145.py", "kotei980.py", "mondai980.py", "nami980.py", "kn980.py")}, **{n: "crest/step/" + n for n in ("fastA.py", "fastpy.py", "r3t.py", "r3o2.py", "r3r_d.py", "r2move.py", "r2space.py", "r3g.py", "theta.py")}, "stop.py": "crest/step/setups/stop_tau_h4/stop.py"}      # run980.py が頭の sha256 に書く 17 の名と、Y の中の道
DAN1_DAIHON = {"yomu_g7a.py": "00d3843d4a45b07fb7342c8873e0f7807795d4b3adb09642b4027c0d4ddc5fd4", "d_g7a.py": "66e2164175b70975d5f6648f6391cab5dec64621749c4a1d18302904aa404370"}      # --mae で受ける、段 1 の台本 a（791bedce）の SHA-256
_Y = {}
def y_sha():
    """Y の commit の中身の SHA-256（作業の木でなく、git の中の物）"""
    if not _Y: _Y.update({n: hashlib.sha256(subprocess.run(["git", "-C", ROOT, "show", f"{Y_BAN}:{p}"], capture_output=True, check=True).stdout).hexdigest() for n, p in Y_DOUGU.items()})
    return _Y
def han_chigai(head, q):
    """頭 1 本の sha256 と Y の違いの一覧（空 = 同じ）。記録の行も died も無い空の記録は、版を見る物が無いので空"""
    if head is None and not q.yometa and not q.died: return []
    h = (head or {}).get("sha256")
    if not isinstance(h, dict): return ["頭に台本の SHA-256 が無い"]
    w = y_sha(); return [f"{n}：{'頭に無い' if n not in h else 'Y の一覧に無い名' if n not in w else '違う'}" for n in sorted(set(w) | set(h)) if h.get(n) is None or h.get(n) != w.get(n)]
TEN, U, UA, GA, RR, AMARI, SEN13, HI3, HI4 = 256, (1.2, .6), math.hypot(1.2, .6), .1, .26, 1.001, 1e-9, 1000., 10000.
MU = {("l", ""): (.01, .01), ("l", "m"): (1e-4, .01), ("h", ""): (.01, .01), ("h", "m"): (1., .01)}; TOMARU = ("curve", "solve", "theta", "map")
KN = ("before_U", "after_U", "work_s_U", "work_e_U", "sg", "mu", "dA", "n_pts", "n_curve"); KN_KIROKU = ("dual_s", "dual_e"); KN_TSUGI = ("L0", "L1")      # 記録だけの欄。継ぎ目の L0・L1 は乱れつきの走りだけで数える（補いの 4 節）
# 表の 4.4 節（必ず添える字）の写し。鍵は当たる走りの名の頭（空 = 紙の全部）。試しで、元の紙に同じ字が在る事を照らす
SOERU = [("", "長い時間は見ていない。要件の G7 の行は未成立"), ("", "中が軽い滴の、この乱れは、大きさ 1e-2 だけで見た。1e-3 は、許しに埋もれて読めない見込みなので、流していない。10 倍の比べは、この乱れでは言えない"), ("", "10 倍の乱れは、短い波・中が軽い滴・格子 24 だけ"), ("P0m PSm", "256 点の設定で"), ("P0m PSm", "粘性比 100 は短い波だけ"), ("P0m_h PSm_h", "**重い相の粘性を上げた**。重い相の乱れは、比 1 の組の 100 倍速く消える"), ("", "前の組で点ごとの速度の差が 1.0e-3 → 1.2e-3 に増えた事"), ("", "線 12 は、乱れが始めの大きさを超えて育つ事だけを見る。減った後の増えは、戻りの欄に書いた"), ("PL_l", "中が軽い滴の P-L では、軽い相の動粘度が 10 で、乱れは早く消える見込み"), ("", "中が重い滴は格子 36 だけ"), ("", "格子 48 は見ていない"),
         ("", "1 区間 256 点の設定で。基の設定（64 倍）で満たしたとは書かない。"), ("", "64 点では、M4 の格子 36 の 1 本が 3 歩目で停止の線に届かずに止まった（8159501845）。"), ("", "限り：どの倍率でも停止の線に届くとは言えない。64 倍の測りは、256 倍の証拠に使えない。倍率は、誤差の定数と、定理が効き始める細かさに入る。"), ("", "G7 の問題で、点の数で答えが替わらない事は確かめていない。")]
def kata(n):
    """名 -> (形, 滴, 格子, 歩の数, 粘性の印, 比べる無しの走り か None)"""
    k, d, g, _ = n.split("_"); m = "m" if k.endswith("m") else ""; g = int(g); return k, d, g, {24: 320, 36: 720}[g], m, None if k[:2] == "P0" else f"P0{m}_{d}_{g}_1"
su = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool)
def toru(q, *p):
    """入れ子の欄。無ければ None"""
    for k in p:
        if isinstance(q, dict): q = q.get(k)
        elif isinstance(q, list) and isinstance(k, int) and k < len(q): q = q[k]
        else: return None
    return q
class Kiroku:
    """走り 1 本の log。r = 歩 0 から続く記録、yometa = 読めた行の全部（途中が抜けた後の行も）。nan = 線に使う欄の有限でない数（壊れた行でも、欄の名が字で読めれば入れる：P 統括 8171322057）。nan_hoka = ほかの欄の物（FAIL には数えず、並べる）。kirehashi = 有限でない数の欄の名が決まらない、壊れた行の字"""
    def __init__(s, f):
        s.head, s.lines, s.r, s.end, s.died, s.koware, s.nan, s.nan_hoka, s.yometa, s.kirehashi = None, None, [], None, None, [], [], [], [], []; s.b = open(f, "rb").read(); s.sha = hashlib.sha256(s.b).hexdigest(); L = s.b.decode("utf-8", "replace").split("\n"); L = L[:-1] if L[-1] == "" else L
        hb, ato = [], False      # hb = 頭ごとの組 [頭の行, 頭, その lines の (行, 中身), 後に歩の記録か died が在る]。ato = 次の頭の前に、歩の記録か done・died が在った
        try: z = json.loads(L[0]); yomeru = isinstance(z, dict) and "head" in z
        except Exception: yomeru = False
        s.fumei = any(x.strip() for x in L) and not yomeru      # 頭の 1 行目が読めない（P 統括 8190009453 の 3）。改行の無い書きかけの 1 行だけも数える（8191212943 の P2）。空・空の行だけは NOT RUN のまま
        for i, l in enumerate(L):
            try: q = json.loads(l); assert isinstance(q, dict)
            except Exception:
                s.koware.append(i + 1); s.died = s.died or ({"died": None, "why": "行が壊れている"} if '"died"' in l else None)
                for m in re.finditer(r"(?<![\w\"])(NaN|-?Infinity)(?![\w\"])", l):
                    z = re.search(r'"([^"]+)":\s*(\[[^"{}]*)?$', l[:m.start()])      # すぐ前の欄の名（並びの中なら [ から先も）
                    if not z: s.kirehashi.append(dict(gyou=i + 1, ichi=m.start(), ji=l)); continue
                    k, b = z[1], z[2]; sen = b.count(",") == 1 and b.count("[") == 1 if k == "E_next" and b else b is None and k in (*KN, "surf_U", "dumax_L", "dumax_H", "dsurf", "visc", "bad_w", *TOMARU); (s.nan if sen else s.nan_hoka).append(f"壊れた行 {i + 1}:{k}")
                if hb and '"died"' in l: hb[-1][3] = True
                continue
            if "died" in q or isinstance(q.get("rec"), dict) or "done" in q:
                if hb: hb[-1][3] = True
            if "died" in q: s.died = q
            elif "head" in q:
                ato = ato or bool(s.yometa or s.end or s.died); hb.append([i + 1, q, None, False])
            elif "lines" in q and (hb[-1][2] is None if hb else s.lines is None):
                if hb: hb[-1][2] = (i + 1, q)
                else: s.lines = q["lines"] if isinstance(q["lines"], dict) else {}
            elif isinstance(q.get("rec"), dict):
                s.yometa.append(q["rec"])
                if toru(q, "rec", "k") == len(s.r): s.r.append(q["rec"])
                else: s.koware.append(i + 1)
            elif "done" in q: s.end = q
            elif "paused" in q or "resumed" in q: pass
            else: s.koware.append(i + 1)
        # 頭が 2 本以上（8190009453 の 1・5）：頭も lines も全部同じで、間に歩の記録が無ければ 1 本と読む。違えば壊れた走り（INVALID）。版と設定は、記録を作った側の頭（heads）で照らす
        s.futatsu, s.heads = False, []
        if hb:
            ji = lambda v: json.dumps(v, sort_keys=True); onaji = not ato and all(b[2] for b in hb) and len({ji(b[1]) for b in hb}) == 1 and len({ji(b[2][1]) for b in hb}) == 1
            tsukutta = [b for b in hb if b[3]] or hb[-1:]; s.futatsu = len(hb) > 1 and not onaji
            if len(hb) == 1 and ato: s.koware.append(hb[0][0]); tsukutta = []      # 頭が 1 本で、歩の記録より後
            elif s.futatsu: s.koware.extend(sorted(x for b in hb if b is not tsukutta[-1] for x in (b[0], *([b[2][0]] if b[2] else []))))
            s.heads = [b[1]["head"] if isinstance(b[1]["head"], dict) else {} for b in (tsukutta if s.futatsu else tsukutta[-1:])]
            if tsukutta:
                s.head = s.heads[-1]; z = tsukutta[-1][2]
                if z: s.lines = z[1]["lines"] if isinstance(z[1]["lines"], dict) else {}
        mi = lambda na, v, o=s.nan: o.append(na) if su(v) and not math.isfinite(v) else None
        for a in s.yometa:
            k = a.get("k"); [mi(f"歩 {k}:{p}", toru(a, p)) for p in ("surf_U", "dumax_L", "dumax_H", "dsurf", "bad_w")]; mi(f"歩 {k}:visc", toru(a, "E_step", "visc")); [mi(f"歩 {k}:kn.{p}", toru(a, "kn", p)) for p in KN]; [mi(f"歩 {k}:kn.{p}", toru(a, "kn", p), s.nan_hoka) for p in KN_KIROKU + KN_TSUGI]; [mi(f"歩 {k}:stop.{p}", toru(a, "stop", p)) for p in TOMARU]
        [mi(f"lines.{p}", toru(s.lines, p)) for p in TOMARU]; mi("E_next", toru(s.end, "E_next", 1))
def atama(h, n, nise=""):
    """頭：(この紙と違う ten・hyou の一覧, ほかの設定の違いの一覧, 欠けの一覧)"""
    if h is None: return [], [], ["頭が無い"]
    k, d, g, M, m, _ = kata(n); mi, mo = MU[d, m]; x = {}; kake = [p for p in ("ten", "hyou") if h.get(p) is None]
    chigai = [f"{p} = {h[p]!r}" for p, v in (("ten", TEN), ("hyou", HYOU)) if h.get(p) is not None and (h[p] != v or isinstance(h[p], bool))]; nc = 2*g//3
    motome = dict(name=nise + n, kind=k, drop=d, pos="1", N=g, Nc=nc, M=M, NTH=(h["ten"] if su(h.get("ten")) else TEN)*nc, U=list(U), r=1000. if d == "l" else 1e-3, WL=(1e-3 if d == "l" else 1000.)/((1e-3 if d == "l" else 1000.) + 1.), rL=1e-3 if d == "l" else 1000., rH=1., muL=mi, muH=mo, SGM=GA, R=RR, T=1., tau=1/M, center=[.5, .5], kn=True, kazu=None, force=False, load=False, **HOUSHIKI)
    def onaji(a, b): return len(a) == len(b) and all(onaji(p, q) for p, q in zip(a, b)) if isinstance(b, list) and isinstance(a, list) else abs(a - b) <= 1e-12*abs(b) if su(a) and su(b) else type(a) is type(b) and a == b
    return chigai, [f"頭の {p} = {h[p]!r}（{'流す版' if p in HOUSHIKI else '表'}は {v!r}）" for p, v in motome.items() if p in h and not onaji(h[p], v)], [f"頭の {p} が無い" for p in kake + [p for p in motome if p not in h]]
def atama_subete(q, n, nise=""):
    """記録を作った側の頭の全部で atama を当て、合わせる（ふつうは 1 本）"""
    r = [atama(h, n, nise) for h in q.heads or [q.head]]; return tuple(list(dict.fromkeys(x for y in r for x in y[i])) for i in range(3))
def han_subete(q):
    """記録を作った側の頭の全部の、版の違い。頭の 1 行目が読めない走りと、空・書きかけの記録は、ここでは数えない（前の方は別に扱う）"""
    if q.fumei: return []
    return list(dict.fromkeys(x for h in q.heads or [q.head] for x in han_chigai(h, q)))
def dan1_han(okiba, m, nise=""):
    """段 1 の 4 本の版と設定（8190009453 の 4、8191212943）。--mae が読んだ記録と同じ物（SHA-256）だけから、記録を作った側の頭を照らす。札は --mae のまま。戻り：(版の違う走り, 頭が読めず FAIL でもない走り, 頭が読めない走りの全部, 設定の違う走り)"""
    hc, fm, yomenai, settei = {}, [], [], []
    for n in DAN[1]:
        f = f"{okiba}/{nise}{n}/log"; moto = toru(m, "hashiri", n, "log_sha256")
        if os.path.exists(f) != (moto is not None): raise SystemExit(f"段 1 の走り {n} の記録の有る無しが、--mae の読んだ時と違う")
        if moto is None: continue
        q = Kiroku(f)
        if q.sha != moto: raise SystemExit(f"段 1 の走り {n} の記録が、--mae の読んだ物と違う")
        if q.fumei: yomenai.append(n)
        if q.fumei and m["fuda"][n] != "FAIL": fm.append(n)
        if atama_subete(q, n, nise)[1]: settei.append(n)
        if han_subete(q): hc[n] = han_subete(q)
    return hc, fm, yomenai, settei
class Hashiri:
    """走り 1 本の読み。量はどれも、欄がそろわなければ None（欠けは s.kake に名指す）"""
    def __init__(s, n, d, nise=""):
        s.n, s.d = n, d + "/" + nise + n; s.k, s.drop, s.N, s.M, s.m, s.aite = kata(n); s.kake, s.q, s.sen, s.kiroku, s.chuui, s.D = [], None, {}, {}, [], None; s.fuda = None; s.settei, s.koe = [], []
        if not os.path.exists(s.d + "/log"): s.fuda = ("NOT RUN", None, ["走りの記録が無い（流していない）"]); s.E = s.SK = s.hi = None; return
        s.q = q = Kiroku(s.d + "/log"); s.chigai, s.settei, a = atama_subete(q, n, nise); s.kake += a; s.koeru(); s.t = [k/s.M for k in range(s.M + 1)]
        if q.fumei: s.kake.append("頭の 1 行目が読めない（版は照らせない）")
        if q.futatsu: s.kake.append("頭が 2 本以上在り、中身が違うか、間に歩の記録が在る")
        s.han = han_subete(q); h = q.head or {}; s.han_sha, s.start = h.get("sha256"), h.get("start_sha256")      # 版の違いは札に入れず、組の語を止める。始めの状態の SHA は並べるだけ
        if s.han: s.chuui.append("走りの版（頭の台本の SHA-256）が Y と違う：" + "・".join(s.han))
        if q.koware: s.kake.append(f"壊れた行 {q.koware[:5]}（{len(q.koware)} 行）")
        if q.end is None: s.kake.append("終わりの欄（done）が無い")
        if len(q.r) != s.M + 1: s.kake.append(f"rec が {len(q.r)} 行（{s.M + 1} 行のはず）")
        s.owari = q.end is not None and len(q.r) == s.M + 1 and not q.koware
        h = toru(q.head, "sha256", "kotei980.json")
        if h != KOTEI: s.chuui.append("頭に在る kotei980.json の SHA-256 が、流す版 1ac5b366 の物と違う（か、無い）：eps を確かめていない")
        if q.nan_hoka: s.chuui.append(f"線に使わない欄に、有限でない数（{len(q.nan_hoka)} 個）：{q.nan_hoka[:8]}")
        s.E = s.SK = s.hi = s.K = None
        if s.chigai: return                               # この紙の走りでない：値を使わない
        s.ryou()
    def koeru(s):
        """読めた行に在る線の超えを、そろっていない記録でも全部並べる：{sen, k, t, ran, chi, sen_no_chi}。線 12 の許し ΣK_n は、読めた歩の分だけを足し、抜けが在れば書く"""
        q, M = s.q, s.M; yu = lambda v: su(v) and math.isfinite(v); w = lambda sen, k, ran, chi, li, **z: s.koe.append(dict(sen=sen, k=k, t=k/M if su(k) else None, ran=ran, chi=chi, sen_no_chi=li, **z)); R = {}
        for a in q.yometa:
            k = a.get("k"); R.setdefault(k if type(k) is int else None, a)
            for p in TOMARU:
                v, li = toru(a, "stop", p), toru(q.lines, p)
                if yu(v) and yu(li) and v > li: w("15", k, "stop." + p, v, li)
            if yu(a.get("bad_w")) and a["bad_w"] != 0: w("15", k, "bad_w", a["bad_w"], 0)
            if s.aite is None:
                for p in ("dumax_L", "dumax_H"):
                    if yu(a.get(p)) and a[p]/UA > SEN13: w("13", k, p + " ÷ |U|", a[p]/UA, SEN13)
        if s.aite is None: return
        def E(k): a, b = toru(R.get(k + 1), "kn", "before_U") if k < M else toru(q.end, "E_next", 1), toru(R.get(k), "surf_U"); return a + b if yu(a) and yu(b) else None
        def K(j):
            a = R.get(j); v = [toru(a, *p) for p in (("kn", "before_U"), ("kn", "after_U"), ("dsurf",), ("E_step", "visc"), ("kn", "n_pts"), ("kn", "n_curve"), ("kn", "work_s_U"), ("kn", "work_e_U"), ("kn", "sg"), ("kn", "mu"), ("kn", "dA"))]
            if not all(yu(x) for x in v): return None
            b, c, d, e, n, m, ws, we, sg, mu, dA = v; return (b + c + abs(d) + abs(e))*(n + 2*m)*2.**-53 + (2*abs(ws) + abs(we)) + abs(sg*mu*dA)
        e0, y, nuke = E(0), 0., 0
        if e0 is None: return
        for k in range(M + 1):
            if k: z = K(k); y, nuke = (y + z, nuke) if z is not None else (y, nuke + 1)
            v = E(k)
            if v is not None and not v <= AMARI*e0 + y: w("12", k, "𝓔′", v, AMARI*e0 + y, **({"ΣK_n の抜けた歩": nuke} if nuke else {}))
    def narabe(s):
        """超えの短い字（全部は JSON の koe）"""
        o = {}; [o.setdefault((x["sen"], x["ran"]), []).append(x) for x in s.koe]; return [f"線 {a} の超え：{b}（{len(v)} 歩）" + "・".join(f"歩 {x['k']}・値 {x['chi']:.6g}・線 {x['sen_no_chi']:.6g}" for x in v[:5]) for (a, b), v in o.items()]
    def retsu(s, na, f, k0, kazoe=True):
        """歩 k0..M の欄の列。1 つでも欠ければ None"""
        o = [f(a) for a in s.q.r[k0:]]
        if len(s.q.r) != s.M + 1 or not all(su(v) for v in o): kazoe and s.kake.append(f"欄 {na}"); return None
        return np.array(o, float)
    def ryou(s):
        q, M = s.q, s.M; r = lambda na, *p, k0=1: s.retsu(na, lambda a: toru(a, *p), k0); kn = {p: r("kn." + p, "kn", p) for p in KN + KN_KIROKU}; kn.update({p: s.retsu("kn." + p, lambda a: toru(a, "kn", p), 1, s.aite is not None) for p in KN_TSUGI}); s.kake += [f"欄 kn.{p} に有限でない数（記録が出せない）" for p in (*KN_KIROKU, *(KN_TSUGI if s.aite else ())) if kn[p] is not None and not np.isfinite(kn[p]).all()]; su_ = r("surf_U", "surf_U", k0=0); ds, vi, bw = r("dsurf", "dsurf"), r("E_step.visc", "E_step", "visc"), r("bad_w", "bad_w"); dl, dh = r("dumax_L", "dumax_L", k0=0), r("dumax_H", "dumax_H", k0=0); st = {p: r("stop." + p, "stop", p) for p in TOMARU}; en = toru(q.end, "E_next", 1)
        if not su(en): s.kake.append("E_next"); en = None
        ln = {p: toru(q.lines, p) for p in TOMARU}; s.kake += [f"lines.{p}" for p in TOMARU if not su(ln[p])]; aru = lambda *v: all(x is not None for x in v)
        if aru(kn["before_U"], su_, en): s.E = np.r_[kn["before_U"], en] + su_           # 𝓔′(t_k) = rec[k+1].before_U + rec[k].surf_U、終わりは E_next[1] + rec[M].surf_U
        k = kn
        if aru(k["before_U"], k["after_U"], ds, vi, k["n_pts"], k["n_curve"], k["work_s_U"], k["work_e_U"], k["sg"], k["mu"], k["dA"]):
            s.K = (k["before_U"] + k["after_U"] + np.abs(ds) + np.abs(vi))*(k["n_pts"] + 2*k["n_curve"])*2.**-53 + (2*np.abs(k["work_s_U"]) + np.abs(k["work_e_U"])) + np.abs(k["sg"]*k["mu"]*k["dA"]); s.SK = np.r_[0., np.cumsum(s.K)]      # SK[k] = Σ_{n<k} K_n
        if aru(dl, dh): s.hayai = np.maximum(dl, dh); s.hi = s.hayai/UA
        # ---- 線 15（止まらない）
        w = {p: float(np.max(st[p]/ln[p])) if ln[p] > 0 else math.inf for p in TOMARU if st[p] is not None and su(ln[p])}; s.koeta = [x for x in s.koe if x["sen"] == "15"]
        s.sen["15"] = dict(ateru=True, **{"pass": q.end is not None and len(q.r) == M + 1 and not q.died and not s.koeta and all(st[p] is not None and su(ln[p]) and bool((st[p] <= ln[p]).all()) for p in TOMARU) and bw is not None and bool((bw == 0).all())}, worst=max(w.values()) if w else None, worst_nani="stop ÷ lines の最大", stop_hi=w, bad_w_max=None if bw is None else float(bw.max()), done=q.end is not None, rec=len(q.r), rec_hazu=M + 1, soto_kazu=len(s.koeta))
        # ---- 滴の動き（終わりの状態）と cells
        s.c = [toru(a, "cells") for a in q.r[1:]]; ok = all(isinstance(c, list) and len(c) == 2 and all(type(v) is int for v in c) for c in s.c)
        if not ok: s.kake.append("欄 cells")
        s.ugoki = None
        if s.owari:
            import d_g7a as DG
            try:
                c, _, m = DG.jotai(s.d, M); s.ugoki = float(c.mean().real + m[0]/s.N - .5)
            except (DG.HiYuugen, DG.Kake) as e: s.kake.append(str(e))
            a = [k for k in range(1, M + 1) if ok and (m := DG.cells(s.d, k)) is not None and m != s.c[k - 1]]      # 同じ走りの中の食い違いだけを数える。走りの間の違いは数えない（戻してから読む）
            if a: s.kake.append(f"状態の cells が、同じ走りの記録と違う：歩 {a[:5]}（{len(a)} 歩）")
        s.st, s.kn, s.vi, s.en = st, kn, vi, en
        # ---- 残りの和 Σe_n（前の表の 1.3 節）
        s.zan = None; h = q.head or {}
        if aru(k["dual_s"], k["dual_e"], vi, st["theta"], st["map"]): mi, mo = MU[s.drop, s.m]; g = np.sqrt((1000. if s.drop == "h" else 1.)*np.maximum(vi, 0.)*M/min(mi, mo)); s.zan = float(np.sum(2*k["dual_s"] + k["dual_e"] + g*(st["theta"] + st["map"])))
    def owatta(s): return s.q is not None and not s.chigai and not s.settei and s.owari and s.E is not None and bool(np.isfinite(s.E).all()) and not s.q.died
    def tsukeru(s, A):
        """線・記録・札。A = 比べる無しの走り（Hashiri）か None。D は先に s.D に入れておく"""
        if s.fuda: return
        q, M, W = s.q, s.M, []; s.E0 = None if s.E is None else float(s.E[0])
        ok = lambda v: v is not None and bool(np.isfinite(v).all())
        if s.aite is None: s.sen["12"] = dict(ateru=False)
        elif not s.chigai:
            z = dict(ateru=True, **{"pass": None}, worst=None)
            if ok(s.E) and ok(s.SK):
                y = AMARI*s.E[0] + s.SK; d = s.E - y; soto = np.nonzero(~(s.E <= y))[0]; j = int(np.argmax(d)); z.update({"pass": not len(soto)}, worst=float(np.max((s.E - s.SK)/s.E[0])) if s.E[0] > 0 else None, worst_nani="max_k (𝓔′(t_k) − Σ K)/𝓔′(0)。線は 1.001", sa_max=float(d[j]), sa_k=j, sa_t=s.t[j], soto_kazu=len(soto), soto_k=[int(x) for x in soto[:5]], soto_t=[s.t[x] for x in soto[:5]])
            s.sen["12"] = z
        if s.aite: s.sen["13"] = dict(ateru=False)
        elif not s.chigai:
            z = dict(ateru=True, **{"pass": None}, worst=None)
            if ok(s.hi): soto = np.nonzero(~(s.hi <= SEN13))[0]; j = int(np.argmax(s.hi)); z.update({"pass": not len(soto)}, worst=float(s.hi[j]), worst_nani="max_k max|u − U|/|U|。線は 1e-9", k=j, t=s.t[j], soto_kazu=len(soto), soto_k=[int(x) for x in soto[:5]], soto_t=[s.t[x] for x in soto[:5]], zan_no_wa=s.zan)
            s.sen["13"] = z
        s.sen["14"] = dict(ateru=False)
        if not s.chigai: s.kiroku_(A)
        soto = [f"線 {i} の外（{s.n}、時刻 {s.sen[i]['soto_t'][0]:.4g} から {s.sen[i]['soto_kazu']} 歩）" for i in ("12", "13") if toru(s.sen.get(i), "pass") is False]
        # ---- 語の表（4.1 節。上から順）と、読みの順（ea294080 の 2 節）
        kowareta = "この組で壊れた"
        se = ["頭の設定が表と違う（P 統括の 1 行まで、組の語を付けない）：" + "・".join(s.settei)] if s.settei else []; koe = s.narabe() + [f"欄の名が決まらない、有限でない数の在る行 {x['gyou']}：…{x['ji'][max(0, x['ichi'] - 60):x['ichi'] + 60]}…" for x in q.kirehashi[:5]]
        yomenai = ["頭の 1 行目が読めない"] if q.fumei else []
        if s.chigai: return s.oku("INVALID", 1, yomenai + ["頭が、この紙と違う：" + "・".join(s.chigai)] + (["died も在る"] if q.died else []) + se + koe, P=True)
        if q.died: return s.oku("FAIL", 2, yomenai + [kowareta, f"止まった歩 {q.died.get('died')}：{q.died.get('why')}"] + ([f"有限でない数 {q.nan[:5]}"] if q.nan else []) + se + koe, P=True)
        if q.nan: return s.oku("FAIL", 2, yomenai + [kowareta, f"線に使う欄に、有限でない数（{len(q.nan)} 個）：{q.nan[:8]}"] + se + koe, P=True)
        if q.fumei or q.futatsu: return s.oku("INVALID", 1, se + list(dict.fromkeys(s.kake)) + koe, P=True)      # 8190009453 の 3・5（died と有限でない数は、上で FAIL）
        if q.end is None and not s.settei: return s.oku("NOT RUN", None, [f"done も died も無い（続いて読めた記録 {len(q.r)} 行、壊れた行 {len(q.koware)}。メモリ切れ・時間切れ・人が止めた・流れている途中のどれか）"] + koe, P=bool(koe))
        if s.aite:
            if A is None or not A.owatta(): s.kake.append(f"比べる無しの走り {s.aite} が、流れていないか終わっていない（か、頭が表と違う）")
            if isinstance(s.D, Exception) or s.D is None: s.kake.append(f"D(t)：{s.D or '出していない'}")
        if s.settei or s.kake: return s.oku("INVALID", 1, se + list(dict.fromkeys(s.kake)) + koe, P=bool(se or koe))
        if s.koeta: return s.oku("FAIL", 2, [kowareta] + koe, P=True)
        w = []
        if s.aite and s.E0 < HI3*A.Emax(): w.append(f"𝓔′(0) が、無しの走り {s.aite} の |𝓔′| の最大の 1000 倍より小さい（𝓔′(0) = {s.E0:.4g}、最大 {A.Emax():.4g}）")
        if not s.ugoki >= 1: w.append(f"滴が箱を 1 回横切っていない（動き {s.ugoki:.6g}）")
        if w: return s.oku("試しにならない", 3, w, ura=soto)
        if s.aite and s.SK[-1] > s.E0/HI4: return s.oku("読めない", 4, [f"ΣK_n が 𝓔′(0)/10000 を超える（ΣK_n = {s.SK[-1]:.4g}、𝓔′(0) = {s.E0:.4g}）"], ura=soto)
        if soto: return s.oku("FAIL", 5, soto)
        if s.fueru(): return s.oku("条件付き", 6, ["時刻 1 までは線の内。終わりで増える向きで、先は言えない"])
        s.oku("達成済み", 7, ["短い時間の頑健性を、基本版の範囲で"])
    def oku(s, f, g, w, ura=(), P=False): s.fuda = (f, g, w); s.chuui += [f"行 {g} が先に当たったが、{x}" for x in ura]; s.P = P or bool(ura)
    def Emax(s): return float(np.abs(s.E).max())
    def fueru(s): j = 3*s.M//4; return bool(s.E[-1] > s.E[0] and (np.diff(s.E[j:]) > 0).all())      # 最後の 1/4：k = 240…320、540…720
    def kiroku_(s, A):
        """3.3 節の記録。欠けは s.kake へ。乱れつきだけの物は、無しの走りでは「当てない」（補いの 4 節）"""
        M, o = s.M, s.kiroku; ok = lambda v: v is not None and bool(np.isfinite(v).all()); o["残りの和 Σe_n"] = s.zan; o["滴の動き"] = s.ugoki; o["cells が 0 でない"] = any(any(c) for c in s.c if isinstance(c, list)); o["𝓔′(0)"], o["𝓔′(1)"] = (float(s.E[0]), float(s.E[-1])) if s.E is not None else (None, None); o["ΣK_n"] = None if s.SK is None else float(s.SK[-1]); o["行 6 の形（𝓔′(1) > 𝓔′(0) で、最後の 1/4 がずっと増える）"] = s.fueru() if ok(s.E) else None
        na = ("D の比の最大", "継ぎ目の足しの和 ÷ 𝓔′(0)", "点ごとの速度の差の最大", "減り", "戻り")
        if s.aite is None: o.update({n: "当てない" for n in na}); return
        o.update({n: None for n in na}); waru = lambda a, b: a/b if b > 0 else "割れない"
        if isinstance(s.D, list) and len(s.D) == M + 1: j = int(np.argmax(s.D)); o[na[0]] = dict(hi=waru(s.D[j], s.D[0]), D_max=s.D[j], D0=s.D[0], k=j, t=s.t[j])
        if s.hi is not None:
            j = int(np.argmax(s.hayai)); a = A.hayai if A is not None and A.owatta() and A.hi is not None else None; o[na[2]] = dict(hajime=float(s.hayai[0]), saidai=float(s.hayai[j]), k=j, t=s.t[j], saidai_warU=float(s.hi[j]), nashi_onaji_toki=None if a is None else float(a[j]), ji="max|u′ − U| の値。max|u′ − u| との差は、同じ時刻の無しの走りの同じ欄（nashi_onaji_toki）以下")
        if not ok(s.E): return
        E, k, E0 = s.E, s.kn, float(s.E[0])
        if all(ok(k[p]) for p in ("before_U", "after_U", "sg", "L0", "L1")): z = np.r_[k["before_U"][1:] - k["after_U"][:-1] + k["sg"][1:]*(k["L0"][1:] - k["L1"][:-1]), s.en - k["after_U"][-1]]; a, b = float(z.sum()), float(z[z > 0].sum()); o[na[1]] = dict(wa=waru(a, E0), sei_no_wa=waru(b, E0), waru_mae=[a, b])
        j = int(np.argmin(E)); o[na[3]] = {"t = 0・.25・.5・.75・1": [waru(float(E[M*i//4]), E0) for i in range(5)], "saishou": waru(float(E[j]), E0), "k": j, "t": s.t[j], "waru_mae": [float(E[M*i//4]) for i in range(5)] + [float(E[j])]}
        if ok(s.SK):
            G = E - s.SK; a = np.minimum.accumulate(G)[:-1]; d = G[1:] - a; q = int(np.argmax(d)) + 1; p = int(np.argmin(G[:q])); x = float(E[q] - E[p] - (s.SK[q] - s.SK[p])); o[na[4]] = dict(sa=x, j=p, k=q, t_j=s.t[p], t_k=s.t[q], warE0=waru(x, E0), warEj=waru(x, float(E[p])))
    def dasu(s):
        f, g, w = s.fuda; o = dict(fuda=f, gyou=g, kekka={"FAIL": "未達", "条件付き": "条件付き", "達成済み": "達成済み"}.get(f, "判定不能"), wake=w, P_toukatsu_he=getattr(s, "P", False), sen=s.sen, kiroku=s.kiroku, chuui=s.chuui, koe=s.koe, kirehashi=s.q.kirehashi if s.q else [], settei_chigai=s.settei, log_sha256=s.q.sha if s.q else None, han_chigai=getattr(s, "han", []), han_sha256=getattr(s, "han_sha", None), start_sha256=getattr(s, "start", None))
        if s.q and not s.chigai: o["kurabe"] = dict(E=None if s.E is None else s.E.tolist(), SK=None if s.SK is None else s.SK.tolist(), hi=None if s.hi is None else s.hi.tolist(), D_hi=[v/s.D[0] for v in s.D] if isinstance(s.D, list) and s.D and s.D[0] > 0 else None, haba=getattr(s, "haba", None))
        if s.q and s.q.died: o["tomatta"] = dict(k=s.q.died.get("died"), why=s.q.died.get("why"), rec=len(s.q.r))
        return o
def kumi_no_go(f):
    """14 本（か、読んだ段）の語（4.3 節）"""
    if "FAIL" in f: return "未達"
    if any(x not in ("達成済み", "条件付き") for x in f): return "判定不能"
    return "条件付き" if "条件付き" in f else "全部線の内"
def yomu(okiba, dan=2, mae=None, gate=None, D=None, nise=""):
    """gate・D・nise は試しだけが渡す（名の頭 nise_ と、偽の門）。既定は本物の門。命令の口は段 2 だけ（dan=1 は、試しが基の組を作る時の形で、命令からは呼べない）"""
    sha = (gate or open_gate.require_open)(HAN, KUMI[dan]); sha1 = (gate or open_gate.require_open)(HAN, KUMI[1]) if mae else None      # 段 1 の頭も開くので、段 1 の許しの行も要る
    m = mae_no(mae, dan, nise); X = {n: Hashiri(n, okiba, nise) for n in DAN[dan]}
    for a in [n for n in DAN[dan] if kata(n)[5] is None]:                    # D：無しの走り 1 本ごとに、比べる走りをまとめて
        T = [n for n in DAN[dan] if kata(n)[5] == a and X[n].fuda is None and not X[n].chigai and not X[n].q.died and not X[n].q.nan and not X[n].settei and X[n].owari]
        if not T or not X[a].owatta(): continue
        import d_g7a as DG; _, d, N, M, _, _ = kata(a); o = (D or DG.retsu)(X[a].d, {n: X[n].d for n in T}, N, M, dict(L=1e-3 if d == "l" else 1000., H=1.), GA, RR)
        for n in T:
            X[n].D = o[n]                      # 欠け・壊れ・状態の有限でない数は、3.3 節の記録の欠け
            if len(o[n] if isinstance(o[n], list) else [0]*(M + 1)) != M + 1: X[n].D = DG.Kake("全部の歩で出ていない")
            elif isinstance(o[n], list) and not np.isfinite(o[n]).all(): X[n].D = DG.Kake("有限でない D")
    for n, x in X.items(): x.tsukeru(X.get(x.aite))
    for n, x in X.items():                                                   # 2 本の台本の合う幅（4.2 節の行 1、補いの 1 節）
        nk = [float(y.E[0]) for y in X.values() if y.aite == (x.aite or n) and y.E is not None and math.isfinite(y.E[0])]; e = float(x.E[0]) if x.aite and x.E is not None else min(nk) if not x.aite and nk else None
        x.haba = dict(E=None if e is None else 1e-9*e, SK=None if e is None else 1e-9*e, hi=1e-12, D_hi=1e-3, **({} if e is not None or x.aite else {"ji": "乱れつきの走りの 𝓔′(0) が無い：道具の走りの 𝓔′(0) の一番小さい物を使う（この台本は開かない）"}))
    hc1, fm, y1, sz1 = dan1_han(okiba, m, nise) if m else ({}, [], [], [])
    hc = {**hc1, **{n: x.han for n, x in X.items() if getattr(x, "han", [])}}; fm += [n for n, x in X.items() if x.q and x.q.fumei and x.fuda[0] == "INVALID"]; yomenai = y1 + [n for n, x in X.items() if x.q and x.q.fumei]; H = {n: x.dasu() for n, x in X.items()}; f = {n: h["fuda"] for n, h in H.items()}; zen = {**(m["fuda"] if m else {}), **f}; mada = [n for d in DAN for n in DAN[d] if n not in zen]; go = kumi_no_go(list(zen.values()) + ["まだ読んでいない"]*bool(mada)); fail = [n for n in zen if zen[n] == "FAIL"]; sc = [n for n, x in X.items() if x.settei]; sz = sz1 + sc; hk = (m["koe_no_hashiri"] if m else []) + [n for n, x in X.items() if x.koe and x.fuda[0] in ("NOT RUN", "INVALID")]; go = None if sz else go
    naru = sorted(n for n, h in H.items() if h["kiroku"].get("cells が 0 でない")) + (m["cells_naru"] if m else [])
    g7 = dict(go="未達" if fail else "判定不能", wake=["FAIL の走り：" + "・".join(fail) + "（B を待たない。残りを、流れている物も止める）"] if fail else ["B の 2 本が流れていない（NOT RUN）か、この紙では読んでいない"] + ([f"まだ読んでいない走り {len(mada)} 本"] if mada else []) + [f"{n}：{zen[n]}" for n in zen if zen[n] not in ("達成済み", "条件付き")])
    if sz: g7 = dict(go=None, wake=["頭の設定が表と違う走り：" + "・".join(sz) + "。P 統括の 1 行まで、組の語を付けない"] + ["FAIL の走り：" + "・".join(fail)]*bool(fail))
    if go in ("全部線の内", "条件付き") and not mada: g7["kaite_yoi"] = "P・Pε・Pμ の 14 本は、全部線の内"; g7["jouken"] = [n for n in zen if zen[n] == "条件付き"]
    if hc or fm: go = None; g7 = dict(go=None, wake=["走りの版が Y と違う走り：" + "・".join(hc) + "。多数決をせず、組の語を付けず P 統括へ"]*bool(hc) + ["頭の 1 行目が読めず、died の無い走り：" + "・".join(fm) + "。G7 の語を付けず P 統括へ"]*bool(fm) + ([g7["wake"][0]] if sz else []) + ["FAIL の走り：" + "・".join(fail)]*bool(fail))
    if yomenai: g7["wake"] = g7["wake"] + ["頭の 1 行目が読めない走り：" + "・".join(yomenai)]
    return dict(daihon="980_g7d2_yomi_a/yomu_g7d2a.py", han=dict(y=Y_BAN, chigai=hc, dan1="段 1 の 4 本の頭を照らした（--mae が読んだ記録と SHA-256 が同じ物）" if m else "段 1 の結果を重ねていない"), atama_yomenai=yomenai, mon_main_dan1=sha1, daihon_sha256={q: hashlib.sha256(open(f"{HERE}/{q}", "rb").read()).hexdigest() for q in ("yomu_g7d2a.py", "d_g7a.py")}, kami=KAMI, hyou=HYOU, ten=TEN, dan=dan, kumi=KUMI[dan], mon_main=sha, fuda=f, dan_no_go=None if sc or hc or fm else kumi_no_go(list(f.values())), juuyon=dict(go=go, fuda=zen, mada=mada), G7=g7, tomeru=bool(fail), hajimenai=bool(fail or hk), koe_no_hashiri=hk, settei_chigai=sz, yakusoku=dict(tomeru="FAIL：残りを、流れている物も止める（元の表の 5.4 節の 2）", hajimenai="NOT RUN・INVALID でも、線の超えが読めた走りが在る：残りを新しく始めず P 統括へ。流れている物は続ける（8170934305 の足す字 2）"), kime="P 統括 8170934305・8190009453・8191212943", cells_naru=naru, soeru=[dict(ji=t, hashiri=[n for n in DAN[1] + DAN[2] if any(n.startswith(q + "_") for q in a.split())] if a else "全部") for a, t in SOERU], chuui=["PL_l_24_1 は P と Pε の 1 本。2 つの証拠として数えない", "この JSON は台本 1 本の読み。2 本の語と値（kurabe の幅 haba）が合うまで、語は決まらない"], hashiri=H)
def mae_no(f, dan, nise):
    if f is None: return None
    if dan != 2: raise SystemExit("--mae は、段 2 を読む時だけ")
    m = json.load(open(f, encoding="utf-8"))
    if m.get("dan") != 1 or m.get("kumi") != KUMI[1] or set(m.get("fuda", {})) != set(DAN[1]) or m.get("hyou") != HYOU or m.get("daihon_sha256") != DAN1_DAIHON: raise SystemExit("--mae が、段 1 の台本 a（791bedce）の、この紙の段 1 の結果でない")
    return m
def kiyoi(v): return {str(k): kiyoi(q) for k, q in v.items()} if isinstance(v, dict) else [kiyoi(q) for q in v] if isinstance(v, (list, tuple)) else v.item() if isinstance(v, np.generic) else str(v) if isinstance(v, float) and not math.isfinite(v) or isinstance(v, Exception) else v
def tashikame():
    """値を開く前：表の字と crest/step の木が、名指した版か"""
    g = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, check=True).stdout
    if hashlib.sha256(g("show", KAMI["この紙"])).hexdigest() != HYOU: raise SystemExit("固定の表の SHA-256 が違う")
    if g("rev-parse", "HEAD:crest/step").decode().strip() != STEP_KI or g("status", "--porcelain", "--", "crest/step", "tools/ops", "design/checks/980_g7d2_yomi_a").strip(): raise SystemExit("crest/step の木が流す版と違うか、この台本・門・crest/step に commit していない差が在る")
def main(a=None):
    p = argparse.ArgumentParser(); p.add_argument("okiba"); p.add_argument("--out", required=True); p.add_argument("--mae", required=True); o = p.parse_args(a)
    if os.path.exists(o.out): raise SystemExit("--out のファイルがもう在る（上書きしない）")
    tashikame(); y_sha(); r = yomu(o.okiba.rstrip("/"), 2, o.mae)
    with open(o.out, "x", encoding="utf-8") as f: json.dump(kiyoi(r), f, ensure_ascii=False, indent=1, allow_nan=False)
    print("段 2：" + "・".join(f"{n} {v}" for n, v in r["fuda"].items())); print("段の語：", *(x or "付けない（頭の設定の違い）" for x in (r["dan_no_go"],)), "／14 本：", r["juuyon"]["go"] or "付けない", "／G7 の 1 枚：", r["G7"]["go"] or "付けない", "／残りを新しく始めない" if r["hajimenai"] else "", "／走りの版が Y と違う" if r["han"]["chigai"] else "", "／頭の 1 行目が読めない走りが在る" if r["atama_yomenai"] else "")
if __name__ == "__main__": main()
