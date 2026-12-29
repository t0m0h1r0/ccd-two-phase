"""#980 段 3（格子 48 の S0 の 2 本）の読みの台本 a・b の突き合わせ。1 回目は a e0f14601・b 3e43d49e、2 回目は a 7c80aa80・b 391311fe、3 回目は a be7b61bb・b d98bb778（1・2 回目の形は 799c7b07・f17e1672 のこのファイル）。作った入力と偽の門だけ。
awase_s48.py <oki> <kekka.json> [場合の名の頭 ...]
<oki>（この台本の外で用意する）：ki/（a・b の版の design/checks/980_s48_yomi_a・_b をそのまま置いた木）、moto/（8447b7bf の ba.py・a14.py・curve.py・t4.py・bn980.py）、kotei980.json（8447b7bf）、980_LINES.md（f3e581bf）
もとの入力は 2 つの形で作る：形 A = a の作り手（tameshi_s48_a.Make）、形 B = b の作り手（tsukuri_b.Moto を 1280 歩にした物）。足りない物だけを足す（ASHI に書く）。
場合は、もとの 1 本の写しを替えて作り、同じ置き場を a と b の両方に読ませる。期待の語は、表と決めの字から手で書いた物（どちらの台本からも取らない）。
初めに 2 本を別の過程でも流し、控え（np.load と曲線の量）を付けた同じ過程の読みと同じ事を確かめる。"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
os.environ["PATH"] = "/nai"          # git も gh も見つからない形
import sys, json, math, copy, time, shutil, hashlib, subprocess, importlib.util, resource
import numpy as np

OKI, OUT, ERABU = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), sys.argv[3:]
KI, KOTEI, HYOU = OKI + "/ki", OKI + "/kotei980.json", OKI + "/980_LINES.md"
DA, DB, OPS = KI + "/design/checks/980_s48_yomi_a", KI + "/design/checks/980_s48_yomi_b", KI + "/tools/ops"
L, H, M, NC, N, R = "S0_l_48_1", "S0_h_48_1", 1280, 32, 48, .26
sys.dont_write_bytecode = True
open(OPS + "/open_gate.py", "w").write('''import os
NISE = True
D = os.path.dirname(os.path.abspath(__file__))
def require_open(han, kumi, repo=None):
    open(D + "/kiroku.txt", "a").write(han + " " + kumi + "\\n")
    if han + " " + kumi not in open(D + "/yurushi.txt").read().splitlines(): raise SystemExit("NISE-MON: " + kumi)
    return "0" * 40
''')


def yurusu(s): open(OPS + "/yurushi.txt", "w").write(s)


def yomikomu(f, na):
    s = importlib.util.spec_from_file_location(na, f); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


def sha(f): return hashlib.sha256(open(f, "rb").read()).hexdigest()


t0 = time.time(); yurusu("")
a = yomikomu(DA + "/yomi_s48_a.py", "a_s48"); ta = yomikomu(DA + "/tameshi_s48_a.py", "ta_s48")
b = yomikomu(DB + "/yomi_b_s48.py", "b_s48"); ts = yomikomu(DB + "/tsukuri_b.py", "ts_s48"); Y = b.Y
for g in (lambda: a.gate(), lambda: Y.mon()(a.HYOU, a.GROUP)):
    try: g(); sys.exit("門が閉じていない")
    except SystemExit as e:
        if "NISE-MON" not in str(e): sys.exit("偽の門が使われていない：流さない")
try: subprocess.run(["git", "--version"]); sys.exit("git が見える")
except OSError: pass

# ---------------- もとの 4 本 ----------------
MOTO = OKI + "/moto_hon"; shutil.rmtree(MOTO, ignore_errors=True)
mk = ta.Make(a, None); ts.moto(OKI + "/moto"); ts.N, ts.NC, ts.M = N, NC, M
_ar = ts.MO["area"]; _am = {}
def menseki_moto(c):
    k = c.tobytes()
    if k not in _am: _am[k] = _ar(c)
    return _am[k]
ts.MO["area"] = menseki_moto
def moto_b(name):
    q = ts.Moto.__new__(ts.Moto); _i = ts.Moto.__init__
    q.__init__(name, a.A2.HYOU_SHA, a.KOTEI_SHA, 1.0)
    q.u = [0.] + [1e-13 * (.5 + .4 * math.sin(k / 50)) for k in range(1, M + 1)]; q.um = [10 * v for v in q.u]
    q.ds, q.de = [3e-16] * M, [2e-16] * M; return q
for n in (L, H):
    d = f"{MOTO}/A/{n}"; mk.write(d, n, mk.base())
    d = f"{MOTO}/B/{n}"; q = moto_b(n); q.write(d)
NAMA = f"{MOTO}/nama"          # 作り手のまま（足しなし）
shutil.copytree(f"{MOTO}/A", NAMA + "/A", copy_function=os.link); shutil.copytree(f"{MOTO}/B", NAMA + "/B", copy_function=os.link)
def kaku(f, s):
    if os.path.exists(f): os.remove(f)
    open(f, "w", encoding="utf-8").write(s)
def gyou(rows): return "".join((q if isinstance(q, str) else json.dumps(q)) + "\n" for q in rows)
GATE = "".join(json.dumps(dict(k=k, q=1e-15, qend=1e-15)) + "\n" for k in [1, *range(10, M + 1, 10)])
ASHI = {"A": "なし", "B": "頭の sha256 の 17 ファイル、deguchi.json の commit、gate.jsonl の 129 歩"}
for n in (L, H):
    d = f"{MOTO}/B/{n}"
    rows = [json.loads(l) for l in open(d + "/log")]; rows[0]["head"]["sha256"] = dict(a.FILES); kaku(d + "/log", gyou(rows)); kaku(d + "/gate.jsonl", GATE)
    q = json.load(open(d + "/deguchi.json")); q.update(log_sha256=sha(d + "/log"), gate_sha256=sha(d + "/gate.jsonl"), commit=a.HAN); kaku(d + "/deguchi.json", json.dumps(q, ensure_ascii=False, indent=1))
print(f"もと 4 本 {time.time() - t0:.0f} 秒", flush=True)

# ---------------- 別の過程（控え無し） ----------------
def betsu(hon, dai):
    o = OKI + "/out.json"
    for f in (o, o + ".shousai.json"):
        if os.path.exists(f): os.remove(f)
    t = time.time(); p = subprocess.run([sys.executable, "-I", "-B", dai, hon, KOTEI, HYOU, o], capture_output=True, text=True)
    q = json.load(open(o)) if os.path.exists(o) else None; s = json.load(open(o + ".shousai.json")) if os.path.exists(o + ".shousai.json") else None
    return dict(fugou=p.returncode, out=q, sai=s, err=p.stderr[-200:], byou=round(time.time() - t, 1))
FA, FB = DA + "/yomi_s48_a.py", DB + "/yomi_b_s48.py"
KEKKA = dict(ashi=ASHI, betsu={}, baai={}); nari = []
yurusu(f"{a.HYOU} 980-S-dan1\n{a.HYOU} 980-S-dan2"); t = [betsu(MOTO + "/A", f) for f in (FA, FB)]
KEKKA["betsu"]["門が閉じている（段 1・2 の許しだけ）"] = [dict(fugou=x["fugou"], kaita=x["out"] is not None) for x in t]
yurusu(f"{a.HYOU} {a.GROUP}")
SHUKU = lambda x, k: None if x["out"] is None else {n: ((x["out"]["runs"][n]["row"], x["out"]["runs"][n]["word"]) if k == "a" else (x["sai"][n]["row"], x["sai"][n]["word"])) for n in (L, H)}
BE = {}
for f in ("A", "B"):
    x, y = betsu(f"{MOTO}/{f}", FA), betsu(f"{MOTO}/{f}", FB); BE[f] = (x, y)
    KEKKA["betsu"][f"形 {f}"] = dict(a=SHUKU(x, "a"), b=SHUKU(y, "b"), kumi=[x["out"] and x["out"]["sheets"]["S"]["word"], y["out"] and y["out"]["sheets"]["S"]["word"]], byou=[x["byou"], y["byou"]], err=[x["err"], y["err"]])
print(json.dumps(KEKKA["betsu"], ensure_ascii=False), flush=True)

# ---------------- 控え（この台本の側だけ） ----------------
_load, KEPT, MEMO = np.load, {}, {}
class Z(dict):
    files = property(lambda s: list(s)); __enter__ = lambda s: s; __exit__ = lambda s, *x: None
def load(f, *x, **k):
    if not isinstance(f, (str, os.PathLike)): return _load(f, *x, **k)
    i = os.stat(f); key = (i.st_ino, i.st_mtime_ns, i.st_size)
    if key not in KEPT:
        with _load(f, *x, **k) as z: KEPT[key] = Z({n: np.array(z[n]) for n in z.files})
    return KEPT[key]
np.load = load
def hikae(mod, na, kagi):
    g = getattr(mod, na)
    def f(*x):
        k = (na,) + tuple(kagi(v) for v in x)
        if k not in MEMO: MEMO[k] = g(*x)
        return MEMO[k]
    setattr(mod, na, f); return g
by = lambda v: (v.dtype.str, v.tobytes()) if isinstance(v, np.ndarray) else v.c.tobytes() if hasattr(v, "sp") else v
CU = hikae(a.A1, "Curve", by); PQ = hikae(a.A1, "pressure_q", by); hikae(a.A1, "shape", by)
hikae(Y, "menseki", by); hikae(Y, "katachi", by); PB = hikae(Y, "atsuryoku", by); hikae(Y, "BN", by)


def yomu(hon, name):
    """同じ置き場を 2 本に読ませる。台本の関数の呼び方は、それぞれの main・judge のとおり"""
    r = a.judge_run(a.read_run(os.path.join(hon, name), name))
    q = b.Hashiri3(hon, name, a.A2.HYOU_SHA, KZ, a.KOTEI_SHA)
    b.ateru(q) if q.complete else b.nashi(q)
    b.go(q); return r, q
KZ = json.load(open(KOTEI, encoding="utf-8"))
def matome(r, q):
    li = lambda x: {k: x[k]["pass"] for k in ("5", "8")}; hoka = lambda x: any(v["pass"] is not None or v["worst"] is not None for k, v in x.items() if k not in ("5", "8"))
    sh = a.sheet_word({L: r}), b.kami_no_go([q])
    return dict(a=dict(row=r["row"], word=r["word"], sen=li(r["lines"]), w=[r["lines"][k]["worst"] for k in ("5", "8")], F=r["F"], pRA=r["p_RA_max"], pR=r["p_nominalR_max"], ident=r["ident_dn_max"], comp=r["complete"], hyou=r["hyou_ok"], kumi=sh[0]["word"], hoka=hoka(r["lines"]), note=r["note"][:300]),
                b=dict(row=q.row, word=q.word, sen=li(q.lines), w=[q.lines[k]["worst"] for k in ("5", "8")], F=q.F, pRA=q.pA, pR=q.pR, ident=q.ident, comp=q.complete, hyou=q.hyou_ok, kumi=sh[1]["word"], hoka=hoka(q.lines), note=(" / ".join(q.wake) + " | " + " / ".join(q.chui))[:300], kami=sh[1]["note"][:400]))
def chikai(x, y): return x is y or (x is not None and y is not None and (x == y or abs(x - y) <= 1e-14 or math.isclose(x, y, rel_tol=1e-9)))
for f in ("A", "B"):
    for n in (L, H):
        r, q = yomu(f"{MOTO}/{f}", n); x, y = BE[f]
        ok = json.loads(json.dumps(r)) == x["out"]["runs"][n] and json.loads(json.dumps(q.lines)) == y["out"]["runs"][n]["lines"] and (q.row, q.word, q.F, q.pA, q.pR, q.ident) == (y["sai"][n]["row"], y["sai"][n]["word"], *(y["out"]["runs"][n][k] for k in ("F", "p_RA_max", "p_nominalR_max", "ident_dn_max")))
        nari.append(ok); print("控えの有り無しで同じ" if ok else "控えで違う", f, n, flush=True)
if not all(nari): sys.exit("控えで値が替わった：止める")

# ---------------- 場合 ----------------
nan, inf = math.nan, math.inf; ue, shita = lambda v: math.nextafter(v, inf), lambda v: math.nextafter(v, 0.)
ROWS = {(f, n): [json.loads(l) for l in open(f"{MOTO}/{f}/{n}/log")] for f in "AB" for n in (L, H)}
C0 = _load(f"{MOTO}/A/{L}/s_000.npz")["c1"]


class Ba:
    """もとの 1 本の写し。rows（log の行）、rec(k)、head、npz(名, 配列)、dg（deguchi.json の後の替え）"""
    def __init__(s, f, n, d):
        s.f, s.n, s.d, s.dg, s.ato = f, n, d, [], []; s.rows = [copy.deepcopy(q) if ("rec" not in q) else q for q in ROWS[f, n]]; s.kae = set()
        os.makedirs(d); m = f"{MOTO}/{f}/{n}"
        for x in os.listdir(m):
            if x.endswith(".npz"): os.link(f"{m}/{x}", f"{d}/{x}")
            elif x != "log": shutil.copy(f"{m}/{x}", f"{d}/{x}")
    head = property(lambda s: s.rows[0]["head"])
    def rec(s, k):
        if k not in s.kae: s.rows[2 + k] = copy.deepcopy(s.rows[2 + k]); s.kae.add(k)
        return s.rows[2 + k]["rec"]
    def oku(s, k, v, *m):
        x = s.rec(k)
        for i in m[:-1]: x = x[i]
        if v == "KESU": del x[m[-1]]
        else: x[m[-1]] = v
    def npz(s, f, **k):
        with _load(f"{s.d}/{f}") as z: q = {n: np.array(z[n]) for n in z.files}
        q.update(k); os.remove(f"{s.d}/{f}"); np.savez(f"{s.d}/{f}", **{x: v for x, v in q.items() if v is not None})
    def kyokusen(s, ks, c, cm=None, area=True):
        """歩 ks の曲線を c（と途中の曲線を cm）に。同じ中身は link で置く"""
        d = {}
        for k in ks:
            for f, key, v in ((f"s_{k:03d}.npz", "c1", c), (f"st_{k:03d}.npz", "cm", c if cm is None else cm)):
                if key == "cm" and k == 0: continue
                if key in d: os.remove(f"{s.d}/{f}"); os.link(d[key], f"{s.d}/{f}")
                else: s.npz(f, **{key: v}); d[key] = f"{s.d}/{f}"
            if area: s.oku(k, menseki_moto(c), "area")
    def owari(s):
        kaku(s.d + "/log", gyou(s.rows))
        for g in s.ato: g(s.d)
        q = json.load(open(s.d + "/deguchi.json"))
        for k, f in (("log_sha256", "log"), ("gate_sha256", "gate.jsonl")):
            if os.path.exists(f"{s.d}/{f}"): q[k] = sha(f"{s.d}/{f}")
        for g in s.dg: g(q)
        json.dump(q, open(s.d + "/deguchi.json", "w"))


BAAI = []          # (名, 替え方, 期待の (行, 語) か None（字に無い）, 滴)
def baai(na, kae, ki, n=L): BAAI.append((na, kae, ki, n))
UCHI, MI, HAN, G1 = (None, None), (4, "未達"), (3, "判定不能"), (1, "判定不能")
def ren(*g):
    def f(s):
        for x in g: x(s)
    return f
rk = lambda k, v, *m: lambda s: s.oku(k, v, *m)
U = lambda v, k=9: rk(k, v, "u_rho")
def Fk(v):          # F をちょうど v に（1 歩の dual_e だけ。ほかの歩は 0）
    def f(s):
        for k in range(1, M + 1):
            r = s.rec(k); r["kn"]["dual_s"] = r["kn"]["dual_e"] = 0.; r["stop"]["theta"] = r["stop"]["map"] = 0.
        s.rec(77)["kn"]["dual_e"] = v
    return f
ku = lambda k0, *x: lambda s: s.kyokusen(range(k0, M + 1), mk.kei(*x))

baai("もと", lambda s: None, UCHI); baai("もと h", lambda s: None, UCHI, H)
# 線 5
for k in (0, 640, M):
    baai(f"線5 u 歩{k} ちょうど", U(1e-11, k), UCHI); baai(f"線5 u 歩{k} すぐ上", U(ue(1e-11), k), MI); baai(f"線5 u 歩{k} すぐ下", U(shita(1e-11), k), UCHI)
for x in ("umax_L", "umax_H"):
    for n in (L, H): baai(f"線5 {x} ちょうど {n[3]}", rk(5, 1e-9, x), UCHI, n); baai(f"線5 {x} すぐ上 {n[3]}", rk(5, ue(1e-9), x), MI, n)
baai("線5 u と速さ", ren(U(2e-11), rk(5, 2e-9, "umax_L")), MI)
# F・行 3
baai("行3 F ちょうど・線5外", ren(U(2e-11), Fk(1e-11)), MI); baai("行3 F すぐ上・線5外", ren(U(2e-11), Fk(ue(1e-11))), HAN); baai("行3 F すぐ下・線5外", ren(U(2e-11), Fk(shita(1e-11))), MI, H)
baai("行3 速さだけ外・F 大", ren(rk(5, 2e-9, "umax_H"), Fk(2e-11)), HAN, H); baai("F 大・線5 内", Fk(1e-9), UCHI)
baai("F 大・線5 内・線8 外", ren(Fk(1e-9), ku(640, 3, 2e-5)), MI); baai("F 大・線5・8 外（主の決め）", ren(U(2e-11), Fk(2e-11), ku(640, 3, 2e-5)), HAN); baai("F 小・線5・8 外", ren(U(2e-11), ku(640, 3, 2e-5)), MI)
baai("F stop.theta だけで大", ren(U(2e-11), rk(5, 1e-3, "stop", "theta"), rk(5, 1e-13, "E_step", "visc")), HAN); baai("F 粘性の仕事が負", ren(U(2e-11), rk(5, -1e-20, "E_step", "visc")), MI)
af = lambda s: [s.oku(k, 1e308, "kn", "dual_s") for k in (5, 6)]; JU = (10, "判定不能")
baai("F あふれ・線5 内", af, JU); baai("F あふれ・線5 外", ren(U(2e-11), af), JU); baai("F あふれ・線8 外", ren(af, ku(640, 3, 2e-5)), JU); baai("F あふれ・線5・8 外", ren(U(2e-11), af, ku(640, 3, 2e-5)), JU, H)
baai("恒等式の差があふれる・線は内", rk(5, 1e308, "kn", "work_s"), JU); baai("恒等式の差があふれる・線5 外", ren(U(2e-11), rk(5, 1e308, "kn", "work_s")), JU)
# 線 8
for e, ki in ((.99e-12, UCHI), (1.01e-12, MI), (-.99e-12, UCHI), (-1.01e-12, MI)): baai(f"線8 面積 {e}", ku(640, 3, 0., 1 + e), ki)
baai("線8 面積 終わりの歩だけ", ku(M, 3, 0., 1 + 5e-12), MI); baai("線8 面積 歩1だけ", lambda s: s.kyokusen([1], mk.kei(3, 0., 1 + 5e-12)), MI)
for v, ki in ((.99e-5, UCHI), (1.01e-5, MI)): baai(f"線8 形 {v}", ku(640, 3, v), ki); baai(f"線8 形 {v} h", ku(1000, 3, v), ki, H)
def atsu(v):
    c8 = mk.kei(8, .9e-5); f = lambda x: abs(PQ(CU(c8), CU(mk.kei(8, x)), CU(c8), CU(c8)) * R - 1); lo, hi = 0., .1
    for _ in range(45): m = (lo + hi) / 2; lo, hi = (m, hi) if f(m) < v else (lo, m)
    cm = mk.kei(8, lo)
    def g(s): s.kyokusen(range(640, M + 1), c8); s.npz("st_700.npz", cm=cm)
    return g
for v, ki in ((.99e-6, UCHI), (1.01e-6, MI)): baai(f"線8 圧力 {v}", atsu(v), ki); baai(f"線8 圧力 {v} h", atsu(v), ki, H)
baai("線8 圧力 1.01e-6 と F 大・線5 外", ren(U(2e-11), Fk(2e-11), atsu(1.01e-6)), HAN)
def ido(s):          # 曲線が少し動く（形は重心から）
    s.kyokusen(range(1000, M + 1), C0 + 1e-5 * (1 + 1j))
baai("線8 中心だけ動く", ido, UCHI)
def masu(s, log=True, joutai=True):
    c = C0 - 3 / N
    if joutai: s.kyokusen(range(600, M + 1), c, area=False); s.npz("s_600.npz", cells=np.array([3, 0]))
    for k in range(600, M + 1):
        if joutai and k > 600: os.remove(f"{s.d}/s_{k:03d}.npz"); os.link(f"{s.d}/s_600.npz", f"{s.d}/s_{k:03d}.npz")
        if log: s.oku(k, [3, 0], "cells")
baai("cells がそろって替わる", masu, UCHI); baai("cells が log だけ替わる", lambda s: masu(s, True, False), G1); baai("cells が状態だけ替わる", lambda s: masu(s, False, True), G1)
baai("後の半分で速い（記録だけ）", lambda s: [s.oku(k, 5e-11, "umax_H") for k in range(700, M + 1)], UCHI)
# 有限でない数
KN = "work_s work_e dual_s dual_e drop dA mu L0 L1 sg n_pts n_curve".split(); RAN = [("u_rho",), ("umax_L",), ("umax_H",), ("area",), ("E",), ("dsurf",), ("work",), ("E_step", "before"), ("E_step", "after"), ("E_step", "visc"), ("stop", "theta"), ("stop", "map")] + [("kn", k) for k in KN]
for i, m in enumerate(RAN): baai("NaN " + ".".join(m), rk(5 + i, (nan, inf, -inf)[i % 3], *m), G1); baai("欠け " + ".".join(m), rk(5 + i, "KESU", *m), G1); baai("字 " + ".".join(m), rk(5 + i, "1e-13", *m), G1)
for m in RAN[:5]: baai("歩0 欠け " + m[0], rk(0, "KESU", *m), G1); baai("歩0 NaN " + m[0], rk(0, nan, *m), G1)
baai("NaN 線5 外の歩も在る", ren(U(2e-11), rk(99, nan, "u_rho")), G1); baai("NaN cells", rk(5, [nan, 0], "cells"), G1)
for m in (("e_L",), ("stop", "solve"), ("stop", "curve")): baai("使わない欄 NaN " + ".".join(m), rk(5, nan, *m), UCHI)
baai("NaN E_next", lambda s: s.rows[-1].update(E_next=[nan, 0.]), G1); baai("欠け E_next", lambda s: s.rows[-1].pop("E_next"), G1); baai("空 E_next", lambda s: s.rows[-1].update(E_next=[]), G1)
cn = C0.copy(); cn[3] = nan
for f, k in (("s_700.npz", "c1"), ("st_700.npz", "cm"), ("s_000.npz", "c1")): baai(f"状態 NaN {f} {k}", lambda s, f=f, k=k: s.npz(f, **{k: cn}), G1)
for f, k in (("s_1280.npz", "y1"), ("st_001.npz", "ym")): baai(f"状態 inf {f} {k}", lambda s, f=f, k=k: s.npz(f, **{k: np.array([0., inf])}), G1)
# 状態の形・型・欠け
for f, k in (("s_700.npz", "c1"), ("s_700.npz", "y1"), ("s_700.npz", "cells"), ("st_700.npz", "cm"), ("st_700.npz", "ym")): baai(f"状態 欄の欠け {f} {k}", lambda s, f=f, k=k: s.npz(f, **{k: None}), G1)
baai("状態 c1 の長さ", lambda s: s.npz("s_700.npz", c1=C0[:-1]), G1); baai("状態 cm の長さ", lambda s: s.npz("st_700.npz", cm=C0[:-1]), G1); baai("状態 c1 が実数", lambda s: s.npz("s_700.npz", c1=C0.real), G1); baai("状態 cells が小数の型", lambda s: s.npz("s_700.npz", cells=np.zeros(2)), G1); baai("状態 cells 3 つ", lambda s: s.npz("s_700.npz", cells=np.zeros(3, int)), G1); baai("状態 y1 が字", lambda s: s.npz("s_700.npz", y1=np.array(["a"])), G1); baai("状態 余りの欄", lambda s: s.npz("s_700.npz", t=np.zeros(1)), UCHI)
baai("状態 余りの欄が NaN", lambda s: s.npz("st_700.npz", t=np.array(nan)), G1); baai("始めの cells が 0 でない", lambda s: s.npz("s_000.npz", cells=np.array([1, 0])), G1)
kesu = lambda f: lambda s: s.ato.append(lambda d: os.remove(f"{d}/{f}"))
for f in ("log", "gate.jsonl", "deguchi.json", "s_000.npz", "s_1280.npz", "st_001.npz"): baai("ファイル無し " + f, kesu(f) if f != "deguchi.json" else "DEGUCHI", G1)
baai("ファイル無し bn.json", kesu("bn.json"), G1)
def hanbun(s): f = s.d + "/s_700.npz"; x = open(f, "rb").read(); os.remove(f); open(f, "wb").write(x[:len(x) // 2])
baai("状態が途中で切れた", hanbun, G1)
bnk = lambda **k: lambda s: kaku(s.d + "/bn.json", json.dumps({**json.load(open(s.d + "/bn.json")), **k}))
baai("bn.json の name が違う", bnk(name=H), G1); baai("bn.json の B_N が違う", bnk(B_N="1e-3"), None); baai("bn.json が読めない", lambda s: kaku(s.d + "/bn.json", "{"), G1); baai("bn.json の B_N が NaN", bnk(B_N="nan"), G1)
c2 = mk.coef(.5 + .5j + R * np.exp(1j * (mk.t + .02 * np.sin(2 * mk.t + .7))))
def hajime(c):
    def f(s): s.kyokusen(range(M + 1), c); s.head["start_sha256"] = hashlib.sha256(c.tobytes()).hexdigest()
    return f
baai("始めが不等間隔の円", hajime(c2), G1); baai("始めが半径 1+1e-8 の円", hajime(mk.coef(.5 + .5j + R * (1 + 1e-8) * np.exp(1j * mk.t))), G1); baai("始めが 1 節回った円", hajime(np.roll(C0, 1)), G1)
baai("log の area が状態と違う", rk(5, math.pi * R * R * (1 + 1e-8), "area"), G1); baai("log の area が 0", rk(5, 0., "area"), G1); baai("work が 0 でない", rk(5, 1e-20, "work"), G1); baai("kn.sg が違う", rk(5, .2, "kn", "sg"), G1)
baai("cells 3 つ", rk(5, [0, 0, 0], "cells"), G1); baai("cells 1 つ", rk(5, [0], "cells"), G1); baai("cells 無し", rk(5, "KESU", "cells"), G1); baai("桁の多い整数", rk(5, 10**400, "u_rho"), G1); baai("u_rho が整数の 0", rk(5, 0, "u_rho"), UCHI); baai("u_rho が真偽", rk(5, True, "u_rho"), G1); baai("u_rho が負", rk(5, -1e-9, "u_rho"), None)
# 頭
hd = lambda **k: lambda s: s.head.update(k)
CHI = dict(name=H, kind="S1", drop="h", pos="2", kazu=dict(file="x"), hyou="0" * 64, ten=256, kn=False, U=[1e-3, 0.], N=36, Nc=24, M=720, rL=1., rH=.001, muL=1e-4, muH=1e-4, NTH=1, SGM=.2, R=.25, center=[.51, .5], T=.5, tau=1e-3, force=True, load=True, CQ=.1, DEEP=1, start_sha256="0" * 64, sha256={})
for k, v in CHI.items(): baai("頭の違い " + k, hd(**{k: v}), G1); baai("頭の欠け " + k, lambda s, k=k: s.head.pop(k), G1)
for k in "rL rH muL muH SGM R T tau CQ N M".split(): baai("頭 NaN " + k, hd(**{k: nan}), G1); baai("頭 null " + k, hd(**{k: None}), G1)
baai("頭 center の NaN", hd(center=[nan, .5]), G1); baai("頭 start_sha256 が大文字", lambda s: s.head.update(start_sha256=s.head["start_sha256"].upper()), UCHI)
for k, v in dict(r=5., theta=.1, WT="x", WL=.1, notes=["x"]).items(): baai("頭 使わない欄 " + k, hd(**{k: v}), None)
for f in a.FILES: baai("頭 sha256 違い " + f, lambda s, f=f: s.head["sha256"].update({f: "0" * 64}), G1)
baai("頭 sha256 欠け theta.py", lambda s: s.head["sha256"].pop("theta.py"), G1); baai("頭 sha256 余り", lambda s: s.head["sha256"].update({"x.py": "0" * 64}), G1)
# 行の形
gy = lambda g: lambda s: setattr(s, "rows", g(s.rows))
died = dict(died=498, why="RuntimeError: stop line not reached"); end = dict(secs=1., cpu=1., peak_GB=1., E_next=[1e-30, 1e-30])
baai("died", gy(lambda q: q[:500] + [died]), G1); baai("died 書きかけ", gy(lambda q: q[:500] + ['{"died": 498, "wh']), G1); baai("died と線5 外", ren(U(2e-11), gy(lambda q: q[:500] + [died])), G1); baai("died の後に done", gy(lambda q: q + [died]), G1); baai("died と NaN", ren(rk(5, nan, "u_rho"), gy(lambda q: q[:500] + [died])), G1)
baai("途中（終わりの行なし）", gy(lambda q: q[:500]), G1); baai("途中 線5 外", ren(U(2e-11), gy(lambda q: q[:500])), G1); baai("done の行だけ無い", gy(lambda q: q[:-1]), G1); baai("paused で終わる", gy(lambda q: q[:500] + [dict(paused=497, **end)]), G1)
baai("paused・resumed の後に済む", gy(lambda q: q[:500] + [dict(paused=497, **end), dict(resumed=497)] + q[500:]), UCHI); baai("resumed だけ", gy(lambda q: q[:500] + [dict(resumed=497)] + q[500:]), UCHI)
baai("done 2 本", gy(lambda q: q + [q[-1]]), G1); baai("done の後に行", gy(lambda q: q + [dict(x=1)]), G1); baai("done の後に読めない行", gy(lambda q: q + ["{"]), G1); baai("done が false", gy(lambda q: q[:-1] + [{**q[-1], "done": False}]), G1); baai("途中に読めない行", gy(lambda q: q[:500] + ['{"rec": {'] + q[500:]), G1); baai("空の行", gy(lambda q: q[:500] + [""] + q[500:]), None)
baai("lines 無し", gy(lambda q: q[:1] + q[2:]), G1); baai("head 無し", gy(lambda q: q[1:]), G1); baai("head 2 本", gy(lambda q: q[:1] + q), G1); baai("head が 2 行め", gy(lambda q: [q[1], q[0]] + q[2:]), G1)
baai("歩が欠ける", gy(lambda q: q[:600] + q[601:]), G1); baai("歩が重なる", gy(lambda q: q[:600] + q[599:]), G1); baai("歩が入れ替わる", gy(lambda q: q[:600] + [q[601], q[600]] + q[602:]), G1); baai("歩 1281 が余る", gy(lambda q: q[:-1] + [dict(rec={**q[-2]["rec"], "k": 1281}), q[-1]]), G1); baai("歩 0 が無い", gy(lambda q: q[:2] + q[3:]), G1)
# 出口の記録・門
dg = lambda **k: lambda s: s.dg.append(lambda q: q.update(k)); dp = lambda k: lambda s: s.dg.append(lambda q: q.pop(k))
for k, v in dict(name=H, steps=720, log_sha256="0" * 64, gate_sha256="0" * 64, commit="1" * 40).items(): baai("出口の違い " + k, dg(**{k: v}), G1 if k != "commit" else None); baai("出口の欠け " + k, dp(k), G1 if k != "commit" else None)
baai("出口の commit が短い", dg(commit="8447b7bf"), None); baai("出口が並び", lambda s: s.dg.append(lambda q: s.__dict__.update(narabi=1)), G1)
gt = lambda g: lambda s: kaku(s.d + "/gate.jsonl", "".join(g(open(s.d + "/gate.jsonl").read().splitlines(True))))
baai("門 終わりが無い", gt(lambda q: q[:-1]), G1); baai("門 途中が無い", gt(lambda q: q[:50] + q[51:]), G1); baai("門 余り", gt(lambda q: q + ['{"k": 5}\n']), G1); baai("門 重なり", gt(lambda q: q + q[-1:]), G1); baai("門 順", gt(lambda q: [q[1], q[0]] + q[2:]), G1); baai("門 読めない行", gt(lambda q: q + ["{\n"]), G1); baai("門 空", gt(lambda q: []), G1)

# 2 回目に足した場合（直しで新しく生まれ得る違い）
bnt = lambda t: lambda s: kaku(s.d + "/bn.json", t); bnq = lambda s: json.load(open(s.d + "/bn.json"))
baai("bn.json が空", bnt(""), G1); baai("bn.json が並び", bnt("[]"), G1); baai("bn.json の name が無い", lambda s: bnt(json.dumps({k: v for k, v in bnq(s).items() if k != "name"}))(s), G1); baai("bn.json の B_N が無い", lambda s: bnt(json.dumps({k: v for k, v in bnq(s).items() if k != "B_N"}))(s), G1)
baai("bn.json の B_N が無限", bnk(B_N="+inf"), G1); baai("bn.json の B_N が数の NaN", bnk(B_N=nan), G1); baai("bn.json の B_N が null", bnk(B_N=None), G1); baai("bn.json の B_N が数でない字", bnk(B_N="x"), G1); baai("bn.json の B_N が 0", bnk(B_N="0.0"), UCHI)
baai("bn.json が 2 行", lambda s: bnt(json.dumps(bnq(s)) + "\n" + json.dumps(bnq(s)) + "\n")(s), G1); baai("bn.json の B_N が 1e400", bnk(B_N="1e400"), G1); baai("bn.json の B_N が真偽", bnk(B_N=True), G1); baai("bn.json 無しと線5 外", ren(U(2e-11), kesu("bn.json")), G1)
baai("head と lines が 2 本ずつ", gy(lambda q: q[:2] + q), G1); baai("head の 2 本めが途中", gy(lambda q: q[:500] + q[:1] + q[500:]), G1); baai("head の 2 本めが null", gy(lambda q: q[:500] + [dict(head=None)] + q[500:]), G1); baai("head 2 本と線5 外", ren(U(2e-11), gy(lambda q: q[:1] + q)), G1)
baai("状態 余りの欄が inf（s_）", lambda s: s.npz("s_000.npz", x=np.array([inf])), G1); baai("状態 t が NaN と線5 外", ren(U(2e-11), lambda s: s.npz("st_001.npz", t=np.array(nan))), G1); baai("状態 余りの欄が字", lambda s: s.npz("s_700.npz", x=np.array(["a"])), G1); baai("状態 余りの欄が真偽", lambda s: s.npz("s_700.npz", x=np.array([True])), G1)
baai("状態 余りのファイル s_1281", lambda s: os.link(s.d + "/s_1280.npz", s.d + "/s_1281.npz"), G1); baai("状態 余りのファイル s_1281 が NaN", lambda s: np.savez(s.d + "/s_1281.npz", c1=cn, y1=np.zeros(1), cells=np.zeros(2, int)), G1); baai("状態 書きかけの s_700.npz.tmp.npz", lambda s: open(s.d + "/s_700.npz.tmp.npz", "wb").write(b"x"), G1)
baai("頭 sha256 余りと線5 外", ren(U(2e-11), lambda s: s.head["sha256"].update({"x.py": "0" * 64})), G1); baai("頭 sha256 の値が大文字", lambda s: s.head["sha256"].update({"r3g.py": a.FILES["r3g.py"].upper()}), None); baai("頭 sha256 の値が null", lambda s: s.head["sha256"].update({"r3g.py": None}), G1)
baai("頭の違い kind と線5 外", ren(U(2e-11), hd(kind="S1")), G1); baai("頭の違い drop と died", ren(hd(drop="h"), gy(lambda q: q[:500] + [died])), G1)

# 3 回目に足した場合
oite = lambda f, moto="s_1280.npz": lambda s: os.link(f"{s.d}/{moto}", f"{s.d}/{f}")
for f, m in (("s_005.npz.tmp.npz", "s_005.npz"), ("st_000.npz", "st_001.npz"), ("st_1281.npz", "st_1280.npz"), ("s_5.npz", "s_005.npz"), ("s_abc.npz", "s_005.npz"), ("st_005.npz.tmp.npz", "st_005.npz")): baai("状態 外の名 " + f, oite(f, m), G1)
baai("状態 外の名と線5 外", ren(U(2e-11), oite("s_005.npz.tmp.npz")), G1); baai("状態 名が npz で終わらない s_005.npz.bak", oite("s_005.npz.bak"), UCHI); baai("状態 状態でない名 x_005.npz", oite("x_005.npz"), UCHI)
bns = lambda g: lambda s: bnt(g(json.dumps(bnq(s))))(s)
baai("bn.json 末尾の改行なし", bns(lambda t: t), UCHI); baai("bn.json 末尾の改行 1 つ", bns(lambda t: t + "\n"), UCHI); baai("bn.json 末尾が CRLF", bns(lambda t: t + "\r\n"), UCHI); baai("bn.json 末尾に空の行", bns(lambda t: t + "\n\n"), None); baai("bn.json 頭に空の行", bns(lambda t: "\n" + t + "\n"), None); baai("bn.json 末尾に空白", bns(lambda t: t + "  \n"), UCHI); baai("bn.json 字下げの数行", lambda s: bnt(json.dumps(bnq(s), indent=1))(s), None); baai("bn.json 末尾に空の行と線5 外", ren(U(2e-11), bns(lambda t: t + "\n\n")), None)
for v, ki in (("1.5e-10", UCHI), (1.5e-10, UCHI), (0, UCHI), (" 1.5e-10 ", None), ("1_0e-10", None), ("１.5", None), ("+1.5e-10", UCHI), ("-1.5e-10", None), ("1e-400", UCHI), ("1/3", G1), ("0x1p-3", G1), ("", G1), ("Infinity", G1), (10**400, G1), ([1.5], G1)): baai(f"bn.json B_N の形 {str(v)[:12]!r} {type(v).__name__}", bnk(B_N=v), ki)
def goukei(k):          # 歩 k だけ、恒等式の差が（b の式で）無限 − 無限になる
    def f(s): r = s.rec(k)["kn"]; r["L0"], r["L1"], r["work_s"] = -1.7e308, 1.7e308, -1e308
    return f
for k in (1, 700, M): baai(f"恒等式の差が NaN 歩{k}", goukei(k), JU)
baai("恒等式の差が NaN 歩700・線5 外", ren(U(2e-11), goukei(700)), JU); baai("恒等式の差があふれる 終わりの歩", rk(M, 1e308, "kn", "work_s"), JU); baai("恒等式の差があふれる 記録の側（E の前後）", lambda s: s.rec(700)["E_step"].update(before=-1.7e308, after=1.7e308), JU)
# 続きから流す道（run980.py の old・main の字）
baai("続き 歩0 の後", gy(lambda q: q[:3] + [dict(resumed=0)] + q[3:]), UCHI); baai("続き 終わりの歩の後（done の前）", gy(lambda q: q[:-1] + [dict(resumed=M)] + q[-1:]), UCHI); baai("続き 5 回", gy(lambda q: q[:3] + [dict(resumed=0)] + q[3:12] + [dict(resumed=9), dict(resumed=9)] + q[12:900] + [dict(resumed=897)] + q[900:-1] + [dict(resumed=M)] + q[-1:]), UCHI)
baai("続き 5 回と線5 外", ren(U(2e-11, 1000), gy(lambda q: q[:12] + [dict(resumed=9)] + q[12:])), MI); baai("続き head だけの後に切れた", gy(lambda q: q[:1] + q), G1); baai("続き head・lines の後に切れた", gy(lambda q: q[:2] + q), G1)
baai("門の欄が NaN", gt(lambda q: [q[0].replace("1e-15", "NaN"), *q[1:]]), UCHI)

nari, kazu = [], 0; B_DAKE = ("頭", "字", "歩0", "状態", "出口", "門", "ファイル", "bn", "始め", "歩")          # 作り手の形に依らない場合は、形 B だけで流す
for f in "AB":
    for i, (na, kae, ki, n) in enumerate(BAAI):
        if ERABU and not any(na.startswith(x) for x in ERABU) or not ERABU and f == "A" and na.startswith(B_DAKE): continue
        hon = f"{OKI}/ba/{f}{i:03d}"; shutil.rmtree(hon, ignore_errors=True); s = Ba(f, n, f"{hon}/{n}")
        if kae == "DEGUCHI": s.owari(); os.remove(s.d + "/deguchi.json")
        else:
            kae(s); s.owari()
            if hasattr(s, "narabi"): kaku(s.d + "/deguchi.json", "[]")
        try: x = matome(*yomu(hon, n))
        except BaseException as e: x = dict(ochita=type(e).__name__ + ": " + str(e)[:200])
        shutil.rmtree(hon); kazu += 1
        if "ochita" in x: kiri = "台本が落ちた"
        else:
            p, q = x["a"], x["b"]
            go = p["word"] == q["word"] and p["kumi"] == q["kumi"]; sen = p["sen"] == q["sen"] and p["comp"] == q["comp"] and p["hyou"] == q["hyou"]; at = all(chikai(u, v) for u, v in zip(p["w"], q["w"])) and all(chikai(p[k], q[k]) for k in ("F", "pRA", "pR", "ident"))
            kit = None if ki is None else [ki[1] == v["word"] and (ki[0] is None or ki[0] == v["row"]) for v in (p, q)]
            kiri = "語が違う" if not go else "行が違う" if p["row"] != q["row"] else "線・札が違う" if not sen else "値が違う" if not at else "同じ"
            if kit and not all(kit): kiri += "・期待と違う（" + "".join(c for c, k in zip("ab", kit) if not k) + "）"
            if p["hoka"] or q["hoka"]: kiri += "・当てない線に値"
        KEKKA["baai"].setdefault(na, {})[f] = dict(kiri=kiri, kitai=ki, **x)
        if kiri != "同じ": print(f"{f} {na}：{kiri}  " + (x.get("ochita") or f"a {x['a']['row']} {x['a']['word']} {x['a']['sen']} {x['a']['note'][:90]} || b {x['b']['row']} {x['b']['word']} {x['b']['sen']} {x['b']['note'][:90]}"), flush=True)

if not ERABU:
    # 作り手のまま（足しなし）
    for f in "AB":
        for n in (L, H): x = matome(*yomu(f"{NAMA}/{f}", n)); KEKKA["betsu"][f"作り手のまま {f} {n}"] = {k: [x[k]["row"], x[k]["word"], x[k]["note"][:200]] for k in "ab"}
    # 圧力の 2 つの式が割れる・有限でない（式の出す数を両方の台本で同じ数に差し替える）
    A0 = menseki_moto(C0); RA = math.sqrt(A0 / math.pi); hon = f"{MOTO}/A"; fa, fb = a.A1.pressure_q, Y.atsuryoku
    for na, q in (("R_A だけ外", None), ("名目だけ外", None), ("NaN", nan), ("inf", inf)):
        if q is None:          # 線をまたぐ所で、2 つの式の大小が割れる数を探す
            sg = 1 if (RA > R) == (na == "R_A だけ外") else -1; q = (1 + sg * 1e-6) / math.sqrt(R * RA); w = [abs(q * RA - 1) <= 1e-6, abs(q * R - 1) <= 1e-6]
        else: w = None
        a.A1.pressure_q, Y.atsuryoku = (lambda *x, q=q: q), b.D.yuugen(lambda *x, q=q: q); x = matome(*yomu(hon, L)); a.A1.pressure_q, Y.atsuryoku = fa, fb; KEKKA["baai"]["圧力の数の差し替え：" + na] = dict(A=dict(uchi_RA_R=w, **x)); kazu += 1
        print("圧力の差し替え", na, w, *[(x[k]["row"], x[k]["word"], x[k]["sen"]["8"]) for k in "ab"], flush=True)
    # 組の語：2 本の語の 16 通り
    go4 = dict(uchi=lambda s: None, midatsu=U(2e-11), yomenai=ren(U(2e-11), Fk(2e-11)), kake=gy(lambda q: q[:500])); e4 = {}
    for n in (L, H):
        for k, g in go4.items(): hon = f"{OKI}/ba/k"; shutil.rmtree(hon, ignore_errors=True); s = Ba("B", n, f"{hon}/{n}"); g(s); s.owari(); e4[n, k] = yomu(hon, n); shutil.rmtree(hon)
    dame = []
    for x in go4:
        for y in go4:
            p, q = a.sheet_word({L: e4[L, x][0], H: e4[H, y][0]}), b.kami_no_go([e4[L, x][1], e4[H, y][1]]); w = "未達" if "midatsu" in (x, y) else None if x == y == "uchi" else "判定不能"
            if not p["word"] == q["word"] == w: dame.append([x, y, p["word"], q["word"], w])
    KEKKA["kumi_16"] = dict(chigau=dame); print("組の語 16 通り、違い", dame)
kz = {}
for v in KEKKA["baai"].values():
    for x in v.values():
        if "kiri" in x: kz[x["kiri"]] = kz.get(x["kiri"], 0) + 1
KEKKA["kazu"] = dict(baai=len(BAAI), nagashita=kazu, wake=kz); u = resource.getrusage(resource.RUSAGE_SELF)
def seiri(v): return {k: seiri(x) for k, x in v.items()} if isinstance(v, dict) else [seiri(x) for x in v] if isinstance(v, (list, tuple)) else str(v) if isinstance(v, float) and not math.isfinite(v) else v
json.dump(seiri(KEKKA), open(OUT, "w", encoding="utf-8"), ensure_ascii=False, indent=0)
shutil.rmtree(MOTO); print(json.dumps(KEKKA["kazu"], ensure_ascii=False), f"{time.time() - t0:.0f} 秒、最大 {u.ru_maxrss / 2**20:.2f} GB")
