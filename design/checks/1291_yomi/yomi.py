"""#1291：止まった形 S の段 3（S0_l_48_1・S0_h_48_1）を、固定の表（f3e581bf の 980_LINES.md）から読む。
使い方：python -I yomi.py <走りの置き場（2 本の走りを持つ所）>
最初に open_gate を呼び、許しが無ければ何も開かない。置き場の道は出力に出さない。"""
import sys, os, json, math, hashlib, subprocess, tempfile, shutil
sys.dont_write_bytecode = True
TABLE = "f3e581bf41e6be8f880993bbf08a49eeed3b9954"; GROUP = "980-S-dan3"
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
sys.path.insert(0, REPO)
from tools.ops.open_gate import require_open
PERMIT = require_open(TABLE, GROUP)

import numpy as np

RUNS = ("S0_l_48_1", "S0_h_48_1")
L5_U, L5_MAX, L8_AREA, L8_SHAPE, L8_PRES, F_LIM = 1e-11, 1e-9, 1e-12, 1e-5, 1e-6, 1e-11
R, SIG, TEND = 0.26, 0.1, 1.0


def gshow(path):
    return subprocess.run(["git", "-C", REPO, "show", TABLE + ":" + path], check=True, capture_output=True).stdout


def load_curve_tools(tmp):
    for f in ("t4.py", "curve.py", "ba.py", "a14.py"):
        open(os.path.join(tmp, f), "wb").write(gshow("crest/step/" + f))
    sys.path.insert(0, tmp)
    import t4, curve
    return t4, curve


class Curve:
    """点の上の演算子（t4 の節点：半区間ごと Gauss 25）。節点の数ごとに基底を 1 度だけ作る"""
    cache = {}

    def __init__(s, c, t4):
        n = len(c)
        if n not in s.cache:
            sig, W = t4.nodes(n, 25)
            s.cache[n] = (W, np.stack([t4.pphi(sig - k, n) for k in range(n)], 1), np.stack([t4.pphi(sig - k, n, 1) for k in range(n)], 1))
        s.W, s.P, s.dP = s.cache[n]
        s.X = np.stack([s.P @ c.real, s.P @ c.imag], 1); s.Xp = np.stack([s.dP @ c.real, s.dP @ c.imag], 1)
        s.Nv = np.stack([s.Xp[:, 1], -s.Xp[:, 0]], 1); s.sp = np.hypot(s.Xp[:, 0], s.Xp[:, 1])

    def area(s):
        return 0.5*float(s.W @ (s.X*s.Nv).sum(1))


def shape_out(c, t4, evalz):
    """同じ面積の円（面積の中心のまわり）からの、曲線の一番大きい離れ／R"""
    o = Curve(c, t4); A = o.area()
    cen = [0.5*float(o.W @ (o.X[:, d]**2*o.Nv[:, d]))/A for d in (0, 1)]
    z = evalz(c, np.arange(64*len(c))/64)
    return float(np.max(np.abs(np.abs(z - complex(*cen)) - math.sqrt(A/math.pi))))/R


def pressure_out(c0, cm, c1, t4):
    """圧力の跳び ÷ (γ/R) − 1：(d·ḡ)/(n·d)·√(A/π) − 1"""
    a, b, m, h = Curve(c0, t4), Curve(c1, t4), Curve(cm, t4), Curve((c0 + c1)/2, t4)
    g = np.concatenate([(a.W*(a.Xp[:, d] + b.Xp[:, d])/(a.sp + b.sp)) @ a.dP for d in (0, 1)])
    n = np.concatenate([(h.W*h.Nv[:, d]) @ h.P for d in (0, 1)])
    M = m.P.T @ (m.P*(m.W*m.sp)[:, None])
    d = np.concatenate([np.linalg.solve(M, (m.W*m.Nv[:, q]) @ m.P) for q in (0, 1)])
    return float((d @ g)/(n @ d))*math.sqrt(a.area()/math.pi) - 1.0


def nonfinite(q, path, out):
    if isinstance(q, dict):
        for k, v in q.items(): nonfinite(v, path + (k,), out)
    elif isinstance(q, list):
        for v in q: nonfinite(v, path, out)
    elif isinstance(q, float) and not math.isfinite(q):
        out[".".join(path)] = out.get(".".join(path), 0) + 1


def num(r, *keys):
    v = r
    for k in keys: v = v[k]
    if isinstance(v, bool) or not isinstance(v, (int, float)): raise KeyError(".".join(keys))
    return float(v)


def read_run(root, name, M, t4, evalz, hyou):
    d = os.path.join(root, name); bad = []; o = dict(name=name)
    drop = name.split("_")[1]
    try:
        raw = open(os.path.join(d, "log"), "rb").read()
    except OSError:
        return dict(name=name, problems=["log が無い"], stopped=False)
    o["log_sha256"] = hashlib.sha256(raw).hexdigest()
    rows = []
    for line in raw.decode("utf-8", "replace").splitlines():
        try: rows.append(json.loads(line))
        except ValueError: bad.append("log に壊れた行")
    heads = [q["head"] for q in rows if "head" in q]
    rec = [q["rec"] for q in rows if "rec" in q]
    died = [q for q in rows if "died" in q]
    done = bool(rows) and bool(rows[-1].get("done"))
    o["stopped"] = bool(died) or not done
    if died: bad.append("自分で止まった（歩 %s）" % died[0]["died"])
    if not done: bad.append("done の行で終わっていない")
    nf = {}; nonfinite(rows, (), nf); o["nonfinite_fields"] = nf
    if len(heads) != 1:
        bad.append("head が 1 つでない"); o["problems"] = bad; return o
    h = heads[0]
    inner, outer = (1e-3, 1.0) if drop == "l" else (1.0, 1e-3)
    want = dict(name=name, kind="S0", drop=drop, pos="1", N=48, Nc=32, M=M, ten=64, NTH=2048, kn=True, U=[0.0, 0.0], rL=inner, rH=outer, muL=0.01, muH=0.01, SGM=SIG, R=R, center=[0.5, 0.5], T=TEND, theta=0.08, WT="mass", force=False, load=False, hyou=hyou)
    off = [k for k, v in want.items() if not (k in h and (str(h[k]) == v if k == "pos" else h[k] == v))]
    if off: bad.append("head の設定が表と違う：" + ",".join(off))
    o["head_mismatch"] = off
    if [r.get("k") for r in rec] != list(range(M + 1)):
        bad.append("歩の記録が %d 本（要る %d）か、順でない" % (len(rec), M + 1))
    o["records"] = len(rec)
    miss = {}
    def series(keys, start):
        a = []
        for r in rec[start:]:
            try: a.append(num(r, *keys))
            except (KeyError, TypeError):
                miss[".".join(keys)] = miss.get(".".join(keys), 0) + 1; a.append(math.nan)
        return np.array(a)
    u = series(("u_rho",), 0); uL = series(("umax_L",), 0); uH = series(("umax_H",), 0); A = series(("area",), 0)
    bw = [r.get("bad_w") for r in rec[1:]]
    if any(x is None for x in bw): miss["bad_w"] = sum(x is None for x in bw)
    if any(x for x in bw if x is not None): bad.append("bad_w（点が外へ出た）")
    qs, qe, th, mp, vi = (series(k, 1) for k in (("kn", "dual_s"), ("kn", "dual_e"), ("stop", "theta"), ("stop", "map"), ("E_step", "visc")))
    umax = np.maximum(uL, uH)
    def vmax(a):
        if len(a) == 0: return math.nan, None
        if not np.isfinite(a).all(): return math.nan, int(np.argmax(~np.isfinite(a)))
        return float(a.max()), int(a.argmax())
    o["u_rho_max"], o["u_rho_k"] = vmax(u)
    o["umax_max"], o["umax_k"] = vmax(umax)
    o["area_dev"], o["area_k"] = vmax(np.abs(A/A[0] - 1.0) if len(A) else A)
    # 記録だけ：後半の速さの最大 ÷ 前半
    if len(umax) == M + 1 and np.isfinite(umax).all():
        e = umax[:M//2 + 1].max(); o["late_over_early"] = float(umax[M//2:].max()/e) if e > 0 else None
    try:
        tau = float(h["tau"]); heavy = max(inner, outer)
        if not len(vi): raise ValueError
        if (vi < 0).any(): o["F_note"] = "散逸が負の歩が %d" % int((vi < 0).sum())
        with np.errstate(invalid="ignore"):
            g = np.sqrt(heavy*vi/(tau*0.01)); en = 2*qs + qe + g*(th + mp)
        o["F"] = float(en.sum()) if len(en) == M and np.isfinite(en).all() else math.nan
        o["F_parts"] = dict(sum_2qs_qe=float(np.sum(2*qs + qe)), sum_g=float(np.sum(g*(th + mp))))
    except (KeyError, ValueError, TypeError):
        o["F"] = math.nan
    # 状態から：形と圧力
    sh, pr, lost, cells_moved = [], [], 0, 0
    prev = None
    for k in range(M + 1):
        try:
            with np.load(os.path.join(d, "s_%03d.npz" % k)) as z:
                c = np.asarray(z["c1"]); cells = np.asarray(z["cells"])
            cells_moved += int(cells.any())
            sh.append(shape_out(c, t4, evalz) if np.isfinite(c).all() else math.nan)
        except Exception:
            lost += 1; sh.append(math.nan); c = None
        if k:
            try:
                with np.load(os.path.join(d, "st_%03d.npz" % k)) as z: cm = np.asarray(z["cm"])
                pr.append(pressure_out(prev, cm, c, t4) if prev is not None and c is not None and np.isfinite(cm).all() else math.nan)
            except Exception:
                lost += 1; pr.append(math.nan)
        prev = c
    if lost: bad.append("状態のファイルが読めない・無い（%d）" % lost)
    if cells_moved: bad.append("cells が 0 でない状態（%d）" % cells_moved)
    o["shape_max"], o["shape_k"] = vmax(np.array(sh))
    ap = np.abs(np.array(pr)); o["pressure_max"], o["pressure_k"] = vmax(ap)
    if o["pressure_k"] is not None: o["pressure_k"] += 1
    o["shape_ends"] = [sh[0], sh[-1]]; o["pressure_ends"] = [pr[0], pr[-1]]
    if miss: bad.append("欄が欠ける：" + ",".join("%s(%d)" % kv for kv in miss.items()))
    o["missing_fields"] = miss
    if nf: bad.append("有限でない数が記録に在る")
    for k in ("u_rho_max", "umax_max", "area_dev", "shape_max", "pressure_max", "F"):
        if not math.isfinite(o[k]): bad.append("%s が読めない" % k)
    o["problems"] = bad
    return o


def judge(o):
    def side(v, lim):
        if not (isinstance(v, float) and math.isfinite(v)): return "読めない"
        return "内" if v <= lim else "外"
    o["lines"] = {"5 ‖u‖_ρ": side(o.get("u_rho_max", math.nan), L5_U), "5 速さの最大": side(o.get("umax_max", math.nan), L5_MAX),
                  "8 面積": side(o.get("area_dev", math.nan), L8_AREA), "8 形": side(o.get("shape_max", math.nan), L8_SHAPE),
                  "8 圧力の跳び": side(o.get("pressure_max", math.nan), L8_PRES)}
    v = list(o["lines"].values())
    out5 = "外" in v[:2]
    if o["problems"]: o["word_row"] = "行 1 INVALID（判定不能）"
    elif out5 and o["F"] > F_LIM: o["word_row"] = "行 3 読めない（判定不能）。行 4 にも当たる"
    elif "外" in v: o["word_row"] = "行 4 FAIL（未達）"
    else: o["word_row"] = "当てた線は全部内（行 7・8 は (ア) の全部の組が要る）"
    return o


def run(root, M=1280, names=RUNS, hyou=None):
    tmp = tempfile.mkdtemp()
    try:
        t4, curve = load_curve_tools(tmp)
        if hyou is None: hyou = hashlib.sha256(gshow("design/checks/980_LINES.md")).hexdigest()
        res = []
        for n in names:
            try: res.append(judge(read_run(root, n, M, t4, curve.evalz, hyou)))
            except Exception as e:
                res.append(judge(dict(name=n, problems=["読みが止まった：" + type(e).__name__], stopped=False)))
        return res
    finally:
        shutil.rmtree(tmp)


if __name__ == "__main__":
    if len(sys.argv) != 2: raise SystemExit("使い方：yomi.py <走りの置き場>")
    res = run(sys.argv[1])
    print("許し：main %s、表 %s、組 %s" % (PERMIT[:8], TABLE[:8], GROUP))
    for o in res: print(json.dumps(o, ensure_ascii=False, allow_nan=True))
    print("まとめ：止まり %d、欠け（欄が欠ける走り）%d、INVALID %d" % (sum(bool(o.get("stopped")) for o in res), sum(bool(o.get("missing_fields")) for o in res), sum(o["word_row"].startswith("行 1") for o in res)))
