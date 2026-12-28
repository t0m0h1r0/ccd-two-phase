"""#952: the quadrature remainder delta of the first step (density ratio 100, grids 36 and 48, half-step stage, eta norm), split by the grid cells into ring / middle / cut.
Table and lines: 7ceef595 design/checks/952_LINES.md (nothing is added or changed here). delta = a^s - a^run is the first vector of 885_quad/quad.py (8f7f050f); quad.py and kernel.c are
taken from their git blobs and run as they are (quad.py up to `def count`, i.e. its definitions); the run's side is the gate script of the run, executed by quad.load_gate.

  python -B -I split.py tool  N NAME                          tool row: states made here (closed form); only pass/fail and counts are printed, no value is kept
  python -B -I split.py count N RUNDIR OUTDIR SHA256 NAME     the one run of grid N; opens RUNDIR/{s_000,st_001,s_001}.npz and gate.jsonl only after the permit line in main's docs/now.md
  python -B -I split.py read  OUTDIR NAME                     rows and word (sections 3 and 4) from the outputs of count; opens no state
The s-rule copy with cell numbers and the loads of the groups are made a part at a time (memory, 4 GB): same points in the same order, so the same bits (compare.py).
SHA256 = sha256 of this file as it passed the tool row. NAME = the ledger's reservation name (last argument, not used here). Python: requirements/cpu.lock."""
import os, sys, json, time, hashlib, inspect, math, subprocess, tempfile, shutil, resource

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE))); STEP = os.path.join(ROOT, "crest", "step")
TABLE = "7ceef5955efa13a88f9db296fe413988317613b3"
GROUP = "求積の残りの 3 分け（#952）の格子 36・48 の状態 s_000・st_001・s_001 と gate.jsonl の k = 1 の行"
BASE = "35a7a7c6"                                  # crest/step of the table
QUAD_REV = "8f7f050f"; BLOBS = {"quad.py": "d6e7c7ee", "kernel.c": "81171fb7"}
OPENED = {36: 1.555e-11, 48: 1.291e-11}; MS = {36: 54, 48: 96}; GRIDS = (36, 48); SS = (4, 8); G3 = ("輪", "中", "切")
WORD = {"0a": "読めない（測りが何もしなかった）", "0b": "読めない", "1": "輪", "2": "切れたセル", "3": "離れたセル", "4": "混ざり"}


class Stop(SystemExit): pass


# ---------------------------------------------------------------- pure part: shares, rows, word (tested by small.py)
def measure(t_of, Kz, total, parts, thin):
    """total: delta (all points at once); parts: {輪,中,切: delta_i}; thin: delta of the thin pieces. t_of(d) = the projected load of quad.dual, Kz its matrix."""
    t = t_of(total); w = np.linalg.solve(Kz, t)
    eta = lambda d: (lambda v: float(np.sqrt(max(np.linalg.solve(Kz, v) @ v, 0))))(t_of(d))
    with np.errstate(all="ignore"):
        e = np.float64(eta(total)); e2 = e*e
        share = lambda d: float(np.float64(t_of(d) @ w)/e2); ratio = lambda d: float(np.float64(eta(d))/e)
        rec = dict(eta=float(e), eta_i={g: eta(parts[g]) for g in G3}, s={g: share(parts[g]) for g in G3}, r={g: ratio(parts[g]) for g in G3},
                   rest={g: ratio(total - parts[g]) for g in G3}, eta_thin=eta(thin), s_thin=share(thin), r_thin=ratio(thin),
                   eta_sumdiff=eta(sum(parts[g] for g in G3) - total), sum_ratio=ratio(sum(parts[g] for g in G3) - total))
    rec["zero"] = {g: bool(not np.any(parts[g])) for g in G3}
    return rec


def finite(x):
    if isinstance(x, dict): return all(finite(v) for v in x.values())
    if isinstance(x, (list, tuple)): return all(finite(v) for v in x)
    return math.isfinite(x)


def judge(rec, N, s, main=True):
    """one grid, one rule: (row, reasons). main=False (tool row) leaves out the gate match and the opened eta."""
    a = []
    if rec["npts_s"] <= rec["npts_run"]: a.append("s 等分の点の数が走りの点の数以下")
    if rec["eta"] < 1e-13: a.append("eta(delta) < 1e-13")
    if all(rec["zero"].values()): a.append("組の delta_i が 3 つとも 0")
    if a: return "0a", a
    b = []
    num = [rec[k] for k in ("eta", "eta_i", "eta_thin", "eta_sumdiff", "s", "r", "s_thin", "r_thin", "wsum_phase", "bad_w", "wsum_group")] + ([rec["gate_rel"]] if main else [])
    if not finite(num): b.append("有限でない値")
    if main and not max(rec["gate_rel"].values()) <= 1e-8: b.append("門との eta・qend の相対の差 > 1e-8")
    if not rec["wsum_phase"] <= 1e-12 or rec["bad_w"] > 0: b.append("相ごとの重みの和の差 > 1e-12 か、場の無い所の点")
    if not rec["copy_same"]: b.append("points の写しが元とビットで違う")
    if not rec["wsum_group"] <= 1e-12: b.append("組ごと・相ごとの重みの和の差 > 1e-12")
    if not rec["counts_uncut"]: b.append("輪・中のセルの点の数が 144（144 s^2）でない")
    if not rec["cutset_same"]: b.append("切のセルの集合が弧の中点から拾った集合と違う")
    if not rec["neighbours_ok"]: b.append("輪・中と切の隣の関係が合わない")
    if any(rec["ncell"][g] == 0 for g in G3): b.append("組のセルが 0 個")
    if any(rec["zero"].values()): b.append("組の delta_i が全部の成分で 0")
    if not rec["totals_ok"]: b.append("組のセル・点の数の和が全体と合わない")
    if not rec["sum_ratio"] <= 1e-4: b.append("eta(sum delta_i - delta)/eta(delta) > 1e-4")
    if main and s == 4 and not abs(rec["eta"] - OPENED[N]) <= 1e-14: b.append("4 等分の eta(delta) が開いた値と合わない")
    if b: return "0b", b
    S, R = rec["s"], rec["r"]
    for row, g in (("1", "輪"), ("2", "切"), ("3", "中")):
        if S[g] >= .8 and all(R[o] <= .2 for o in G3 if o != g): return row, []
    return "4", []


def word(rows):
    """section 4. rows: {(N, s): row or None}."""
    miss = [k for k in ((n, s) for n in GRIDS for s in SS) if rows.get(k) is None]
    if miss or any(rows[n, s] in ("0a", "0b") for n in GRIDS for s in SS): return "読めない"
    if any(rows[n, 4] != rows[n, 8] for n in GRIDS): return "読めない（則で割れた）"
    if rows[36, 4] == rows[48, 4]: return WORD[rows[36, 4]]
    return "混ざり（格子で割れた）"


def thin_label(w, recs):
    """only for the word 切れたセル; recs: {(N, s): record}."""
    if w != WORD["2"]: return None
    x = [(recs[n, s]["s_thin"], recs[n, s]["s"]["切"]) for n in GRIDS for s in SS]
    if all(t >= .5*c for t, c in x): return "薄い片の分け前が切の半分以上"
    if all(t < .5*c for t, c in x): return "半分未満"
    return "割れた"


# ---------------------------------------------------------------- the step, the points, the groups
def git(*a): return subprocess.run(["git", "-C", ROOT, *a], check=True, capture_output=True).stdout


def own_sha(): return hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()


def step_unchanged():
    if git("diff", "--name-only", BASE, "--", "crest/step", ":!crest/step/README.md").strip() or git("status", "--porcelain", "--", "crest/step").strip():
        raise Stop("止まる：crest/step が表の版と違う")


def blob(name):
    path = "%s:design/checks/885_quad/%s" % (QUAD_REV, name)
    if not git("rev-parse", path).decode().startswith(BLOBS[name]): raise Stop("止まる：%s の blob が違う" % name)
    return git("cat-file", "blob", path)


def load_quad(N, rundir, work):
    """environment of go.sh / env.sh theoremA, kernel.c built as go.sh does, quad.py executed up to `def count`."""
    for k in ("NTH", "CASE3", "UPRIME", "CTRL", "CQ", "DEEP", "MID"): os.environ.pop(k, None)
    os.environ.update(N=str(N), NC=str(2*N//3), RHO="1e2", RV="1", CASE="tgs", WT="mass", PAD="1", NGQ="12", NGCT="24", XCROSS="1", R2DROPN="1", FINALPROJ="ne", R2ETA="0",
                      NTH=str(64*(2*N//3)), M=str(MS[N]), SHIFT="0")
    sys.dont_write_bytecode = True
    sys.path[:0] = [os.path.join(STEP, "setups", "stop_tau_h4"), STEP, os.path.join(STEP, "setups")]
    c = os.path.join(work, "kernel.c"); so = os.path.join(work, "kernel.so")
    open(c, "wb").write(blob("kernel.c"))
    subprocess.run(["gcc", "-O3", "-march=native", "-fcx-limited-range", "-fno-math-errno", "-shared", "-fPIC", "-o", so, c, "-lm"], check=True)
    os.environ["KERNEL"] = so
    gate = os.path.join(STEP, "setups", "ta_gate.py" if N == 36 else "stop_tau_h4/gate.py")
    src = blob("quad.py").decode(); head, sep, _ = src.partition("\ndef count("); assert sep
    sys.argv = ["quad.py", "lib", gate, rundir]
    q = {"__name__": "quad_885", "__file__": os.path.join(work, "quad.py")}; exec(compile(head, "quad.py@" + QUAD_REV, "exec"), q)
    return q, gate


def points_with_cells(G):
    """r3g.points with one more output per point: the number i*N + k of the cell (i, k) that made it. The text of the original, four substitutions."""
    src = inspect.getsource(G.points)
    for a, b in (("(hx*hy*w[:, None]*w[None, :]).ravel()))", "(hx*hy*w[:, None]*w[None, :]).ravel(), np.full(X.size, i*N + k)))"),
                 ("ww*(b - a)*(ie - ia)*wc) if hz", "ww*(b - a)*(ie - ia)*wc, np.full(ngc, i*N + k)) if hz"),
                 ("inn, ww*(b - a)*(ie - ia)*wc))", "inn, ww*(b - a)*(ie - ia)*wc, np.full(ngc, i*N + k)))"),
                 ("for j in range(3))", "for j in range(4))")):
        assert src.count(a) == 1, (a, src.count(a)); src = src.replace(a, b)
    ns = dict(G.points.__globals__); exec(compile(src, "points_with_cells", "exec"), ns); f = ns["points"]; f.__defaults__ = G.points.__defaults__
    return f


def points_in_blocks(G):
    """the copy of points_with_cells made a part at a time (memory): only the columns COLS of uncut cells and the cut cells list(cut.items())[CUTS]; returns the lists of pieces, not joined.
    Joined over the blocks in the order of blocks(), each phase is the point sequence of r3g.points (checked bit by bit in grid)."""
    src = inspect.getsource(G.points)
    for a, b in (("(hx*hy*w[:, None]*w[None, :]).ravel()))", "(hx*hy*w[:, None]*w[None, :]).ravel(), np.full(X.size, i*N + k)))"),
                 ("ww*(b - a)*(ie - ia)*wc) if hz", "ww*(b - a)*(ie - ia)*wc, np.full(ngc, i*N + k)) if hz"),
                 ("inn, ww*(b - a)*(ie - ia)*wc))", "inn, ww*(b - a)*(ie - ia)*wc, np.full(ngc, i*N + k)))"),
                 ("for i in range(len(xb) - 1):", "for i in COLS:"),
                 ("in cut.items():", "in list(cut.items())[CUTS]:"),
                 ("return {ph: tuple(np.concatenate([p[j] for p in P[ph]]) for j in range(3)) for ph in P}", "return P")):
        assert src.count(a) == 1, (a, src.count(a)); src = src.replace(a, b)
    ns = dict(G.points.__globals__); exec(compile(src, "points_in_blocks", "exec"), ns); f = ns["points"]; f.__defaults__ = G.points.__defaults__
    return f, ns


def loads_into(q):
    """quad.cloads with the one change that the stage load is added into a given array: consecutive parts of a point sequence give the bits of one call on the whole."""
    head = blob("quad.py").decode(); src = "def cloads(" + head.split("\ndef cloads(")[1].split("\ndef dual(")[0]
    for a, b in (("def cloads(pts,", "def cloads_into(INTO, pts,"), ("a = np.zeros(Sm.ndof)", "a = INTO")):
        assert src.count(a) == 1, (a, src.count(a)); src = src.replace(a, b)
    exec(compile(src, "cloads_into", "exec"), q)
    return q["cloads_into"]


def cut_from_arcs(G, c, N):
    """the cells of `cut` of r3g.points (not returned there), made again from the midpoints of the arcs."""
    R, evalz, roots = G.R, G.evalz, G.r3fast.roots
    cv = R.Curve(c, N); xb, yb = G.lines([(0, 0)], 0), G.lines([(0, 0)], 1); assert len(xb) == N + 1 and len(yb) == N + 1
    sg = [float(j) for j in range(len(c))]
    for comp, mono, br in (("real", cv.mono, xb), ("imag", cv.monoy, yb)):
        for j, a, b, va, vb in mono:
            lo, hi = min(va, vb), max(va, vb); q = getattr(cv.polys[j], comp); sg += [j + roots(q, a, b, g) for g in br[(br > lo) & (br < hi)]]
    sg = np.unique(sg); sg = sg[np.r_[True, np.diff(sg) > 1e-14]]; out = set()
    for a, b in zip(sg, np.r_[sg[1:], sg[0] + len(c)]):
        z = evalz(c, (a + (b - a)*np.linspace(0, 1, 9)) % len(c)); out.add((int(np.searchsorted(xb, z[4].real) - 1), int(np.searchsorted(yb, z[4].imag) - 1)))
    m = np.zeros((N, N), bool)
    for i, k in out: m[i, k] = True
    return m.ravel()


def near(m, N):
    """cells with a face or corner neighbour in m (periodic)."""
    m = m.reshape(N, N); o = np.zeros_like(m)
    for di in (-1, 0, 1):
        for dk in (-1, 0, 1):
            if di or dk: o |= np.roll(m, (di, dk), (0, 1))
    return o.ravel()


def neighbour_check(groups, cut, N):
    """cell by cell: every ring cell has a cut neighbour, no middle cell has one."""
    c = cut.reshape(N, N)
    has = lambda i, k: any(c[(i + a) % N, (k + b) % N] for a in (-1, 0, 1) for b in (-1, 0, 1) if a or b)
    return all(has(*divmod(int(j), N)) for j in np.nonzero(groups["輪"])[0]) and not any(has(*divmod(int(j), N)) for j in np.nonzero(groups["中"])[0])


def grid(q, N, main, emit, keep_test=False):
    """the whole path of one grid. emit(record) once per s. Returns the records {s: record} and, in the tool row, the result of the one-group-only tests."""
    g, G, T3 = q["g"], q["G"], q["T3"]; SEQ = q["SEQ"]; t0 = time.process_time()
    SEQ.clear(); o, L = g["one"](1); assert len(SEQ) == 2; ga = q["gate_line"](1); gate_rel = {u: abs(o[u]/ga[u] - 1) for u in ("eta", "qend")}
    gq, Bm = L["q"], L["Bm"]; dv = {p: L["V0"][p] - L["Vm"][p] for p in "LH"}; cp = L["cp"]
    for u in ("B0", "B1", "X", "xx", "Mm", "e", "e_"): L.pop(u, None)
    Z, Kz, T_, Ez = L["Z"], L["Kz"], L["T_"], L["Ez"]
    def t_of(d):
        rz = Z.T @ d; return rz - T_ @ np.linalg.solve(Ez.T @ T_, Ez.T @ rz)
    orig = G.points; cells = points_with_cells(G); part, part_ns = points_in_blocks(G); into = loads_into(q)
    def digest(P):
        """bits of the points and weights (first three arrays of each phase)."""
        h = hashlib.sha256()
        for p in "LH":
            for v in P[p][:3]: h.update(b"%d;" % len(v)); h.update(np.ascontiguousarray(v).data)
        return h.digest()
    run = gq.p; runc = cells(cp, [(0, 0)], T3.NGQ)                    # the run's rule: the gate's own arrays, and the copy
    run_same = digest(run) == digest(runc); idr = {p: runc[p][3].astype(np.int32) for p in "LH"}; del runc
    count = lambda ids: sum(np.bincount(ids[p], minlength=N*N) for p in "LH")
    cnt_r = count(idr); cut = cnt_r != 144; ring = near(cut, N) & ~cut; groups = {"輪": ring, "中": ~cut & ~ring, "切": cut}
    arcs = cut_from_arcs(G, cp, N)
    thin = {}
    for p in "LH":
        w = np.bincount(idr[p], weights=run[p][2], minlength=N*N)*N*N; thin[p] = cut & (np.bincount(idr[p], minlength=N*N) > 0) & (w < .01)
    nthin = int(sum(thin[p].sum() for p in "LH"))
    def a_run(mask):
        """load of the gate's arrays with the weights of the points outside mask set to 0 (mask None: all)."""
        if mask is None: return gq.load(Bm, dv)
        h = G.Pts.__new__(G.Pts); h.w = {p: gq.w[p]*np.tile(mask[p], 2) for p in "LH"}; return h.load(Bm, dv)
    def a_s(P, mask):
        P = P if mask is None else {p: tuple(v[mask[p]] for v in P[p]) for p in "LH"}
        return q["cloads"](P, L["S0"], L["y0"], L["Sm"], L["ym"])[0]
    bym = lambda cm, ids: {p: cm[ids[p]] for p in "LH"}; thm = lambda ids: {p: thin[p][ids[p]] for p in "LH"}
    both = lambda a, b: a if b is None else b if a is None else {p: a[p] & b[p] for p in "LH"}
    CB, KB = 4, 8                                                     # columns of uncut cells, cut cells per block
    ncut = int(arcs.sum())
    units = [(range(i, min(i + CB, N)), slice(0, 0)) for i in range(0, N, CB)] + [(range(0), slice(j, j + KB if j + KB < ncut else None)) for j in range(0, ncut, KB)]
    def blocks(s):
        """(phase, x, y, w, cell) of the s-rule, in the order in which cloads adds them: all of L (uncut cells, then cut cells), then all of H."""
        for p in "LH":
            for part_ns["COLS"], part_ns["CUTS"] in units:
                G.points = part
                try: P = q["rule"](cp, s)
                finally: G.points = orig
                if P[p]: yield (p, *(np.concatenate([u[j] for u in P[p]]) for j in range(3)), np.concatenate([u[3] for u in P[p]]).astype(np.int32))
    def by_blocks(s, sel):
        """one pass over the blocks: load of the s-rule for each selection sel[name](phase, cell) -> mask; with it the counts, weight sums and digests of the copy."""
        acc = {n: np.zeros(L["Sm"].ndof) for n in sel}; cnt = np.zeros(N*N, np.int64); ws = {(g, p): 0. for g in groups for p in "LH"}; h = {(p, j): hashlib.sha256() for p in "LH" for j in range(3)}; num = {"L": 0, "H": 0}
        for p, x, y, w, c in blocks(s):
            for j, v in enumerate((x, y, w)): h[p, j].update(v.data)
            num[p] += len(w); cnt += np.bincount(c, minlength=N*N)
            for g, m in groups.items(): ws[g, p] += float(w[m[c]].sum())
            for n, f in sel.items():
                m = f(p, c); none = (x[:0], y[:0], w[:0]); P = {"L": none, "H": none}; P[p] = (x[m], y[m], w[m])
                into(acc[n], P, L["S0"], L["y0"], L["Sm"], L["ym"])
        return acc, cnt, ws, {k: v.hexdigest() for k, v in h.items()}, num
    def whole_digest(P):
        return {(p, j): hashlib.sha256(np.ascontiguousarray(P[p][j]).data).hexdigest() for p in "LH" for j in range(3)}, {p: len(P[p][2]) for p in "LH"}
    in_group = lambda m: lambda p, c: m[c]
    in_thin = lambda p, c: thin[p][c]
    meet = lambda f, g: lambda p, c: f(p, c) & g(p, c)
    picks = {k: in_group(m) for k, m in groups.items()}; picks["薄"] = in_thin
    recs, keeps = {}, {}
    for s in SS:
        t1 = time.process_time()
        full = q["rule"](cp, s)                                           # the rule of the count: total first, then dropped (memory)
        q["BADW"][0] = 0.; total = a_s(full, None) - a_run(None); bad = q["BADW"][0]; wsum_phase = q["wsum"](gq, full); d_full = whole_digest(full); del full
        acc, cnt_s, ws, d_copy, num = by_blocks(s, picks)
        cs = run_same and d_full == (d_copy, num)
        parts = {k: acc[k] - a_run(bym(m, idr)) for k, m in groups.items()}
        d_thin = acc["薄"] - a_run(thm(idr))
        rec = measure(t_of, Kz, total, parts, d_thin)
        wg = 0.
        for g, m in groups.items():
            for p in "LH":
                u, wr = ws[g, p], float(run[p][2][m[idr[p]]].sum())
                wg = max(wg, 0. if u == wr == 0 else abs(u/wr - 1) if wr else float("inf"))
        npr = {k: int(cnt_r[m].sum()) for k, m in groups.items()}; nps = {k: int(cnt_s[m].sum()) for k, m in groups.items()}; nc = {k: int(m.sum()) for k, m in groups.items()}
        tr, ts = sum(len(run[p][2]) for p in "LH"), num["L"] + num["H"]
        rec.update(N=N, rule=s, gate_rel=gate_rel, wsum_phase=float(wsum_phase), bad_w=float(bad), wsum_group=wg, copy_same=bool(cs),
                   counts_uncut=bool((cnt_r[~cut] == 144).all() and (cnt_s[~cut] == 144*s*s).all()), cutset_same=bool(np.array_equal(cut, arcs)),
                   neighbours_ok=bool(neighbour_check(groups, cut, N)), ncell=nc, npts=nps, npts_run_group=npr, npts_run=tr, npts_s=ts, nthin=nthin,
                   totals_ok=bool(sum(nc.values()) == N*N and sum(npr.values()) == tr and sum(nps.values()) == ts),
                   dual_same=bool(rec["eta"] == q["dual"](L, Z.T @ total)))
        recs[s] = rec; emit(rec)
        if keep_test and s == 4:
            # keep sets made from the arcs, not from the names of the groups above
            mring = near(arcs, N) & ~arcs
            for name, cm in (("輪", mring), ("中", ~arcs & ~mring), ("切", arcs), ("薄", None)):
                keep_r = bym(cm, idr) if cm is not None else thm(idr); keep = in_group(cm) if cm is not None else in_thin
                sel = {"all": keep, **{k: meet(f, keep) for k, f in picks.items()}}; acc = by_blocks(s, sel)[0]
                v = (acc["all"] - a_run(keep_r), {k: acc[k] - a_run(both(bym(m, idr), keep_r)) for k, m in groups.items()}, acc["薄"] - a_run(both(thm(idr), keep_r)))
                x = measure(t_of, Kz, *v); one = lambda v: abs(v - 1) <= 1e-8
                if name == "薄": keeps[name] = nthin > 0 and one(x["s_thin"]) and one(x["r_thin"]) and one(x["s"]["切"]) and x["r"]["輪"] == 0 and x["r"]["中"] == 0
                else: keeps[name] = one(x["s"][name]) and one(x["r"][name]) and all(x["s"][k] == 0 and x["r"][k] == 0 for k in G3 if k != name)
        print("grid %d s %d done, cpu %.0f s (since start of the grid %.0f s)" % (N, s, time.process_time() - t1, time.process_time() - t0), flush=True)
    return recs, keeps


# ---------------------------------------------------------------- the three modes
def limit(): resource.setrlimit(resource.RLIMIT_AS, (4*2**30, 4*2**30))


def point_rms(G, S, v):
    """root mean square (over both phases, with the space's own quadrature) of the point velocity of the coefficient vector v."""
    num = den = 0.
    for p in "LH":
        x, y, w = S.pts[p][:3]; u = G.bmat(S, p, x, y)[0] @ v; n = len(x); num += float(w @ (u[:n]**2 + u[n:]**2)); den += float(w.sum())
    return math.sqrt(num/den)


def synthetic(q, N, d):
    """states made here, all in closed form: circle (another centre than the run's) and, for the three fields, spline coefficients sampled from a smooth periodic stream function
    (the same coefficient at a node in both phases, so the field is continuous at the interface); no equation of the scheme is solved."""
    RM, NC = q["RM"], q["NC"]; c0 = np.asarray(RM.make_c(NC, (np.array([.5213, .4791]) - .5)*N, N)); h = 1/N
    cm, c1 = c0 + (.013 + .007j)*h*h, c0 + (.027 + .015j)*h*h; y = []; T = 2*np.pi
    for j, c in enumerate((c0, cm, c1)):
        S = RM.space(c)["S"]; v = np.zeros(S.ndof)
        for p in "LH":
            lut = np.asarray(S.lut[p]); i, k = np.nonzero(lut >= 0); x, z = i*h - .013*j, k*h - .007*j
            v[S.off[p] + lut[i, k]] = np.sin(T*x + .3)*np.cos(T*z + .7) + .4*np.sin(2*T*x + 1.1)*np.sin(T*z + .2)
        y.append(v/point_rms(q["G"], S, v))                               # point velocity of root mean square 1, the order of the run's
    np.savez(d + "/s_000.npz", c1=c0, y1=y[0]); np.savez(d + "/st_001.npz", cm=cm, ym=y[1]); np.savez(d + "/s_001.npz", c1=c1, y1=y[2])
    open(d + "/gate.jsonl", "w").write(json.dumps(dict(k=1, eta=1.0, m=1.0, qend=1.0)) + "\n")


def writer(f): return lambda rec: (f.write(json.dumps(rec, ensure_ascii=False) + "\n"), f.flush())


def tool(N):
    limit(); step_unchanged(); print("split.py sha256", own_sha()); d = tempfile.mkdtemp(prefix="t952_")
    try:
        q, _ = load_quad(N, d, d); synthetic(q, N, d)
        with open(os.devnull, "w") as f: recs, keeps = grid(q, N, False, writer(f), keep_test=True)
        ok = True
        for s, r in recs.items():
            row, why = judge(r, N, s, main=False)
            marks = dict(路の端まで=True, 写しの点と重み=r["copy_same"], 切の集合の2通り=r["cutset_same"], 切の隣=r["neighbours_ok"], 輪中の点の数=r["counts_uncut"], 数の和=r["totals_ok"],
                         相の重みの和=r["wsum_phase"] <= 1e-12 and r["bad_w"] == 0, 組の重みの和=r["wsum_group"] <= 1e-12, 三つの和=r["sum_ratio"] <= 1e-4, dualと同じ=r["dual_same"],
                         行0に当たらない=row not in ("0a", "0b"))
            ok &= all(marks.values())
            print("N %d s %d：" % (N, s) + " ".join("%s=%s" % (k, "ok" if v else "NG") for k, v in marks.items()))
            if row in ("0a", "0b"): print("  行 0 の理由：" + "、".join(why))
            print("  セルの数 %s 走りの点の数 %s s 等分の点の数 %s 薄い片の数 %d" % (r["ncell"], r["npts_run_group"], r["npts"], r["nthin"]))
        ok &= len(keeps) == 4 and all(keeps.values())
        print("1 つの組の点だけを残すと、その欄に出る：" + " ".join("%s=%s" % (k, "ok" if v else "NG") for k, v in keeps.items()))
        print("peak RSS %.2f GB, cpu %.0f s" % (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20, time.process_time()))
        print("TOOL N=%d %s" % (N, "ALL OK" if ok else "NG"))
    finally:
        print("end: peak RSS %.2f GB, cpu %.0f s" % (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20, time.process_time()))
        shutil.rmtree(d)


def count(N, rundir, outdir, sha, repo=None):
    """repo: only small.py passes it (a made-up remote for the test of the gate); the command line cannot."""
    if N not in GRIDS: raise Stop("止まる：格子は 36 か 48")
    if sha != own_sha(): raise Stop("止まる：台本の SHA-256 が道具の行を通した物と違う")
    step_unchanged()
    sys.path.insert(0, ROOT); from tools.ops.open_gate import require_open
    main_sha = require_open(TABLE, GROUP, repo=repo or ROOT)          # nothing of the run is touched above this line
    rundir, outdir = os.path.realpath(rundir), os.path.realpath(outdir)
    if (outdir + "/").startswith(rundir + "/"): raise Stop("止まる：走りの置き場には書かない")
    os.makedirs(outdir, exist_ok=True)
    limit(); d = tempfile.mkdtemp(prefix="c952_"); out = os.path.join(outdir, "split_%d.jsonl" % N)
    done = "止まる：この格子はもう流した（流すのは 1 度）"
    try:
        if os.path.exists(out): raise Stop(done)
        q, _ = load_quad(N, rundir, d)                                # kernel.c built and the gate script loaded before a file of the run is opened
        try: f = open(out, "x")
        except FileExistsError: raise Stop(done)
        with f:
            h = {n: hashlib.sha256(open(os.path.join(rundir, n), "rb").read()).hexdigest() for n in ("s_000.npz", "st_001.npz", "s_001.npz", "gate.jsonl")}
            writer(f)(dict(head=True, N=N, script=sha, permit_main=main_sha, inputs=h))
            grid(q, N, True, writer(f)); writer(f)(dict(done=True))
        print("written", "cpu %.0f s" % time.process_time(), "peak RSS %.2f GB" % (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20))
    finally:
        shutil.rmtree(d)


def read(outdir):
    recs, rows = {}, {}
    for N in GRIDS:
        p = os.path.join(outdir, "split_%d.jsonl" % N)
        for line in open(p) if os.path.exists(p) else []:
            r = json.loads(line)
            if "head" in r: print("N %d：台本 %s、入力 %s" % (N, r["script"], r["inputs"]))
            elif "rule" in r: recs[N, r["rule"]] = r
    for N in GRIDS:
        for s in SS:
            r = recs.get((N, s))
            if r is None: rows[N, s] = None; print("N %d s %d：値が無い" % (N, s)); continue
            row, why = judge(r, N, s); rows[N, s] = row
            print("N %d s %d：行 %s（%s）%s" % (N, s, row, WORD[row], "、".join(why)))
            print(json.dumps(r, ensure_ascii=False))
    w = word(rows); print("語：" + w)
    lab = thin_label(w, recs)
    if lab: print("札：" + lab)
    if w == WORD["1"]: print("限り：全体の η を出す向きの分け前が輪に在る、まで。①と⑧は分かれない。")
    elif w.startswith("読めない"): print("限り：「輪」は取り下げないし、支えられたとも言わない（源は未確定。947 の「輪」は確かめていない）。行が決まった所で行 1 でない物が在れば結論の頭に書く。")
    elif w.startswith("混ざり"): print("限り：947 の結論 1 の「輪」の訳を取り下げる。字は「輪と言える線に届かない」とし、「輪でない」とは書かない。")
    else: print("限り：947 の結論 1 の「輪」の訳を取り下げる。")


if __name__ == "__main__":
    a = sys.argv[1:]
    if len(a) == 3 and a[0] == "tool": tool(int(a[1]))
    elif len(a) == 6 and a[0] == "count": count(int(a[1]), a[2], a[3], a[4])
    elif len(a) == 3 and a[0] == "read": read(a[1])
    else: raise Stop(__doc__)
