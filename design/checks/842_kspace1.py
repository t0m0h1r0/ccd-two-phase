"""842 kspace1: reading script (first reader) for the space accuracy inside the phases and near the interface, viscosity-jump pair
(density ratio 1000, viscosity ratio 100, centre placement only, 256 Theta samples per interval, grids 24, 36, 48).
Table fixed before any value: TABLE_KINK_SPACE.md (de93820887d3308230a92845230a8022220ab8a0), problem TABLE_KINK.md.
Definitions and the choices the table text leaves open: design/checks/842_kspace1.md section 1 (fixed before the values).

  python 842_kspace1.py RUN24 RUN36 RUN48                 default: no error value is computed or printed. Reports: finished?, setting, NTH = 256 Nc,
                                                          gate quantities, missing files, NaN. Says whether the values would be opened.
  python 842_kspace1.py --open 8107668736 RUN24 RUN36 RUN48   opens the values only when the number of the same-answer check is exactly 8107668736 AND every gate passes.
Hidden helper (not for people): --child-read RUN N   (one grid per process; crest/step reads its grid from the environment).
Python with scipy (crest/step needs it) is only needed for the opened reading; the default mode is numpy only."""
import sys, os, json, math, subprocess
from fractions import Fraction
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
STEP = os.path.normpath(os.path.join(HERE, "..", "..", "crest", "step"))
TE = .075; R0 = .26; R2 = .32; R1 = .45; OMEGA = 4.; LAMBDA = 4.; X0 = np.array([.5473, .5119]); UD = np.array([.6, .8])
MU = {"L": 1e-4, "H": 1e-2}
GRIDS = (24, 36, 48); MSTEP = {24: 24, 36: 54, 48: 96}; DCUT = 1/16; NTH_PER_NC = 256
SAME_ID = "8107668736"          # the same-answer check of the 256-sample set ("fits": #842 8107668736)
LINE_M1 = 3.8; LINE_M2 = 1.8; RATIO_LO, RATIO_HI = 2.346, 3.066
REGIONS = ("int", "near", "all"); PHASES = ("L", "H", "LH"); TIMES = ("T/3", "2T/3", "T")
STOP128 = "128 点では、格子 24（4 歩目）と格子 36（1 歩目）が停止の線に届かずに止まった（A 8098919783）"
FIXED_WORDS = ("1 区間 256 点の設定で", STOP128, "置き方 1 つ（中心）", "次数の値は言えない（傾きの散りを並べる）",
               "粘性が違う時に収束の定理が当たるかは言わない", "G6 の成立ではない")

# ---------------- exact solution (from the text of TABLE_KINK.md; independent of the run script) ----------------
def _smooth_coeffs():
    n = Fraction(0)
    c = [Fraction((-1) ** j * math.comb(6, j), 7 + j) for j in range(7)]      # integral of s^6 (1-s)^6 = sum_j (-1)^j C(6,j) s^(7+j)/(7+j)
    n = sum(c)                                                                  # value at s = 1 (= 1/1716)
    return [float(x/n) for x in c], n
_SC, _SN = _smooth_coeffs()
def _horner(s):
    acc = np.zeros_like(s)
    for c in reversed(_SC): acc = acc*s + c
    return acc*s**7

def smooth(s):
    """S: degree 13, S(0) = 0, S(1) = 1, derivatives 1..6 vanish at both ends. S(1 - s) = 1 - S(s) (the integrand is symmetric): s > 1/2 is evaluated as 1 - S(1 - s),
    because the monomial form cancels terms of size 1e4 near s = 1 (error 1e-12)."""
    s = np.clip(np.asarray(s, float), 0., 1.); return np.where(s <= .5, _horner(s), 1. - _horner(1. - s))

def rel(x, y, t):
    c = X0 + UD*t; return tuple((np.asarray(v, float) - c[i] + .5) % 1. - .5 for i, v in enumerate((x, y)))

def uref(x, y, t):
    """exact velocity at the point position: inside the exact circle the inner formula, outside the outer one (as the run record)."""
    a, b = rel(x, y, t); r2 = a*a + b*b; r = np.sqrt(r2); A = math.exp(-LAMBDA*t); bL = OMEGA/R0**2; bH = bL*MU["L"]/MU["H"]
    gL = A*(OMEGA + bL*(r2 - R0**2)); gH = A*(OMEGA + bH*(r2 - R0**2))*(1. - smooth((r - R2)/(R1 - R2)))
    g = np.where(r2 <= R0*R0, gL, gH); return -g*b + UD[0], g*a + UD[1]

def radius(x, y, t):
    a, b = rel(x, y, t); return np.hypot(a, b)

def dist_exact(x, y, t):
    """distance to the exact interface (circle of radius R0 round X0 + U t, periodic): | r - R0 | with r the periodic distance to the centre."""
    return np.abs(radius(x, y, t) - R0)

# ---------------- pure reading functions (numpy only) ----------------
def region_masks(d, cutcell):
    return {"int": d > DCUT, "near": (d <= DCUT) | cutcell, "all": np.ones(len(d), bool)}

def norms(e, w, m, name):
    """normalised L2 sqrt(sum w e^2 / sum w) and max |e| over the points of mask m; raises on NaN/inf or an empty region."""
    if not np.all(np.isfinite(e)): raise ValueError("非有限の誤差 " + name)
    if m.sum() == 0: raise ValueError("点の無い領域 " + name)
    return float(np.sqrt((w[m] @ (e[m]**2))/w[m].sum())), float(e[m].max()), int(m.sum()), float(w[m].sum())

def cell_flag(x, y, cutcells, N):
    return np.isin((np.floor(x*N).astype(int) % N)*N + (np.floor(y*N).astype(int) % N), cutcells)

def columns(pts, cutcells, N):
    """pts: {'L': (x, y, w, e, d), 'H': ...}. {(region, phase): (L2, Linf, npts, sumw)}; 'LH' = both phases together."""
    out = {}
    for ph in ("L", "H"):
        x, y, w, e, d = pts[ph]; ms = region_masks(d, cell_flag(x, y, cutcells, N))
        for r in REGIONS: out[(r, ph)] = norms(e, w, ms[r], r + "|" + ph)
    cat = lambda i: np.concatenate([pts["L"][i], pts["H"][i]])
    x, y, w, e, d = cat(0), cat(1), cat(2), cat(3), cat(4); ms = region_masks(d, cell_flag(x, y, cutcells, N))
    for r in REGIONS: out[(r, "LH")] = norms(e, w, ms[r], r + "|LH")
    return out

def slope(Ec, Ef, Nc, Nf): return math.log(Ec/Ef)/math.log(Nf/Nc)

def split_record(pts, cutcells, N, rr):
    """record (not judged): heavy phase, regions interior / all, split at r < R2 and r >= R2 (r = distance to the exact centre). Empty part -> None."""
    x, y, w, e, d = pts["H"]; ms = region_masks(d, cell_flag(x, y, cutcells, N)); o = {}
    for rg in ("int", "all"):
        for nm, sel in (("r<R2", rr < R2), ("r>=R2", rr >= R2)):
            m = ms[rg] & sel
            o[f"{rg}|{nm}"] = None if m.sum() == 0 else dict(l2=float(np.sqrt((w[m] @ (e[m]**2))/w[m].sum())), linf=float(e[m].max()), n=int(m.sum()), sumw=float(w[m].sum()))
    return o

def table_rows(cols):
    """cols: {N: [per time dict {'region|phase': {l2, linf}}]} -> m1, m2 row lists with the two slopes per column (24->36, 36->48)."""
    Ns = GRIDS; m1, m2 = [], []
    for ti, tn in enumerate(TIMES):
        for key in cols[Ns[0]][ti]:
            r, p = key.split("|")
            for nrm in ("l2", "linf"):
                E = [cols[N][ti][key][nrm] for N in Ns]
                if not all(math.isfinite(v) and v > 0 for v in E): raise ValueError(f"誤差が 0 か有限でない：{tn} {key} {nrm}")
                row = dict(time=tn, region=r, phase=p, norm=nrm, E=E, p=[slope(E[0], E[1], Ns[0], Ns[1]), slope(E[1], E[2], Ns[1], Ns[2])])
                if r == "int" and p in ("L", "H"): m1.append(row)
                elif r in ("near", "all"): m2.append(row)
    return m1, m2

def label(r): return f"{r['time']}・{ {'int':'内部','near':'近く','all':'全体'}[r['region']] }・{ {'L':'軽','H':'重','LH':'合わせ'}[r['phase']] }・{'L²' if r['norm']=='l2' else 'L∞'}"

def judge(rows, line):
    """('超える' | '超えない', lowest three slopes as (slope, column, pair), failing list)."""
    sl = sorted(((p, label(r), ("24→36", "36→48")[i]) for r in rows for i, p in enumerate(r["p"])), key=lambda v: v[0])
    fail = [(p, c, pr) for p, c, pr in sl if not p >= line]
    return ("超える" if not fail else "超えない"), sl[:3], fail

def words(cols):
    """rows 1 and 2 of the table, (M1) and (M2) separately. Raises ValueError (= 読めない) on zero or non-finite errors."""
    m1, m2 = table_rows(cols); assert len(m1) == 12 and len(m2) == 36, (len(m1), len(m2))
    return dict(m1=dict(zip(("word", "lowest3", "fail"), judge(m1, LINE_M1)), n_slopes=2*len(m1), rows=m1),
                m2=dict(zip(("word", "lowest3", "fail"), judge(m2, LINE_M2)), n_slopes=2*len(m2), rows=m2))

# ---------------- gate (numpy only) ----------------
def _jl(path): return [json.loads(l) for l in open(path)]

def gate(run, N):
    """gate of one run (row 0 of the table). Never reads an error value: only the log keys stop, ratio, bad_w, W_kappa, head, lines, done and gate.jsonl."""
    M = MSTEP[N]; tau = TE/M; h = 1.0/N; Nc = 2*N//3; why = []; o = dict(N=N, M=M)
    def bad(msg): why.append(msg)
    if not os.path.isfile(run + "/log"): return dict(o, ok=False, why=["log が無い"])
    L = _jl(run + "/log"); heads = [l["head"] for l in L if "head" in l]
    if len(heads) != 1: return dict(o, ok=False, why=["head の行が 1 つでない"])
    hd = heads[0]; o["head"] = {k: hd.get(k) for k in ("N", "Nc", "M", "r", "mmu", "theta", "NTH", "CASE", "WT", "WL", "SGM", "R", "center", "shift", "T", "tau")}
    o["NTH_per_Nc"] = (hd.get("NTH")/hd["Nc"]) if hd.get("Nc") else None
    if hd.get("N") != N or hd.get("M") != M or hd.get("Nc") != Nc: bad(f"格子・歩数・Nc が合わない（head N={hd.get('N')} M={hd.get('M')} Nc={hd.get('Nc')}、期待 {N}・{M}・{Nc}）")
    if hd.get("NTH") != NTH_PER_NC*Nc: bad(f"頭の NTH ≠ 256 N_c（head {hd.get('NTH')}、期待 {NTH_PER_NC*Nc}）")
    if hd.get("r") != 1000.0 or hd.get("mmu") != 100.0: bad(f"密度比・粘性比が 1000・100 でない（{hd.get('r')}・{hd.get('mmu')}）")
    if hd.get("shift") != 0.0 or hd.get("center") != [.5473, .5119]: bad("置き方が中心（shift 0、center (.5473, .5119)）でない")
    if hd.get("T") != TE or abs(hd.get("tau", 0) - tau) > 1e-15: bad("T か τ が合わない")
    stopped = [l for l in L if "stopped" in l]; endl = [l for l in L if "done" in l]; o["done"] = bool(endl and endl[-1]["done"]) and L[-1] is endl[-1]; o["stopped"] = len(stopped)
    if not o["done"]: bad("終わっていない（最後の行が done でない）")
    if stopped: bad(f"止まった行が {len(stopped)} 件")
    recs = [l["rec"] for l in L if "rec" in l and l["rec"]["k"] >= 1]; ks = [r["k"] for r in recs]; o["steps"] = len(recs)
    if sorted(ks) != list(range(1, M + 1)): bad(f"歩が 1..{M} に 1 つずつでない（{len(recs)} 件）")
    ln = [l for l in L if "lines" in l]
    if len(ln) != 1 or ln[0].get("CQ") != .01: bad("lines の行が無いか CQ が .01 でない")
    lines = ln[0]["lines"] if ln else {}
    over = {}; nolines = set(); loose_over = 0
    for r in recs:
        for k, v in r.get("stop", {}).items():
            if k.endswith("_it"): continue
            if k not in lines: nolines.add(k); continue
            if not v <= lines[k]: over[k] = over.get(k, 0) + 1
            if not v <= lines[k]*(1 + 1e-9): loose_over += 1
    if not recs or not all("stop" in r for r in recs): bad("stop の鍵が無い歩が在る")
    if nolines: bad(f"線の無い stop の鍵 {sorted(nolines)}")
    if over: bad(f"停止の線を超える歩（鍵ごとの歩数）{over}")
    o["stop_over"] = over; o["stop_over_with_1e-9_tolerance"] = loose_over
    o["stop_worst_ratio_to_line"] = {k: max((r["stop"][k]/lines[k] for r in recs if k in r.get("stop", {})), default=None) for k in lines}
    o["bad_w_max"] = max((r.get("bad_w", math.inf) for r in recs), default=math.inf)
    if not o["bad_w_max"] == 0: bad(f"外の点（bad_w 最大 {o['bad_w_max']}）")
    G = {}
    if not os.path.isfile(run + "/gate.jsonl"): bad("gate.jsonl が無い")
    else:
        for g in _jl(run + "/gate.jsonl"): G.setdefault(g["k"], g)
    o["gate_steps"] = len(G)
    if sorted(G) != list(range(1, M + 1)): bad(f"gate.jsonl の歩が 1..{M} に 1 つずつでない")
    else:
        rl = [r["ratio"] for r in recs]; rg = [G[k]["ratio"] for k in G]
        o["ratio_log"] = [min(x[0] for x in rl), max(x[1] for x in rl)]; o["ratio_gate"] = [min(x[0] for x in rg), max(x[1] for x in rg)]
        if not (min(o["ratio_log"][0], o["ratio_gate"][0]) >= RATIO_LO and max(o["ratio_log"][1], o["ratio_gate"][1]) <= RATIO_HI): bad(f"局所の比が [{RATIO_LO}, {RATIO_HI}] の外")
        o["Wk_log"] = max(r["W_kappa"] for r in recs); o["Wk_gate"] = max(g["W_kappa"] for g in G.values())
        if not (o["Wk_log"] < 1 and o["Wk_gate"] < 1): bad("W·κ ≥ 1")
        miss = [k for k in ("grad", "grad_y0") if not all(k in g for g in G.values())]
        if miss: bad(f"未評価：gate.jsonl に {miss} が無い")
        else:
            o["grad"] = max(g["grad"] for g in G.values()); o["grad_y0"] = max(g["grad_y0"] for g in G.values())
            if not (o["grad"] < 1 and o["grad_y0"] < 1): bad("(τ/2)max|∇P| ≥ 1（grad か grad_y0）")
        ks_ = sorted(G); eta2 = sum(G[k]["eta"]**2 for k in ks_)/tau; u = tau*h**4
        tight = math.sqrt(eta2) + sum(G[k]["m"] + G[k]["qend"] + G[k]["s"] + G[k]["st"] + G[k]["area"] + sum(G[k]["kappa"])*(1 + tau*h**-1.5) + sum(G[k]["omega"]) + sum(G[k]["gap"])*u for k in ks_)
        loose = math.sqrt(eta2) + sum(G[k]["m"] + G[k]["qend"] + G[k]["s"] + G[k]["st"] + G[k]["area"] + G[k]["kappa"][0]*(1 + tau*h**-1.5) + sum(G[k]["omega"]) for k in ks_)
        o["R_over_h4_tight"] = tight/h**4; o["R_over_h4_loose"] = loose/h**4
        if not tight <= .1*h**4: bad(f"R > .1h⁴（きつい側 {tight/h**4:.3g}h⁴、ゆるい側 {loose/h**4:.3g}h⁴）" + ("：ゆるい側は通る。きつい側で外れたので読めない" if loose <= .1*h**4 else ""))
    need = sorted({0, M//3, 2*M//3, M}); o["states_missing"] = []; o["states_nonfinite"] = []
    for k in need:
        f = f"{run}/s_{k:03d}.npz"
        if not os.path.isfile(f): o["states_missing"].append(k); continue
        try:
            d = np.load(f); c1, y1 = d["c1"], d["y1"]
            if not (np.all(np.isfinite(c1)) and np.all(np.isfinite(y1))): o["states_nonfinite"].append(k)
        except Exception as ex: o["states_nonfinite"].append(f"{k}（読めない：{type(ex).__name__}）")
    if o["states_missing"]: bad(f"欠け：状態 s_NNN が無い {o['states_missing']}")
    if o["states_nonfinite"]: bad(f"状態に NaN/inf（か読めない）{o['states_nonfinite']}")
    return dict(o, ok=not why, why=why)

# ---------------- main-code parts (child process, one grid) ----------------
_L = {}
def load_modules(N):
    if _L:
        assert _L["N"] == N, "1 つの処理は 1 つの格子だけ"; return _L
    NC = 2*N//3
    os.environ.update(N=str(N), NC=str(NC), M=str(MSTEP[N]), RHO="1000", RV="100", CASE="tgs", WT="mass", PAD="1", NGQ="12", NGCT="24", XCROSS="1", R2DROPN="1", FINALPROJ="ne", R2ETA="0", SHIFT="0", NTH=str(NTH_PER_NC*NC))
    for k in ("NG", "DEEP", "CQ", "CASE3", "UPRIME", "CTRL"): os.environ.pop(k, None)
    sys.path[:0] = [STEP, os.path.join(STEP, "setups")]
    import fastA, r3t as T, t4
    from curve import evalz, area_quad
    import r2space as R
    D, T3, RM, G = T.D, T.D.T3, T.RM, T.D.T3.G
    assert R.Space.PAD == 1 and G.points.__defaults__ == (6, 24), (R.Space.PAD, G.points.__defaults__)
    _L.update(N=N, NC=NC, T=T, D=D, T3=T3, RM=RM, G=G, R=R, t4=t4, evalz=evalz, area_quad=area_quad, NGC=RM.NGC); return _L

class Lite:
    """Space without the dense matrices: the same points, nodes, offsets and lookup tables as R.Space(c, N, mu, ngc = RM.NGC) (checked in the tools)."""
    def __init__(s, c, N, ng=8, ns=6, nc=55):
        L = load_modules(N); R = L["R"]; ngc = L["NGC"]
        s.N = N; s.c = c; s.cv = R.Curve(c, N)
        s.pts, s.cut = R.cell_points(s.cv, ng, ns, nc, ngc)
        s.nodes = {}; s.off = {}; s.lut = {}; n0 = 0
        for ph in ("L", "H"):
            x, y, w = s.pts[ph]; i, k, _, _ = R.local(x, y, N, 0)
            cells = np.unique(np.stack([i, k], 1), axis=0); act = set()
            if R.Space.PAD: cells = np.unique(np.concatenate([(cells + np.array([p, q])) % N for p in (-1, 0, 1) for q in (-1, 0, 1)]), axis=0)
            for (ci, ck) in cells:
                for a in range(6):
                    for b in range(6): act.add(((ci + a - 2) % N, (ck + b - 2) % N))
            act = sorted(act); s.nodes[ph] = {nd: j for j, nd in enumerate(act)}
            lut = -np.ones((N, N), int)
            for nd, j in s.nodes[ph].items(): lut[nd] = j
            s.lut[ph] = lut; s.off[ph] = n0; n0 += len(act) + (2 if ph == "H" else 0)
        s.ndof = n0

def state(run, k):
    d = np.load(f"{run}/s_{k:03d}.npz"); return d["c1"], d["y1"]

def read_time(run, N, k, M):
    """columns of one state: error = |u_h - u|, u_h by the run's T3.vel on the state's own space points, u = uref at the point position."""
    L = load_modules(N); T3 = L["T3"]; t = k*TE/M; c1, y1 = state(run, k)
    S = Lite(c1, N)
    if len(y1) != S.ndof: raise ValueError(f"自由度が合わない（y {len(y1)}、空間 {S.ndof}）")
    pts = {}; badw = 0.; badn = 0
    for ph in ("L", "H"):
        x, y, w = S.pts[ph]; u, v, bad = T3.vel(S, ph, y1, x, y); badn += int(np.count_nonzero(bad)); badw += float(w[np.asarray(bad, bool)].sum())
        a, b = uref(x, y, t); e = np.hypot(u - a, v - b); pts[ph] = (x, y, w, e, dist_exact(x, y, t))
    if badw > 0: raise ValueError(f"外の点（係数の外、重み {badw:.3g}）")
    cut = np.array([i*N + j for i, j in S.cut]); col = columns(pts, cut, N)
    rec = split_record(pts, cut, N, radius(pts["H"][0], pts["H"][1], t))
    small = sorted(f"{r}|{p}" for (r, p), v in col.items() if v[0] <= 1e-12 or v[1] <= 1e-12)
    return dict(k=k, t=t, ndof=int(S.ndof), bad_points=badn, npts={ph: int(len(pts[ph][0])) for ph in pts}, n_cut=len(S.cut),
                cols={f"{r}|{p}": dict(l2=v[0], linf=v[1], n=v[2], sumw=v[3]) for (r, p), v in col.items()}, heavy_split_record=rec, columns_le_1e12=small)

def child_read(run, N, ks=None):
    M = MSTEP[N]; ks = ks or [M*j//3 for j in (1, 2, 3)]
    return dict(N=N, M=M, which=ks, times=[read_time(run, N, k, M) for k in ks])

# ---------------- parent ----------------
def spawn_read(run, N):
    """one child process per grid (its own environment); returns the JSON of child_read."""
    p = subprocess.run([sys.executable, "-I", os.path.abspath(__file__), "--child-read", run, str(N)], capture_output=True, text=True)
    if p.returncode != 0: raise RuntimeError(f"N={N} の読みが失敗：{p.stderr.strip().splitlines()[-1] if p.stderr.strip() else p.returncode}")
    return json.loads(p.stdout)

def cols_of(reads): return {N: [t["cols"] for t in reads[N]["times"]] for N in GRIDS}

def run_all(runs, open_id=None, out=print):
    """runs: {24: dir, 36: dir, 48: dir}. Returns (verdict dict). Prints only gate quantities unless the values are opened."""
    gates = {N: gate(runs[N], N) for N in GRIDS}; allok = all(g["ok"] for g in gates.values()); res = dict(gates=gates, opened=False, gate_pass=allok)
    out("== 門（誤差の値は出さない）==")
    for N in GRIDS:
        g = gates[N]; out(f"N={N}: " + ("通る" if g["ok"] else "外れ") + f" | 終わり {g.get('done')}・止まり {g.get('stopped')}・歩 {g.get('steps')}/{g['M']}・NTH/Nc {g.get('NTH_per_Nc')}"
            + (f" | 比 {g['ratio_log']}・W·κ {g['Wk_log']:.3g}・grad {g.get('grad')}・grad_y0 {g.get('grad_y0')}・R/h⁴ 厳 {g['R_over_h4_tight']:.3g}・緩 {g['R_over_h4_loose']:.3g}" if "ratio_log" in g else ""))
        for w in g["why"]: out("   - " + w)
    if open_id is None:
        res["word"] = "開いていない（--open の番号が無い）"; out("値は開かない：--open <同じ答えの確かめの番号> が無い。" + ("門は全部通る。" if allok else "門が外れている（読めない）。")); return res
    if open_id != SAME_ID: res["word"] = "開かない（番号が同じ答えの確かめと合わない）"; out(f"値は開かない：番号 {open_id} は同じ答えの確かめ（{SAME_ID}）と合わない。"); return res
    if not allok: res["word"] = "読めない（門が外れた。値は開かない）"; out("値は開かない：門が全部は通っていない → 読めない（256 点でも届かない走りが出ても、512 点へは替えない）。"); return res
    res["opened"] = True
    try:
        reads = {N: spawn_read(runs[N], N) for N in GRIDS}; res["reads"] = reads; wd = words(cols_of(reads)); res["words"] = wd
    except (ValueError, RuntimeError, AssertionError) as ex:
        res["word"] = f"読めない（{ex}）"; out("読めない：" + str(ex)); return res
    out("== 読み ==")
    for key, nm in (("m1", "(M1)"), ("m2", "(M2)")):
        w = wd[key]; out(f"{nm}：{w['word']}（傾き {w['n_slopes']} 個のうち線未満 {len(w['fail'])} 個）。低い方から 3 つ：" + "；".join(f"{c} {pr} = {p:.3f}" for p, c, pr in w["lowest3"]))
        if w["fail"]: out("   外れた欄：" + "；".join(f"{c} {pr} = {p:.3f}" for p, c, pr in w["fail"]))
    out("言う字：" + " ／ ".join(FIXED_WORDS)); out("基の方式の測りとして数えるか：台本は決めない（TABLE_KINK.md 足し書き 4 の字のまま）")
    return res

def main(argv):
    if argv and argv[0] == "--child-read":
        print(json.dumps(child_read(argv[1], int(argv[2])), default=float)); return 0
    open_id = None
    if argv and argv[0] == "--open":
        if len(argv) < 2: print("--open の次に、同じ答えの確かめの番号が要る"); return 2
        open_id = argv[1]; argv = argv[2:]
    if len(argv) != 3: print("使い方：842_kspace1.py [--open 番号] RUN24 RUN36 RUN48"); return 2
    r = run_all({N: d for N, d in zip(GRIDS, argv)}, open_id)
    if not r.get("opened"): print("言う字：" + " ／ ".join(FIXED_WORDS))
    return 0

if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
