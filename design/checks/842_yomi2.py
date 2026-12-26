"""842 yomi2: second reading of density ratio 1000 (centre, N = 36, 48, 60): space order columns (M1)(M2) and interface position/area.
Modes (env from crest/step/env.sh theoremA N 1, RHO=1e3, SHIFT=0; one process per N):
  tools            known-answer rows (no run value is opened)
  gate RUN N       gate quantities from the run log and gate records (steps, outside points, stop lines, node ratio, R/h^4)
  read RUN N       reading columns at T/3, 2T/3, T -> JSON on stdout
  table OUTDIR     slopes and words from the three JSON files (numpy only)
Definitions: see design/checks/842_yomi2.md section 1 and 2 (fixed before the values were opened)."""
import sys, os, json, math, numpy as np

TE = 0.075; R0 = 0.26; CTR0 = np.array([.5473, .5119]); MSTEP = {36: 54, 48: 96, 60: 150}; DCUT = 1/16
REGIONS = ("int", "near", "all"); PHASES = ("L", "H", "LH")

# ---------------- pure functions (numpy only) ----------------
def region_masks(d, cutcell):
    """d: distance to the exact interface, cutcell: bool (point lies in a cell cut by the numerical curve)."""
    return {"int": d > DCUT, "near": (d <= DCUT) | cutcell, "all": np.ones(len(d), bool)}

def norms(e, w, m, name):
    """normalised L2 sqrt(sum w e^2 / sum w) and max |e| over the points of mask m. Raises on NaN/inf or on an empty region."""
    if not np.all(np.isfinite(e)): raise ValueError("non-finite error in " + name)
    if m.sum() == 0: raise ValueError("empty region " + name)
    return float(np.sqrt((w[m] @ (e[m]**2))/w[m].sum())), float(e[m].max()), int(m.sum()), float(w[m].sum())

def columns(pts, cutcells, N):
    """pts: {'L': (x, y, w, e, d), 'H': ...}. returns {(region, phase): (L2, Linf, npts, sumw)}; combined phase 'LH' = both phases together."""
    out = {}
    for ph in ("L", "H"):
        x, y, w, e, d = pts[ph]; cc = np.isin(np.floor(x*N).astype(int)*N + np.floor(y*N).astype(int), cutcells); ms = region_masks(d, cc)
        for r in REGIONS: out[(r, ph)] = norms(e, w, ms[r], r + ph)
    cat = lambda i: np.concatenate([pts["L"][i], pts["H"][i]])
    x, y, w, e, d = cat(0), cat(1), cat(2), cat(3), cat(4); cc = np.isin(np.floor(x*N).astype(int)*N + np.floor(y*N).astype(int), cutcells); ms = region_masks(d, cc)
    for r in REGIONS: out[(r, "LH")] = norms(e, w, ms[r], r + "LH")
    return out

def slope(Ec, Ef, Nc, Nf): return math.log(Ec/Ef)/math.log(Nf/Nc)

# ---------------- main-code parts (scipy needed) ----------------
def load_modules():
    global fastA, T, D, T3, RM, G, R, theta, evalz, area_quad
    import fastA as fastA_, r3t as T_, t4  # same import order as the run script
    from curve import evalz as ev_, area_quad as aq_
    import theta as th_
    fastA, T, D, T3, RM, G, R, theta, evalz, area_quad = fastA_, T_, T_.D, T_.D.T3, T_.RM, T_.G, T_.D.T3.R, th_, ev_, aq_
    assert R.Space.PAD == 1

class Lite:
    """Space without the dense matrices and the kernel: the same points, nodes, offsets and lookup tables as R.Space(c, N, mu, ngc=16) (checked in `tools`)."""
    def __init__(s, c, N, ng=8, ngc=16, ns=6, nc=55):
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
            s.lut[ph] = lut
            s.off[ph] = n0; n0 += len(act) + (2 if ph == "H" else 0)
        s.ndof = n0

def exact_curve(t):
    """trigonometric interpolant (theta.Curve) of the circle carried by the exact flow from 0 to t (1024 samples)."""
    z0 = CTR0[0] + 1j*CTR0[1] + R0*np.exp(2j*np.pi*np.arange(1024)/1024)
    z = z0 if t == 0 else D.trace(z0, 0., t)
    return theta.Curve(z)

def dist_to_trig(Gc, z):
    """unsigned distance of points z to the trigonometric interpolant Gc, foot parameter by Newton; returns (d, worst foot residual)."""
    p, _, _, _ = Gc.near(z)
    q = Gc.ev(p) - z; a = Gc.ev(p, 1)
    res = float(np.abs((np.conj(q)*a).real/np.abs(a)).max())
    return np.abs(q), res

def dist_to_spline(c, z):
    """unsigned distance of points z to the spline curve c (signed() Newton on the foot parameter), worst foot residual."""
    _, s = D.signed(z, c)
    q = evalz(c, s) - z; a = evalz(c, s, 1)
    return np.abs(q), float(np.abs((np.conj(q)*a).real/np.abs(a)).max())

def state(run, k):
    d = np.load(f"{run}/s_{k:03d}.npz"); return d["c1"], d["y1"]

def interface_metrics(c1, Gc, c0):
    """position L2 / max (both directions) of the numerical curve c1 against the exact interface Gc, and the area deviations."""
    NC = len(c1); sg = np.arange(NC*256)/256; zc = evalz(c1, sg); wt = np.abs(evalz(c1, sg, 1))/256
    dn, r1 = dist_to_trig(Gc, zc); pos_l2 = float(np.sqrt((dn**2 @ wt)/wt.sum())); pos_n2e = float(dn.max())
    ze = Gc.ev(np.arange(4096)*2*np.pi/4096); de, r2 = dist_to_spline(c1, ze); pos_e2n = float(de.max())
    A1 = float(area_quad(c1)); A0 = float(area_quad(c0)); Aex = math.pi*R0**2
    return dict(pos=dict(l2=pos_l2, max=max(pos_n2e, pos_e2n), n2e=pos_n2e, e2n=pos_e2n), area=dict(dev=abs(A1 - Aex)/Aex, cons=abs(A1 - A0)/A0, A1=A1), foot=[r1, r2])

def read_time(run, N, k, M):
    t = k*TE/M; c1, y1 = state(run, k)
    S = Lite(c1, N); assert len(y1) == S.ndof, (len(y1), S.ndof)
    Gc = exact_curve(t); pts = {}; worst = 0.; badpts = 0
    for ph in ("L", "H"):
        x, y, w = S.pts[ph]; u, v, bad = T3.vel(S, ph, y1, x, y); badpts += int(np.count_nonzero(bad))
        a, b = D.uref(x, y, t); e = np.hypot(u - a, v - b)
        d, r = dist_to_trig(Gc, x + 1j*y); worst = max(worst, r); pts[ph] = (x, y, w, e, d)
    cut = np.array([i*N + j for i, j in S.cut]); col = columns(pts, cut, N)
    im = interface_metrics(c1, Gc, state(run, 0)[0])
    o = dict(k=k, t=t, ndof=int(S.ndof), bad_points=badpts, foot_residual=worst, npts={ph: int(len(pts[ph][0])) for ph in pts},
             cols={f"{r}|{p}": dict(l2=v[0], linf=v[1], n=v[2], sumw=v[3]) for (r, p), v in col.items()},
             pos=im['pos'], area=im['area'], foot_residual_iface=im['foot'])
    return o

# ---------------- gate ----------------
def gate(run, N):
    M = MSTEP[N]; tau = TE/M; h = 1.0/N; L = [json.loads(l) for l in open(f"{run}/log")]
    done = L[-1].get("done"); stopped = [l for l in L if "stopped" in l]; lines = [l["lines"] for l in L if "lines" in l][0]
    recs = {l["rec"]["k"]: l["rec"] for l in L if "rec" in l and l["rec"]["k"] >= 1}
    g = {}
    for fn in sorted(os.listdir(run)):
        if fn.startswith("gate") and fn.endswith(".jsonl"):
            for l in open(f"{run}/{fn}"):
                r = json.loads(l); g.setdefault(r["k"], r)
    o = dict(M=M, done=bool(done), stopped=len(stopped), steps=len(recs), steps_ok=sorted(recs) == list(range(1, M + 1)), gate_steps_ok=sorted(g) == list(range(1, M + 1)))
    o["bad_w_max"] = max(r["bad_w"] for r in recs.values())
    ok_stop = True; worst = {}
    for k, r in recs.items():
        s = r["stop"]
        for key in ("curve", "theta"): worst[key] = max(worst.get(key, 0), s[key]/lines[key]); ok_stop &= s[key] <= lines[key]
        ok_stop &= (s["map"] <= lines["map"]) or (s["map"] < 8.9e-16)
    o["stop_ok"] = bool(ok_stop); o["stop_worst_ratio_to_line"] = worst
    rl = [r["ratio"] for r in recs.values()]; rg = [g[k]["ratio"] for k in g]
    o["ratio_log"] = [min(x[0] for x in rl), max(x[1] for x in rl)]; o["ratio_gate"] = [min(x[0] for x in rg), max(x[1] for x in rg)]
    o["ratio_ok"] = bool(min(o["ratio_log"][0], o["ratio_gate"][0]) >= 2.346 and max(o["ratio_log"][1], o["ratio_gate"][1]) <= 3.066)
    # R: tight side (gap included, kappa stage + end with the factor), loose side (no gap, kappa stage only)
    ks = sorted(g); eta2 = sum(g[k]["eta"]**2 for k in ks)/tau
    tight = math.sqrt(eta2) + sum(g[k]["m"] + g[k]["qend"] + (g[k]["kappa"][0] + g[k]["kappa"][1])*(1 + tau*h**-1.5) + g[k]["s"] + g[k]["st"] + g[k]["area"] + sum(g[k]["omega"]) + sum(g[k]["gap"])*tau*h**4 for k in ks)
    loose = math.sqrt(eta2) + sum(g[k]["m"] + g[k]["qend"] + g[k]["kappa"][0]*(1 + tau*h**-1.5) + g[k]["s"] + g[k]["st"] + g[k]["area"] + sum(g[k]["omega"]) for k in ks)
    o["R_over_h4_tight"] = tight/h**4; o["R_over_h4_loose"] = loose/h**4; o["R_ok_tight"] = bool(tight <= .1*h**4); o["R_ok_loose"] = bool(loose <= .1*h**4)
    o["gate_pass_tight"] = bool(o["done"] and o["steps_ok"] and o["gate_steps_ok"] and o["stopped"] == 0 and o["bad_w_max"] == 0 and o["stop_ok"] and o["ratio_ok"] and o["R_ok_tight"])
    o["gate_pass_loose"] = bool(o["done"] and o["steps_ok"] and o["gate_steps_ok"] and o["stopped"] == 0 and o["bad_w_max"] == 0 and o["stop_ok"] and o["ratio_ok"] and o["R_ok_loose"])
    return o

# ---------------- table ----------------
def table(outdir):
    data = {N: json.load(open(f"{outdir}/read_{N}.json")) for N in MSTEP}
    names = ("T/3", "2T/3", "T"); out = dict(m1=[], m2=[], g3pos=[], g3area=[])
    for ti, nm in enumerate(names):
        for key in data[36]["times"][ti]["cols"]:
            r, p = key.split("|");
            for nrm in ("l2", "linf"):
                E = [data[N]["times"][ti]["cols"][key][nrm] for N in (36, 48, 60)]
                sl = (slope(E[0], E[1], 36, 48), slope(E[1], E[2], 48, 60)); row = dict(time=nm, region=r, phase=p, norm=nrm, E=E, p=list(sl))
                if r == "int" and p in ("L", "H"): out["m1"].append(row)
                if r in ("near", "all"): out["m2"].append(row)
        for q in ("l2", "max"):
            E = [data[N]["times"][ti]["pos"][q] for N in (36, 48, 60)]; out["g3pos"].append(dict(time=nm, norm=q, E=E, p=[slope(E[0], E[1], 36, 48), slope(E[1], E[2], 48, 60)]))
        E = [data[N]["times"][ti]["area"]["dev"] for N in (36, 48, 60)]
        out["g3area"].append(dict(time=nm, E=E, p=[slope(E[0], E[1], 36, 48), slope(E[1], E[2], 48, 60)] if min(E) > 0 else None))
    return out

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "gate": print(json.dumps(gate(sys.argv[2], int(sys.argv[3])), indent=1, default=float))
    elif mode == "table": print(json.dumps(table(sys.argv[2]), indent=1, default=float))
    elif mode == "read":
        load_modules(); run, N = sys.argv[2], int(sys.argv[3]); M = MSTEP[N]
        which = [int(v) for v in sys.argv[4].split(",")] if len(sys.argv) > 4 else [1, 2, 3]
        times = [read_time(run, N, k*M//3, M) for k in which]; print(json.dumps(dict(N=N, M=M, which=which, times=times), default=float))
