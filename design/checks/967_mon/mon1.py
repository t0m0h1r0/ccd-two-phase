"""#967 gate 1: the count of D (Delta_3, 2T/3, light phase) at the START placement and at the two placements moved by +-delta. Sheet: V_967_LINES.md at lines.json "fixed_at", section 2.
No state and no record of any run is read. The formulas are the functions of 955_kazoe_e/kcore.py; count() is that function with the lines of CHANGES replaced.
mon1.py [NAME]              the count, ONCE (refuses if out/mon1 exists). Through the ledger only.
mon1.py --try STAGES NAME   tool runs: grids 18 and 21, tool circle only (STAGES: check,rows,s56,base,plus,diff)
mon1.py --self NAME         the pure functions on made-up numbers (no numpy)
mon1.py --stage KIND CFG    one stage in its own process (called by the two above)"""
import os, sys, json, time, re, math, subprocess, resource, hashlib
HERE = os.path.dirname(os.path.abspath(__file__)); CHECKS = os.path.dirname(HERE); ROOT = os.path.dirname(os.path.dirname(CHECKS)); D955, D954, STEP = CHECKS + "/955_kazoe_e", CHECKS + "/954_lambda", ROOT + "/crest/step"
SHEET = "ca02b64dbfa08350f9534c4fd3ea8ea2efa500fc"; REV = "18c85e93d53b5d98d94cf97c4953499ca7fffeed"
BLOB = {"kcore.py": "3195802c2b9cf93192519889aab1bc1bec3ceb70", "kink.py": "8e9dca2ad23e429a2eaf1cbf82878915b5ae9720", "lines.json": "e904fd2fb47006e214bcc028b3cd8229a0e451c0"}
LIN = json.load(open(HERE + "/lines.json")); L1 = LIN["mon1"]

# ---------- what is replaced in kcore.count (row S1); (old, new), every old text must occur exactly once ----------
E1 = '    G_["E1"] = row(float(abs(lam[-1]/lam_ref - 1)), L["e1_rel"])\n'
TAIL = '    if failed and not go_on: return dict(gates=G_, failed=failed, info=info, values=None, E10=None, notes=[])\n'      # from here to the end of the function
NEW_TAIL = '''    info.update(lam_max=float(lam[-1]), n_hard=int(hard.sum()), n_excluded=int((~use).sum()))
    return dict(gates=G_, failed=failed, info=info, norm={k_: D[k_]["Delta3"]["2T/3"]["L"] for k_ in ("all", "hard")}, m=m, c=c, masks=dict(all=use, hard=hard))
'''
def new_source(src):
    assert src.count(E1) == 1 and src.count(TAIL) == 1, "kcore.count is not the text this script was written for"
    return src[:src.index(TAIL)].replace(E1, "    if lam_ref is not None: " + E1.lstrip()) + NEW_TAIL
def changed_lines():
    """the list of row S1: unified diff without context, line numbers of kcore.py."""
    import difflib, inspect, kcore
    src, first = inspect.getsourcelines(kcore.count); new = new_source("".join(src)).splitlines(True); o = []
    for tag, a, b, c, d in difflib.SequenceMatcher(None, src, new, autojunk=False).get_opcodes():
        if tag != "equal": o += [f"-{first + i}: {src[i].rstrip()}" for i in range(a, b)] + [f"+: {x.rstrip()}" for x in new[c:d]]
    return o
def count(*a, **k):
    import inspect, kcore
    ns = dict(vars(kcore)); exec(compile(new_source(inspect.getsource(kcore.count)), "count_967", "exec"), ns); return ns["count"](*a, **k)

# ---------- pure functions ----------
def decide(rows_ok, plus, minus, line):
    """section 2.6, from the top: (row, word, sign)."""
    if not rows_ok or not all(isinstance(v, float) and math.isfinite(v) for v in (plus, minus)): return 0, "外れる", None
    m = min(plus, minus)
    if m <= line: return 1, "通る", "+δ" if plus <= minus else "−δ"
    if m > line: return 2, "外れる", None
    return 3, "外れる", None
def row_s4(norm, modes, hard, l):
    rel = abs(norm/l["s4_norm"] - 1); return dict(value=rel, line=l["s4_rel"], modes=modes, hard=hard, norm=norm, ok=bool(rel <= l["s4_rel"] and modes == l["s4_modes"] and hard == l["s4_hard"]))
def limits(used, l):
    """(seconds left of the ticket, wall stop of the start): section 2.5."""
    left = l["core_s"] - used; return left, min(l["wall_s"], left - l["margin_s"])
def corners(N, R, a, b):
    """number of grid corners whose side of the exact circle (r <= R, periodic) differs between the centres a and b."""
    ins = lambda c, i, k: math.hypot(*(((v/N - w + .5) % 1.) - .5 for v, w in zip((i, k), c))) <= R; return sum(ins(a, i, k) != ins(b, i, k) for i in range(N) for k in range(N))
def scrub(s): return re.sub(r"(?:/[\w.+\-]+)+/", "", str(s))                        # no absolute path in an output
def used_seconds(gate): return sum(e["seconds"] for e in json.load(open(HERE + "/used.json"))[gate])
def add_used(gate, **e):
    u = json.load(open(HERE + "/used.json")); u[gate].append(e)
    with open(HERE + "/used.tmp", "w") as f: json.dump(u, f, indent=1, ensure_ascii=False)
    os.replace(HERE + "/used.tmp", HERE + "/used.json")
def cpu(): return sum(r.ru_utime + r.ru_stime for r in (resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)))
def write(path, o):
    with open(path + ".tmp", "w") as f: json.dump(o, f, indent=1, ensure_ascii=False, default=float)
    os.replace(path + ".tmp", path)

def is_ticket(cfg, prob): return (cfg["grid"], cfg["radius"], cfg["centre"]) == (48, prob.RADIUS, list(prob.CTR)) and cfg["shift"] == dict(plus=[2.34375e-4, 3.125e-4], minus=[-2.34375e-4, -3.125e-4])
def ticket(): return json.loads(json.dumps(dict(tool=False, grid=L1["grid"], radius=L1["radius"], centre=L1["centre"], shift=dict(plus=L1["delta"], minus=[-v for v in L1["delta"]]), work=HERE + "/_work/mon1")))

# ---------- one stage ----------
def run_stage(kind, cfg):
    t0 = time.time(); sys.path.insert(0, D954); sys.path.insert(0, D955)
    import kcore, prob
    TICK = is_ticket(cfg, prob)
    if cfg["tool"]: assert cfg["grid"] in (18, 21) and cfg["radius"] != prob.RADIUS and cfg["centre"] != list(prob.CTR), "tool runs: grids 18, 21 and the tool circle only"
    else: assert TICK, "not the settings of the sheet"
    W = cfg["work"]; L9 = json.load(open(D955 + "/lines.json")); N, R = cfg["grid"], cfg["radius"]
    cen = lambda p: tuple(v + d for v, d in zip(cfg["centre"], cfg["shift"][p])) if p != "base" else tuple(cfg["centre"])
    E = kcore.load({"rows": 18, "s56": 21}.get(kind, N), .3 if kind == "s56" else R); np, RM, G, K = E["np"], E["RM"], E["G"], E["K"]
    def settings():
        """row S2: everything of the start placement but its centre and kink.X0."""
        env = ("N", "NC", "M", "RHO", "RV", "CASE", "WT", "PAD", "NGQ", "NGCT", "XCROSS", "R2DROPN", "FINALPROJ", "R2ETA", "SHIFT", "THS_", "NTH", "NG", "R2SEED", "OFF", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")
        return json.loads(json.dumps(dict(grid=E["N"], Nc=E["NC"], module=[RM.N, RM.NC], env={k: os.environ.get(k) for k in env}, radius=float(E["t4"].R0), rho=dict(G.rho), rho_T3=dict(E["T3"].rho), MU=dict(RM.MU), SG=E["SG"], SGM=E["D"].SGM, CASE=E["D"].CASE, WT=E["D"].WT, WL=E["D"].WL, curve_ops=RM.curve_ops.__name__,
            quadrature=dict(space=[E["R"].Space.__init__.__defaults__[0], RM.NGC], step=E["T3"].NGQ, points=list(G.points.__defaults__), PAD=E["R"].Space.PAD, curve=E["R"].Space.__init__.__defaults__[1:]), TE=[kcore.TE, prob.TE, E["D"].T], M0=L1["M0"], j=L1["j"],
            kink=dict(R=K.R, R2=K.R2, R1=K.R1, W=K.W, LAM=K.LAM, UV=K.UV.tolist(), bL=K.bL, MU=K.MU, RHO=K.RHO, NOH=K.NOH), lines_955=L9), default=float))
    def velocity(S, x, y, coef):
        B, bad = G.bmat(S, "L", x, y); return B @ coef, int(bad.sum())
    def gap(Sa, a, Sb, b, pts, sh):
        """sqrt(sum w |b(x + sh) - a(x)|^2) on the points pts (section 2.2); also the number of points outside the coefficients."""
        x, y, w = pts; u, n1 = velocity(Sb, x + sh[0], y + sh[1], b); v, n2 = velocity(Sa, x, y, a); d = u - v; n = len(x); return float(np.sqrt(w @ (d[:n]**2 + d[n:]**2))), n1 + n2
    field = lambda o, part: kcore.D_field(o["m"]["lam"], o["m"]["Y"], o["c"], o["masks"][part], L1["M0"], L1["j"])
    if kind == "check":                                                            # S1, S2
        git = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True, check=True).stdout
        tree = lambda rel: {l.split("\t")[1]: l.split()[2] for l in git("ls-tree", "-r", "--full-tree", REV, rel).splitlines()}
        want = {**tree("crest/step/"), **{f"design/checks/955_kazoe_e/{f}": b for f, b in BLOB.items()}, **{k: v for f in ("prob.py", "guard.py", "words.py") for k, v in tree(f"design/checks/954_lambda/{f}").items()}}
        here = {os.path.relpath(os.path.join(d, f), ROOT) for d, _, fs in os.walk(STEP) if "__pycache__" not in d for f in fs} | {k for k in want if not k.startswith("crest/step/")}
        bad = sorted((set(want) ^ here) | {k for k in set(want) & here if kcore.blob(f"{ROOT}/{k}") != want[k]} | {k for k, v in tree("design/checks/955_kazoe_e/").items() if k in want and want[k] != v})
        s, c = {}, {}
        for p in ("base", "plus", "minus"): kcore.place(E, cen(p)); c[p] = prob.circle(E, cen(p), R); s[p] = dict(centre=list(cen(p)), X0=K.X0.tolist(), settings=settings())
        nodes = {p: E["RM"].evalz(c[p], np.arange(len(c[p]))) for p in c}; far = {p: float(np.abs(nodes[p] - nodes["base"] - complex(*cfg["shift"][p])).max()) for p in ("plus", "minus")}; coef = {p: float(np.abs(c[p] - c["base"] - complex(*cfg["shift"][p])).max()) for p in ("plus", "minus")}
        differ = {p: [k for k in s["base"]["settings"] if s[p]["settings"][k] != s["base"]["settings"][k]] for p in ("plus", "minus")}; moved = all(s[p]["X0"] == s[p]["centre"] for p in s)
        o = dict(S1=dict(value=len(bad), line=0, ok=not bad and len(want) > 40, files=len(want), differ=bad, count_changes=changed_lines()),
                 S2=dict(value=max(far.values()), line=L1["s2_curve"], ok=not any(differ.values()) and moved and max(far.values()) <= L1["s2_curve"], differ=differ, X0_is_centre=moved, curve_nodes=far, record_curve_coefficients=coef),
                 centres={p: s[p]["centre"] for p in s}, settings=s["base"]["settings"], versions=dict(python=sys.version.split()[0], numpy=np.__version__, scipy=__import__("scipy").__version__), threads=E["threads"])
    elif kind == "rows":                                                           # E5, E6, E8 on grid 18 (955 stage.py "rows")
        g = dict(E5=kcore.e5(E, L9), E6=kcore.e6(E, L9), **kcore.e8(E, L9)); o = dict(gates=g, failed=[n for n, v in g.items() if not v["ok"]])
    elif kind == "s56":                                                            # S5, S6: tool circle, grid 21, one cell apart
        sh = (1/21, 0.); a, b = (count(E, (.5 + s, .5), .3, L9, None) for s in (0., sh[0])); Sa, Sb = a["m"]["S"], b["m"]["S"]; fa, fb = field(a, "all"), field(b, "all"); pts = Sa.pts["L"][:3]; n = a["norm"]["all"]
        (s5, bad5), (_, bad6) = gap(Sa, fa, Sb, fb, pts, sh), (0, velocity(Sb, *pts[:2], fb)[1]); s6 = gap(Sa, fa, Sb, fb, pts, (0., 0.))[0]
        o = dict(S5=dict(value=s5/n, line=L1["s5_max"], ok=bool(s5/n <= L1["s5_max"] and not bad5), outside=bad5), S6=dict(value=s6/n, line=L1["s6_min"], ok=bool(s6/n >= L1["s6_min"]), outside=bad6),
                 record_tool_circle=dict(rows_of_955_failed=[a["failed"], b["failed"]], norms=[a["norm"]["all"], b["norm"]["all"]]))
    elif kind in ("base", "plus", "minus"):                                        # S3 (and S4 for the placement as run)
        ctr = cen(kind); r = count(E, ctr, R, L9, L9["e1_base"] if kind == "base" and not cfg["tool"] else None); S = r["m"]["S"]; same = settings() == json.load(open(W + "/check.json"))["settings"]
        x, y, w = S.pts["L"][:3]; np.savez(f"{W}/{kind}.npz", all=field(r, "all"), hard=field(r, "hard"), curve=r["m"]["P"]["c"], x=x, y=y, w=w)
        nm = lambda n: f"{int(n[0])},{int(n[1])}"; ext = {ph: {**{nm(n): "inner" for n in cidx if n[0] != "const"}, **{nm(n): sorted([nm(k), int(e)] for k, e in t if e) for n, t in ties.items()}} for ph, (cidx, ties) in S.ext_rows.items()}
        write(f"{W}/{kind}_ext.json", dict(ext=ext, cut=sorted([int(i), int(k)] for i, k in S.cut)))
        o = dict(placement=kind, centre=list(ctr), X0=K.X0.tolist(), S3=dict(ok=not r["failed"], failed=r["failed"], gates=r["gates"]), S2_again=dict(ok=same and K.X0.tolist() == list(ctr)), info=r["info"], norm=r["norm"])
        if kind == "base": o["S4"] = row_s4(r["norm"]["all"], r["info"]["nz"], r["info"]["n_hard"], L1)
    elif kind == "diff":                                                           # the two differences, S7, the records of 2.4
        f = {p: np.load(f"{W}/{p}.npz") for p in ("base", "plus", "minus")}; X = {p: json.load(open(f"{W}/{p}_ext.json")) for p in f}; S = {p: RM.R.Space(f[p]["curve"], RM.N, RM.MU, ngc=RM.NGC) for p in f}; P = {p: tuple(f[p][k] for k in "xyw") for p in f}; o = dict(S7={}, record={})
        o["record_points_rebuilt"] = {p: bool(all(np.array_equal(a, b) for a, b in zip(S[p].pts["L"][:3], P[p]))) for p in f}; o["outside"] = 0
        for p in ("plus", "minus"):
            sh = cfg["shift"][p]; v = {}
            for part in ("all", "hard"): v[part], n = gap(S["base"], f["base"][part], S[p], f[p][part], P["base"], sh); o["outside"] += n
            back, n = gap(S[p], f[p]["all"], S["base"], f["base"]["all"], P[p], (-sh[0], -sh[1])); o["outside"] += n; o[p] = v["all"]
            o["S7"][p] = dict(value=abs(back - v["all"]), line=L1["s7_max"], ok=bool(abs(back - v["all"]) <= L1["s7_max"]), on_moved_points=back)
            e = {ph: [X[q]["ext"][ph] for q in ("base", p)] for ph in "LH"}
            o["record"][p] = dict(difference_hard_only=v["hard"], corners=corners(N, R, cen("base"), cen(p)), ties_differ={ph: sum(a.get(n) != b.get(n) for n in set(a) | set(b)) for ph, (a, b) in e.items()}, of_them_only_in_one={ph: len(set(a) ^ set(b)) for ph, (a, b) in e.items()},
                                  cut_cells_differ=len({tuple(k) for k in X["base"]["cut"]} ^ {tuple(k) for k in X[p]["cut"]}))
        o["S7"]["ok"] = all(o["S7"][p]["ok"] for p in ("plus", "minus")) and o["outside"] == 0
    st = dict(l.split(":", 1) for l in open("/proc/self/status")); o.update(secs=time.time() - t0, peak_rss_GB=int(st["VmHWM"].split()[0])/2**20, peak_virtual_GB=int(st["VmPeak"].split()[0])/2**20)
    write(f"{W}/{kind}.json", o)

# ---------- the one start ----------
def flow(cfg, stages, budget, out):
    """2.5: S1, S2 -> E5, E6, E8 -> S5, S6 -> base -> plus -> minus -> S7; stops at the first stage that is off."""
    t0 = time.time(); S = dict(sheet=SHEET, tool=cfg["tool"], used_before_s=used_seconds("mon1"), wall_stop_s=budget, row=0, word="外れる", why="started, not finished", stages={}); save = lambda: write(out + "/summary.json", {**S, "secs": time.time() - t0, "cpu_secs": cpu()})
    good = dict(check=lambda o: o["S1"]["ok"] and o["S2"]["ok"], rows=lambda o: not o["failed"], s56=lambda o: o["S5"]["ok"] and o["S6"]["ok"], base=lambda o: o["S3"]["ok"] and o["S2_again"]["ok"] and (cfg["tool"] or o["S4"]["ok"]), plus=lambda o: o["S3"]["ok"] and o["S2_again"]["ok"], diff=lambda o: o["S7"]["ok"]); good["minus"] = good["plus"]
    save(); why = None
    for kind in stages:
        left = budget - (time.time() - t0); f = f"{cfg['work']}/{kind}.json"
        if left <= 1: why = f"time: not started {kind}"; break
        if os.path.exists(f): os.remove(f)
        try: p = subprocess.run([sys.executable, "-B", "-I", HERE + "/mon1.py", "--stage", kind, json.dumps(cfg)], timeout=left, capture_output=True, text=True)
        except subprocess.TimeoutExpired: why = f"time: {kind} was stopped"; break
        if p.returncode or not os.path.exists(f): why = f"{kind} failed ({p.returncode}): " + scrub(p.stderr.strip()[-300:]); break
        o = S["stages"][kind] = json.load(open(f)); write(f"{out}/{kind}.json", o); ok = bool(good[kind](o)); print(kind, "OK" if ok else "NG", "secs %.1f rss %.2f virtual %.2f GB" % (o["secs"], o["peak_rss_GB"], o["peak_virtual_GB"]), flush=True); save()
        if not ok: why = f"row off in {kind}"; break
        if cfg["tool"] and kind == "plus":                                         # the tool run counts one moved circle only
            import shutil
            for e in (".npz", "_ext.json"): shutil.copyfile(f"{cfg['work']}/plus{e}", f"{cfg['work']}/minus{e}")
    d = S["stages"].get("diff"); b = S["stages"].get("base")
    if d and b:
        S.update(difference=dict(plus=d["plus"], minus=d["minus"]), over_base={p: d[p]/b["norm"]["all"] for p in ("plus", "minus")}, line=L1["line"])
    S["row"], S["word"], S["sign"] = decide(why is None and d is not None and b is not None, *((d["plus"], d["minus"]) if d else (None, None)), L1["line"]); S["why"] = why or ("all rows hold" if d and b else "only some stages were asked for"); save()
    print(json.dumps({k: S.get(k) for k in ("tool", "row", "word", "sign", "why", "difference", "over_base")}, ensure_ascii=False), flush=True); return S

def self_test():
    ok = {}; ln = L1["line"]; ok["decide"] = [decide(True, a, b, ln) for a, b in ((ln, 1.), (1., ln), (ln/2, ln/2), (1., 1.), (float("nan"), 0.))] + [decide(False, 0., 0., ln)] == [(1, "通る", "+δ"), (1, "通る", "−δ"), (1, "通る", "+δ"), (2, "外れる", None), (0, "外れる", None), (0, "外れる", None)]
    ok["s4"] = [row_s4(8.15726e-8*r, m, h, L1)["ok"] for r, m, h in ((1 + 9e-5, 2639, 481), (1 + 2e-4, 2639, 481), (1, 2641, 481), (1, 2639, 484))] == [True, False, False, False]
    ok["limits"] = limits(0, L1) == (180, 175) and limits(30, L1) == (150, 145); ok["line"] = abs(.05*2.878123e-6/ln - 1) < 1e-12 and abs(math.hypot(*L1["delta"])/(.01875/48) - 1) < 1e-12
    ok["scrub"] = scrub("File /a/b-c/d.py: no /x/y") == "File d.py: no y"; ok["corners"] = corners(20, .3, (.5, .5), (.55, .5)) > 0 == corners(20, .3, (.5, .5), (.5, .5))
    sys.path.insert(0, D955); sys.path.insert(1, D954); ch = changed_lines(); ok["changes"] = len(ch) > 3; compile(new_source(__import__("inspect").getsource(__import__("kcore").count)), "x", "exec")
    import prob; t = ticket(); ok["ticket"] = is_ticket(t, prob) and not is_ticket(dict(t, grid=18), prob)
    print("\n".join(ch)); print(json.dumps(ok)); return all(ok.values())

def main():
    a = sys.argv[1:]
    if LIN.get("fixed_at") != SHEET: raise SystemExit("STOP(not fixed): lines.json carries no fixed sheet; nothing computed")
    if a[:1] == ["--stage"]: return run_stage(a[1], json.loads(a[2]))
    if a[:1] == ["--self"]:
        t = time.time(); ok = self_test(); add_used("mon1", what="--self", seconds=round(max(time.time() - t, cpu()), 2), ok=ok); return sys.exit(0 if ok else 1)
    used = used_seconds("mon1")
    if a[:1] == ["--try"]:
        left = L1["try_s"] - used
        if left < 3: raise SystemExit(f"STOP: {used:.1f} s of the {L1['try_s']} s for tool runs are used")
        cfg = dict(tool=True, grid=18, radius=.3, centre=[.5, .5], shift=dict(plus=[1/18, 0.], minus=[1/18, 0.]), work=HERE + "/_work/try1"); out = HERE + "/out/try1"; os.makedirs(cfg["work"], exist_ok=True); os.makedirs(out, exist_ok=True); t = time.time()
        S = flow(cfg, a[1].split(","), left, out); add_used("mon1", what="--try " + a[1], seconds=round(max(time.time() - t, cpu()), 2), why=S["why"]); print("used so far", round(used_seconds("mon1"), 2)); return
    if a not in ([], ["967_mon1"]): raise SystemExit("STOP: unknown arguments")
    left, budget = limits(used, L1)
    if left < L1["enter_s"]: raise SystemExit(f"流していない: {left:.1f} s of the ticket are left, below {L1['enter_s']}")
    cfg = ticket(); out = HERE + "/out/mon1"
    try: os.makedirs(out, exist_ok=False)
    except FileExistsError: raise SystemExit("STOP(once): out/mon1 exists; the count runs once")
    os.makedirs(cfg["work"], exist_ok=True); flow(cfg, ["check", "rows", "s56", "base", "plus", "minus", "diff"], budget, out)
if __name__ == "__main__": main()
