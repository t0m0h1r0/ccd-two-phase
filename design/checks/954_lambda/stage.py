"""One stage in its own process: stage.py KIND CONFIG_JSON NAME.  KIND = check | ex1 | place:GRID:base | place:GRID:half. Writes into CONFIG['out']."""
import os, sys, json, time, hashlib, platform
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import prob, uniform, core, words

kind, cfg = sys.argv[1], json.loads(sys.argv[2]); L = json.load(open(HERE + "/lines.json")); OUT = cfg["out"]; t0 = time.time()
TICKET = dict(ctr=list(prob.CTR), radius=prob.RADIUS)
if cfg["tool"]: assert not ({cfg["main"], cfg["ex1"], *cfg["extra"]} & {24, 36, 48}) and cfg["ctr"] != TICKET["ctr"], "tool rows: non-ticket grids and circle only"
else: assert (cfg["main"], cfg["extra"], cfg["ex1"], cfg["ctr"], cfg["radius"], cfg.get("fail")) == (48, [24, 36], 48, TICKET["ctr"], TICKET["radius"], None)
FAIL = cfg.get("fail") if cfg["tool"] else None
def peak():
    s = dict(l.split(":", 1) for l in open("/proc/self/status")); return dict(secs=time.time() - t0, peak_rss_GB=int(s["VmHWM"].split()[0])/2**20, peak_virtual_GB=int(s["VmPeak"].split()[0])/2**20)
def write(name, o):
    with open(f"{OUT}/{name}.tmp", "w") as f: json.dump(o, f, indent=1, ensure_ascii=False)
    os.replace(f"{OUT}/{name}.tmp", f"{OUT}/{name}.json")
def env_load(N):
    E = prob.load(N); import curve, r3t; E["area_quad"] = curve.area_quad; E["T"] = r3t; return E

if kind == "check":                                             # section 6
    E = env_load(cfg["main"]); c = prob.circle(E, prob.centre(cfg["main"], 0.0, cfg["ctr"]), cfg["radius"]); np, RM, G = E["np"], E["RM"], E["G"]
    N = cfg["main"]; want_env = dict(N=str(N), NC=str(2*N//3), RHO="1000", RV="100", CASE="tgs", WT="mass", PAD="1", NGQ="12", NGCT="24", XCROSS="1", R2DROPN="1", FINALPROJ="ne", R2ETA="0", SHIFT="0", THS_="256")
    got = dict(env={k: os.environ.get(k) for k in want_env}, NG_unset="NG" not in os.environ, rho=dict(G.rho), MU=dict(RM.MU), R0=float(E["t4"].R0), PAD=E["R"].Space.PAD, NGQ=E["T3"].NGQ, step_points_default=list(G.points.__defaults__), space_cut=RM.NGC, TE=words.TE,
               CTR=list(prob.CTR), RADIUS=prob.RADIUS, SHIFTS=prob.SHIFTS, curve_is="RM.make_c(NC, (CTR - .5)*N, N) after t4.R0", ctr_used=cfg["ctr"], radius_used=cfg["radius"], N=N, Nc=E["NC"])
    near = lambda a, b: all(abs(a[p]/b[p] - 1) < 1e-14 for p in b)
    ok = dict(env=got["env"] == want_env, NG_unset=got["NG_unset"], rho=near(got["rho"], {"L": 1e-3, "H": 1.0}), MU=near(got["MU"], {"L": 1e-4, "H": 1e-2}), R0=got["R0"] == cfg["radius"], PAD=got["PAD"] == 1, NGQ=got["NGQ"] == 12,
              points=got["step_points_default"] == [6, 24], space_cut=got["space_cut"] == 16, TE=got["TE"] == .075, ticket=prob.CTR == (.5473, .5119) and prob.RADIUS == .26 and prob.SHIFTS == {"base": 0.0, "half": 0.5}, Nc=E["NC"] == 2*N//3)
    step = prob.STEP; man = json.load(open(step + "/MANIFEST.json")); used = sorted({os.path.relpath(m.__file__, step) for m in list(sys.modules.values()) if (getattr(m, "__file__", None) or "").startswith(step + os.sep)} | {"a14.py"})
    sha = {f: hashlib.sha256(open(f"{step}/{f}", "rb").read()).hexdigest() for f in used}
    ok["sha256"] = all(f in man and sha[f] == man[f]["sha256_copy"] for f in used) and FAIL != "check"
    o = dict(settings=got, sha256=sha, ok=ok, all_ok=all(ok.values()), versions=dict(python=platform.python_version(), numpy=np.__version__, scipy=__import__("scipy").__version__), threads=E["threads"], lines=L, **peak())
    print("SETTINGS", json.dumps(got, ensure_ascii=False)); print("SHA256", json.dumps(sha)); write("check", o)
elif kind == "ex1":                                             # section 5, example 1
    E = env_load(cfg["ex1"]); np, sl = E["np"], E["sl"]; N = cfg["ex1"]; m = uniform.matrices(E, N, "L"); Z = m["Z"]; A, M = Z.T @ m["A"] @ Z, Z.T @ m["Munweighted"] @ Z; k = len(M)
    lam = float(sl.eigh((A + A.T)/2, (M + M.T)/2, eigvals_only=True, subset_by_index=[k - 1, k - 1])[0]); val = lam/N**2/E["RM"].MU["L"]; rel = val/(2*np.pi**2) - 1
    if FAIL == "ex1": rel = 1.0
    write("ex1", dict(N=N, lam_h2_over_nu=val, two_pi2=2*np.pi**2, rel=rel, ok=bool(abs(rel) <= L["ex1_rel"]), **peak()))
else:
    _, grid, place = kind.split(":"); N = int(grid); E = env_load(N); np = E["np"]; shift = prob.SHIFTS[place]; ctr = prob.centre(N, shift, cfg["ctr"]); c0 = prob.circle(E, ctr, cfg["radius"]); tag = f"{N}_{place}"
    res = {}
    for level in ("base", "raised"):
        try:
            if FAIL == f"{level}:{place}": raise np.linalg.LinAlgError("made-up failure (tool row)")
            res[level] = core.analyse(E, c0, level == "raised", L)
        except (np.linalg.LinAlgError, ValueError, FloatingPointError, AssertionError, RuntimeError) as ex:
            res[level] = dict(fail=[f"not solved: {type(ex).__name__}: {ex}"], checks={}, values=None)
        o = res[level]; write(f"{tag}_{level}", dict(place=place, grid=N, centre=ctr, level=level, fail=o["fail"], checks=o["checks"], values=None if (o["fail"] or res["base"]["fail"]) else o["values"], **peak()))
        if FAIL == f"kill:{place}" and level == "base": os._exit(9)
    b, r = res["base"], res["raised"]; bv = None if b["fail"] else b["values"]; rv = r["values"]
    word, why = words.placement_word(b["fail"], bv, r["fail"], rv, L)
    o = dict(note="matrices of the START configuration c0 and its points; one step of the run uses c_m = c0 + tau/2 K* y0 and half-step carried points, so this is not the step's matrix itself",
             place=place, shift_in_h=shift, centre=ctr, grid=N, finished=True, word=word, why=why, base=bv, raised=None if (b["fail"] or r["fail"]) else rv, base_fail=b["fail"], raised_fail=r["fail"], checks=dict(base=b["checks"], raised=r["checks"]), **peak())
    if N != cfg["main"]:                                        # other grids: record only, no word (section 3)
        o["word"] = "（記録だけ）" if word != "INVALID" else "INVALID"
    write(tag, o); print("written", tag, o["word"], "secs %.0f rss %.2f virtual %.2f GB" % (o["secs"], o["peak_rss_GB"], o["peak_virtual_GB"]), flush=True)
