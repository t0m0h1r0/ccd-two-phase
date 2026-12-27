"""One stage in its own process: stage.py KIND CONFIG_JSON NAME.  KIND = check | rows | place:base | place:half. Writes into CONFIG['out']."""
import os, sys, json, time, hashlib, platform, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import kcore, prob, words

kind, cfg = sys.argv[1], json.loads(sys.argv[2]); OUT = cfg["out"]; t0 = time.time(); N = cfg["main"]; L = dict(json.load(open(cfg["lines_file"])), **cfg.get("lines_over", {}))
TICKET = dict(ctr=list(prob.CTR), radius=prob.RADIUS)
if cfg["tool"]: assert N not in (24, 36, 48) and cfg["ctr"] != TICKET["ctr"] and cfg["radius"] != TICKET["radius"], "tool rows: non-ticket grids and circle only"
else: assert (N, cfg["ctr"], cfg["radius"], cfg["lines_file"], cfg.get("lines_over"), cfg.get("go_on")) == (48, TICKET["ctr"], TICKET["radius"], HERE + "/lines.json", None, None)
def peak():
    s = dict(l.split(":", 1) for l in open("/proc/self/status")); return dict(secs=time.time() - t0, peak_rss_GB=int(s["VmHWM"].split()[0])/2**20, peak_virtual_GB=int(s["VmPeak"].split()[0])/2**20)
def write(name, o):
    with open(f"{OUT}/{name}.tmp", "w") as f: json.dump(o, f, indent=1, ensure_ascii=False, default=float)
    os.replace(f"{OUT}/{name}.tmp", f"{OUT}/{name}.json")
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
E = kcore.load(18 if kind == "rows" else N, cfg["radius"]); np, RM, G = E["np"], E["RM"], E["G"]

if kind == "check":                                             # section 6
    prob.circle(E, prob.centre(N, 0.0, cfg["ctr"]), cfg["radius"]); K = E["K"]
    want = dict(N=str(N), NC=str(2*N//3), RHO="1000", RV="100", CASE="tgs", WT="mass", PAD="1", NGQ="12", NGCT="24", XCROSS="1", R2DROPN="1", FINALPROJ="ne", R2ETA="0", SHIFT="0", THS_="256")
    got = dict(env={k: os.environ.get(k) for k in want}, NG_unset="NG" not in os.environ, rho=dict(G.rho), MU=dict(RM.MU), SGM=E["D"].SGM, SG=E["SG"], CASE=E["D"].CASE, WT=E["D"].WT, WL=E["D"].WL, curve_ops=RM.curve_ops.__name__,
               R0=float(E["t4"].R0), PAD=E["R"].Space.PAD, NGQ=E["T3"].NGQ, start_points=list(G.points.__defaults__), space_points=[E["R"].Space.__init__.__defaults__[0], RM.NGC], TE=words.TE, N=N, Nc=E["NC"],
               centres={p: list(prob.centre(N, s, cfg["ctr"])) for p, s in prob.SHIFTS.items()}, radius=cfg["radius"], kink=dict(R=K.R, R2=K.R2, R1=K.R1, W=K.W, LAM=K.LAM, UV=K.UV.tolist()))
    near = lambda a, b: all(abs(a[p]/b[p] - 1) < 1e-14 for p in b)
    ok = dict(env=got["env"] == want, NG_unset=got["NG_unset"], rho=near(got["rho"], {"L": 1e-3, "H": 1.0}), MU=near(got["MU"], {"L": 1e-4, "H": 1e-2}), SGM=got["SGM"] == .1 == got["SG"], case=(got["CASE"], got["WT"]) == ("tgs", "mass"),
              weights=abs(got["WL"]/(E["D"].rL/(E["D"].rL + E["D"].rH)) - 1) < 1e-15, curve_ops=got["curve_ops"] == "curve_ops_w", R0=got["R0"] == cfg["radius"], PAD=got["PAD"] == 1,
              NGQ=got["NGQ"] == 12, start_points=got["start_points"] == [6, 24], space_points=got["space_points"] == [8, 16], TE=got["TE"] == .075, Nc=E["NC"] == 2*N//3)
    step = prob.STEP; man = json.load(open(step + "/MANIFEST.json")); used = sorted({os.path.relpath(m.__file__, step) for m in list(sys.modules.values()) if (getattr(m, "__file__", None) or "").startswith(step + os.sep)} | {"a14.py"})
    s = {f: sha(f"{step}/{f}") for f in used}
    ok["sha256_crest_step"] = all(f in man and s[f] == man[f]["sha256_copy"] for f in used)
    blobs = {f: subprocess.run(["git", "-C", HERE, "rev-parse", f"{kcore.REV}:design/checks/842_a_runs/kink/{f}"], capture_output=True, text=True).stdout.strip() for f in kcore.BLOB}
    ok["blob_kink_tk"] = blobs == kcore.BLOB and kcore.blob(HERE + "/kink.py") == blobs["kink.py"]
    s.update({"955/" + f: sha(f"{HERE}/{f}") for f in ("kink.py", "kcore.py", "stage.py", "run.py", "lines.json")}); s.update({"954/" + f: sha(f"{kcore.B954}/{f}") for f in ("prob.py", "guard.py", "words.py")})
    print("SETTINGS", json.dumps(got), flush=True)
    write("check", dict(settings=got, sha256=s, blobs=blobs, ok=ok, all_ok=all(ok.values()), lines=L, versions=dict(python=platform.python_version(), numpy=np.__version__, scipy=__import__("scipy").__version__), threads=E["threads"], **peak()))
elif kind == "rows":                                            # E5, E6, E8a, E8b, E8c on the tool circle (grid 18)
    g = {}
    for name, fun in (("E5", lambda: dict(E5=kcore.e5(E, L))), ("E6", lambda: dict(E6=kcore.e6(E, L))), ("E8", lambda: kcore.e8(E, L))):
        try: g.update(fun())
        except Exception as ex: g[name] = dict(value=None, line=None, ok=False, error=f"{type(ex).__name__}: {ex}")
    write("rows", dict(gates=g, failed=[n for n, v in g.items() if not v["ok"]], **peak()))
    print("ROWS", json.dumps({n: (v["value"], v["ok"]) for n, v in g.items()}), flush=True)
else:
    place = kind.split(":")[1]; ctr = prob.centre(N, prob.SHIFTS[place], cfg["ctr"])
    try:
        if cfg["tool"]:                                # E1 on a non-ticket grid: the value of #954's own function
            import core
            kcore.place(E, ctr); lam_ref = core.analyse(E, prob.circle(E, ctr, cfg["radius"]), False, json.load(open(kcore.B954 + "/lines.json")))["values"]["lam_all"]
        else: lam_ref = L[f"e1_{place}"]
        o = kcore.count(E, ctr, cfg["radius"], L, lam_ref, go_on=bool(cfg.get("go_on")))
    except Exception as ex:                            # section 4, first line
        o = dict(gates={}, failed=[f"not solved: {type(ex).__name__}: {ex}"], info={}, values=None, E10=None, notes=[])
    o = dict(note="始めの配置に止めた、1 次の式での、始めの硬い分のうち刻みに依らない分の見積もり。刻みに依る分は数えておらず、大きい事も在り得る。", place=place, grid=N, centre=list(ctr), **o, **peak())
    write(f"{N}_{place}", o)
    print("written", place, "failed", o["failed"], "notes", len(o["notes"]), "values", o["values"] is not None, "secs %.0f rss %.2f virtual %.2f GB" % (o["secs"], o["peak_rss_GB"], o["peak_virtual_GB"]), flush=True)
