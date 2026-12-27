"""One stage in its own process: stage.py KIND CONFIG_JSON NAME.  KIND = check | place:base | place:half. Writes into CONFIG['out']."""
import os, sys, json, time, hashlib, platform
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import kcore, prob, words

kind, cfg = sys.argv[1], json.loads(sys.argv[2]); OUT = cfg["out"]; t0 = time.time(); N = cfg["main"]
TICKET = dict(main=48, ctr=list(prob.CTR), radius=prob.RADIUS)
if cfg["tool"]:
    assert N not in (24, 36, 48) and cfg["ctr"] != TICKET["ctr"] and cfg["radius"] != TICKET["radius"], "tool rows: non-ticket grids and circle only"
    L = cfg["lines"]
else:
    assert (N, cfg["ctr"], cfg["radius"]) == (48, TICKET["ctr"], TICKET["radius"])
    L = json.load(open(HERE + "/lines.json"))
def peak():
    s = dict(l.split(":", 1) for l in open("/proc/self/status")); return dict(secs=time.time() - t0, peak_rss_GB=int(s["VmHWM"].split()[0])/2**20, peak_virtual_GB=int(s["VmPeak"].split()[0])/2**20)
def write(name, o):
    with open(f"{OUT}/{name}.tmp", "w") as f: json.dump(o, f, indent=1, ensure_ascii=False)
    os.replace(f"{OUT}/{name}.tmp", f"{OUT}/{name}.json")
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
E = kcore.load(N, cfg["radius"]); np, RM, G = E["np"], E["RM"], E["G"]

if kind == "check":
    prob.circle(E, prob.centre(N, 0.0, cfg["ctr"]), cfg["radius"])   # sets t4.R0 to the radius used, as #954 did before its check
    want = dict(N=str(N), NC=str(2*N//3), RHO="1000", RV="100", CASE="tgs", WT="mass", PAD="1", NGQ="12", NGCT="24", XCROSS="1", R2DROPN="1", FINALPROJ="ne", R2ETA="0", SHIFT="0", THS_="256")
    got = dict(env={k: os.environ.get(k) for k in want}, NG_unset="NG" not in os.environ, rho=dict(G.rho), MU=dict(RM.MU), SG=E["SG"], R0=float(E["t4"].R0), PAD=E["R"].Space.PAD, NGQ=E["T3"].NGQ, start_points=list(G.points.__defaults__), space_cut=RM.NGC, TE=words.TE, kink=dict(R=E["K"].R, R2=E["K"].R2, R1=E["K"].R1, W=E["K"].W, LAM=E["K"].LAM, UV=E["K"].UV.tolist()))
    near = lambda a, b: all(abs(a[p]/b[p] - 1) < 1e-14 for p in b)
    ok = dict(env=got["env"] == want, NG_unset=got["NG_unset"], rho=near(got["rho"], {"L": 1e-3, "H": 1.0}), MU=near(got["MU"], {"L": 1e-4, "H": 1e-2}), SG=got["SG"] == .1, R0=got["R0"] == cfg["radius"], PAD=got["PAD"] == 1,
              NGQ=got["NGQ"] == 12, start_points=got["start_points"] == [6, 24], space_cut=got["space_cut"] == 16, TE=got["TE"] == .075)
    step = prob.STEP; man = json.load(open(step + "/MANIFEST.json")); used = sorted({os.path.relpath(m.__file__, step) for m in list(sys.modules.values()) if (getattr(m, "__file__", None) or "").startswith(step + os.sep)} | {"a14.py"})
    s = {f: sha(f"{step}/{f}") for f in used}
    ok["sha256"] = all(f in man and s[f] == man[f]["sha256_copy"] for f in used) and sha(HERE + "/kink.py") == kcore.KINK_SHA
    s.update({"955/" + f: sha(f"{HERE}/{f}") for f in ("kink.py", "kcore.py", "stage.py", "run.py")}); s.update({"954/" + f: sha(f"{kcore.B954}/{f}") for f in ("prob.py", "guard.py", "words.py")})
    write("check", dict(settings=got, sha256=s, ok=ok, all_ok=all(ok.values()), lines=L, versions=dict(python=platform.python_version(), numpy=np.__version__, scipy=__import__("scipy").__version__), threads=E["threads"], **peak()))
else:
    place = kind.split(":")[1]; ctr = prob.centre(N, prob.SHIFTS[place], cfg["ctr"])
    if cfg["tool"]:                                    # the #954 values of a non-ticket grid: computed here by #954's own function
        import core
        kcore.place(E, ctr); ref = core.analyse(E, prob.circle(E, ctr, cfg["radius"]), False, json.load(open(kcore.B954 + "/lines.json")))["values"]
    else:
        ref = json.load(open(f"{kcore.B954}/out/count/48_{place}_base.json"))["values"]
    o = kcore.count(E, ctr, cfg["radius"], L, ref)
    o = dict(note="start configuration c0 only; no step of the scheme; D is an estimate for the stopped space, not a bound", place=place, centre=list(ctr), grid=N, finished=True, **o, **peak())
    write(f"{N}_{place}", o)
    print("written", place, "gates", json.dumps(o["gates"]), "ok" if o["values"] is not None else "INVALID", "secs %.0f rss %.2f virtual %.2f GB" % (o["secs"], o["peak_rss_GB"], o["peak_virtual_GB"]), flush=True)
