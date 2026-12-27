"""#952: small cases with known answers for split.py (no scheme, no state of a run). python -B -I small.py NAME.
(1) shares and rows on made-up vectors; (2) word and thin label; (3) ring and neighbours on a made-up grid; (4) count stops without the permit line: a made-up remote on disk, git limited to the file protocol."""
import os, sys, json, copy, shutil, tempfile, subprocess, importlib.util
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"          # before numpy
import numpy as np

spec = importlib.util.spec_from_file_location("split952", os.path.join(os.path.dirname(os.path.abspath(__file__)), "split.py"))
S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
BAD = []
def say(name, got, want):
    ok = got == want; print("%s  %s  -> %r%s" % ("ok " if ok else "NG ", name, got, "" if ok else " (want %r)" % (want,)))
    if not ok: BAD.append(name)

# ---- (1) eta(d)^2 = d^T K^-1 d with a made-up K; delta_i with known shares
rng = np.random.default_rng(1); n = 12; A = rng.standard_normal((n, n)); K = A @ A.T + n*np.eye(n)
eta = lambda d: float(np.sqrt(d @ np.linalg.solve(K, d)))
u = rng.standard_normal(n); u *= S.OPENED[36]/eta(u)                       # the total: eta(u) = the opened value of grid 36
v = rng.standard_normal(n); v -= u*(v @ np.linalg.solve(K, u))/eta(u)**2; v *= eta(u)/eta(v)     # K^-1-orthogonal to u, same size
def rec(a, b, c, thin=None, total=None, **kw):
    parts = {"輪": a, "中": b, "切": c}; t = a + b + c if total is None else total
    r = S.measure(lambda d: d, K, t, parts, 0*u if thin is None else thin)
    r.update(npts_run=10, npts_s=160, gate_rel={"eta": 0., "qend": 0.}, wsum_phase=0., bad_w=0., wsum_group=0., copy_same=True, counts_uncut=True,
             cutset_same=True, neighbours_ok=True, ncell={"輪": 3, "中": 3, "切": 3}, totals_ok=True)
    r.update(kw); return r
row = lambda r, s=4, main=True: S.judge(r, 36, s, main)[0]
small = .1
x = rec(.9*u, .05*u, .05*u);                      say("error in the ring only (.9, .05, .05)", row(x), "1"); say("its shares", [round(x["s"][g], 6) for g in S.G3], [.9, .05, .05])
say("error in the cut cells only", row(rec(.05*u, .05*u, .9*u)), "2")
say("error in the middle only", row(rec(.05*u, .9*u, .05*u)), "3")
say("half and half", row(rec(.5*u, .02*u, .48*u)), "4")
say("two large parts cancel (ring share 1, others r = 3)", row(rec(u, 3*v, -3*v)), "4")
x = rec(.999*u, .0005*u + .15*v, .0005*u - .15*v); say("main share 1, the others at r = .15", row(x), "1")
x = rec(.999*u, .0005*u + .25*v, .0005*u - .25*v); say("main share 1, the others at r = .25", row(x), "4")
base = rec(.9*u, .05*u, .05*u)
def put(**kw): r = copy.deepcopy(base); r.update(kw); return r
say("lines included: s = .8, r = .2", row(put(s={"輪": .8, "中": .1, "切": .1}, r={"輪": .8, "中": .2, "切": .2})), "1")
say("just below s = .8", row(put(s={"輪": .7999999, "中": .1, "切": .1}, r={"輪": .8, "中": .2, "切": .2})), "4")
say("just above r = .2", row(put(s={"輪": .8, "中": .1, "切": .1}, r={"輪": .8, "中": .2000001, "切": .2})), "4")
say("three parts do not add to the total -> row 0", row(rec(.9*u, .05*u, .05*u, total=1.001*u)), "0b")
say("... at 5e-5 of eta: passes", row(rec(.9*u, .05*u, .05*u, total=1.00005*u)), "1")
say("a group with 0 cells", row(put(ncell={"輪": 3, "中": 0, "切": 3})), "0b")
say("a group whose delta_i is 0", row(rec(.95*u, 0*u, .05*u)), "0b")
say("all three delta_i are 0", row(rec(0*u, 0*u, 0*u, total=u)), "0a")
say("eta(delta) < 1e-13", row(rec(*(1e-3*k*u for k in (.9, .05, .05)))), "0a")
say("s points not more than the run's", row(put(npts_s=10)), "0a")
say("a value not finite", row(put(r_thin=float("nan"))), "0b")
say("gate match 2e-8", row(put(gate_rel={"eta": 2e-8, "qend": 0.})), "0b")
say("phase weights 2e-12", row(put(wsum_phase=2e-12)), "0b")
say("group weights 2e-12", row(put(wsum_group=2e-12)), "0b")
for k in ("copy_same", "counts_uncut", "cutset_same", "neighbours_ok", "totals_ok"): say(k + " false", row(put(**{k: False})), "0b")
w = rec(.9*u*1.01, .05*u*1.01, .05*u*1.01)
say("eta differs from the opened value, 4 parts", row(w, 4), "0b"); say("... 8 parts: line not applied", row(w, 8), "1"); say("... tool row: line not applied", row(w, 4, False), "1")
say("tool row leaves the gate match out", row(put(gate_rel={"eta": 5., "qend": 5.}), 4, False), "1")

# ---- (2) word and thin label
R = lambda a, b, c, d: {(36, 4): a, (36, 8): b, (48, 4): c, (48, 8): d}
say("all ring", S.word(R("1", "1", "1", "1")), "輪")
say("all cut", S.word(R("2", "2", "2", "2")), "切れたセル")
say("rules split", S.word(R("1", "4", "1", "1")), "読めない（則で割れた）")
say("grids split", S.word(R("1", "1", "2", "2")), "混ざり（格子で割れた）")
say("one grid missing", S.word(R("1", "1", None, "1")), "読めない")
say("one row 0b", S.word(R("1", "1", "0b", "1")), "読めない")
T = lambda vals: {k: dict(s_thin=t, s={"切": .9}) for k, t in zip(R(0, 0, 0, 0), vals)}
say("thin: half or more in all four", S.thin_label("切れたセル", T((.5, .45, .6, .9))), "薄い片の分け前が切の半分以上")
say("thin: less in all four", S.thin_label("切れたセル", T((0, .1, .2, .44))), "半分未満")
say("thin: split", S.thin_label("切れたセル", T((0, .5, .2, .2))), "割れた")
say("thin: only for the word cut", S.thin_label("輪", T((0, 0, 0, 0))), None)

# ---- (3) one cut cell at a corner of a periodic 6 x 6 grid
N = 6; cut = np.zeros(N*N, bool); cut[0] = True; ring = S.near(cut, N) & ~cut; mid = ~cut & ~ring
say("ring of one corner cell (periodic)", int(ring.sum()), 8); say("neighbours hold", S.neighbour_check({"輪": ring, "中": mid}, cut, N), True)
bad = dict(輪=ring.copy(), 中=mid.copy()); j = int(np.nonzero(ring)[0][-1]); bad["輪"][j] = False; bad["中"][j] = True
say("a ring cell put into the middle", S.neighbour_check(bad, cut, N), False)

# ---- (4) the gate of count, in a made-up environment
tmp = tempfile.mkdtemp(prefix="s952_")
try:
    for k in [k for k in os.environ if k.startswith("GIT_")]: del os.environ[k]
    os.environ.update(HOME=tmp, GIT_CONFIG_GLOBAL=os.devnull, GIT_CONFIG_NOSYSTEM="1", GIT_ALLOW_PROTOCOL="file", GIT_TERMINAL_PROMPT="0",
                      GIT_AUTHOR_NAME="t", GIT_AUTHOR_EMAIL="t", GIT_COMMITTER_NAME="t", GIT_COMMITTER_EMAIL="t")
    git = lambda d, *a: subprocess.run(["git", "-C", d, *a], check=True, capture_output=True).stdout.decode()
    remote, wr, rd, run = (os.path.join(tmp, x) for x in ("remote.git", "writer", "reader", "fake_run"))
    git(tmp, "init", "-q", "--bare", "-b", "main", remote); git(tmp, "clone", "-q", remote, wr); os.makedirs(wr + "/docs")
    def publish(*lines):
        open(wr + "/docs/now.md", "w").write("\n".join(["# いま", "", "## 未開封の値", *lines, "## 計算の枠", ""]))
        git(wr, "add", "-A"); git(wr, "commit", "-q", "--allow-empty", "-m", "now"); git(wr, "push", "-q", "origin", "HEAD:main")
    publish(); git(tmp, "clone", "-q", remote, rd)
    say("the fake remote is a folder on disk", git(rd, "remote", "get-url", "origin").strip() == remote, True)
    say("a network address is refused here", subprocess.run(["git", "ls-remote", "https://example.invalid/x"], capture_output=True).returncode != 0, True)
    os.mkdir(run); opened = []
    sys.addaudithook(lambda ev, args: opened.append(str(args[0])) if ev == "open" and str(args[0]).startswith(run) else None)
    events = []
    def loaded(N, rundir, work): events.append(("load", len(opened))); return None, None          # no scheme here: the order only
    def walked(q, N, main, emit, keep_test=False): events.append(("grid", len(opened)))
    S.load_quad, S.grid = loaded, walked
    def tried(sha=None):
        del opened[:]; del events[:]
        try: S.count(36, run, tmp + "/out", sha or S.own_sha(), repo=rd)
        except S.Stop as e: return "stop", str(e)
        except SystemExit as e: return "not open", str(e)
        except FileNotFoundError: return "passed the gate", ""
        return "ran", ""
    for name in ("s_000.npz", "st_001.npz", "s_001.npz", "gate.jsonl"): open(run + "/" + name, "w").write("x")
    del opened[:]
    for name, lines in (("no permit line", ()), ("line for another table version", ("許す：0000000 " + S.GROUP,)), ("line for another group", ("許す：%s 別の組" % S.TABLE,)),
                        ("line outside the section", ("## ほか", "許す：%s %s" % (S.TABLE, S.GROUP)))):
        publish(*lines); r = tried(); say("count with " + name + ": stops", r[0], "not open"); say("  files of the run opened", len(opened), 0); print("    " + r[1][:60])
    say("  no output made", os.path.exists(tmp + "/out"), False)
    publish("許す：%s %s" % (S.TABLE, S.GROUP))
    say("count with another script SHA: stops", tried("0"*64)[0], "stop"); say("  files of the run opened", len(opened), 0)
    for name in os.listdir(run): os.remove(run + "/" + name)
    say("count with the line, empty fake run: passes the gate and reaches the files", tried()[0], "passed the gate"); say("  it did try to open them", len(opened) > 0, True)
    say("  the loading came before the first file", events, [("load", 0)])
    os.remove(tmp + "/out/split_36.jsonl")
    def broken(N, rundir, work): raise RuntimeError("kernel or gate script fails")
    S.load_quad = broken
    try: tried(); r = "no error"
    except RuntimeError: r = "error"
    say("a failure while loading: stops", r, "error"); say("  files of the run opened", len(opened), 0); say("  the one run is not used up (no output)", os.path.exists(tmp + "/out/split_36.jsonl"), False)
    S.load_quad = loaded
    for name in ("s_000.npz", "st_001.npz", "s_001.npz", "gate.jsonl"): open(run + "/" + name, "w").write("x")
    say("all four files there: hashed after the loading, then the path", (tried()[0], events), ("ran", [("load", 0), ("grid", 4)]))
    for name in os.listdir(run): os.remove(run + "/" + name)
    say("second count of the same grid: stops", tried()[0], "stop"); say("  files of the run opened", len(opened), 0)

    # ---- read on made-up outputs: rows -> word end to end
    out = tmp + "/r"; os.mkdir(out)
    for N in (36, 48):
        with open(out + "/split_%d.jsonl" % N, "w") as f:
            for s in (4, 8):
                t = rec(.9*u, .05*u, .05*u); t.update(N=N, rule=s)
                if N == 48 and s == 4: t["eta"] = S.OPENED[48]
                S.writer(f)(t)
    import io, contextlib
    b = io.StringIO()
    with contextlib.redirect_stdout(b): S.read(out)
    say("read: word of four ring records", [l for l in b.getvalue().splitlines() if l.startswith("語：")], ["語：輪"])
    os.remove(out + "/split_48.jsonl"); b = io.StringIO()
    with contextlib.redirect_stdout(b): S.read(out)
    say("read: one grid missing", [l for l in b.getvalue().splitlines() if l.startswith("語：")], ["語：読めない"])
finally:
    shutil.rmtree(tmp)
print("SMALL", "ALL OK" if not BAD else "NG %r" % BAD)
