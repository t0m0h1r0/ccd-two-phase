"""tool rows of the count without a reservation (#903). python loose_rows.py : rows 1-14 on a made-up /proc (no real process is looked at, no signal is sent), rows 15-17 on three real processes started here (one bash named "lean" without a reservation, one under "run", one python), in a new directory."""
import json, os, shutil, signal, subprocess as sp, sys, tempfile, time
H = os.path.dirname(os.path.abspath(__file__)); T = tempfile.mkdtemp(); W = T + "/w"; F = T + "/proc"; bad = 0; HZ = os.sysconf("SC_CLK_TCK")
E = dict(os.environ, BUDGET_ROOT=W, BUDGET_PAUSE=W + "/a", BUDGET_DIR=T + "/s", BUDGET_PROC=F, BUDGET_LIMIT="24", BUDGET_RAISE="0 0 0", BUDGET_GB_RAISE="0 0 0", BUDGET_DT="1"); E.pop("BUDGET_LOOSE", None)
for d in (W + "/a", W + "/l", W + "/l/deep", T + "/out", T + "/s", F): os.makedirs(d)
def row(n, what, ok):
    global bad; bad += not ok; print(f"row{n} {what}: {'ok' if ok else 'BAD'}", flush=True)
def put(p, name, args, cpu, cwd=W + "/l", up=1, state="S", start=5):   # one line of the made-up /proc: cpu in seconds
    d = f"{F}/{p}"; os.makedirs(d, exist_ok=True); f = ["0"]*50; f[0], f[1], f[11], f[19], f[21] = state, str(up), str(int(cpu*HZ)), str(start), "1000"
    if os.path.lexists(d + "/cwd"): os.remove(d + "/cwd")
    os.symlink(cwd, d + "/cwd"); open(d + "/stat", "w").write(f"{p} ({name}) " + " ".join(f)); open(d + "/cmdline", "wb").write("\0".join(args).encode() + b"\0")
def B(*a, **e): return sp.run([sys.executable, "-I", H + "/budget.py", *map(str, a)], capture_output=True, text=True, env={**E, **e})
show = lambda: json.loads(B("show").stdout); loose = lambda: json.loads(B("loose").stdout); near = lambda a, b: abs(a - b) < 2e-3; heavy = lambda: {h["pid"]: h for h in loose()["heavy"]}
def meter(**e): m = sp.Popen([sys.executable, "-I", H + "/budget.py", "meter"], env={**E, **e}, stderr=open(T + "/err", "a")); time.sleep(2.5); return m
try:
    put(900001, "lean", ["/x/bin/lean", "A.lean"], 3600); row(1, "lean that ran before the first look: its past is not counted", show()["used"] == 0)
    put(900001, "lean", ["/x/bin/lean", "A.lean"], 3636); put(900002, "lake", ["lake", "build"], 36); put(900003, "bash", ["bash"], 360); put(900004, "lean", ["lean"], 360, T + "/out")
    row(2, "lean and lake counted (.02 h), bash and a lean outside the root not", near(show()["used"], .02))
    h = heavy(); row(3, "listed as heavy: the lean (above 60 s), not the lake (36 s)", list(h) == [900001] and h[900001]["running"]); row(4, "CPU by place, short ones too", near(loose()["places"].get("l", 0), .02))
    m = meter(); B("ask", "job1", 1, 1); put(900010, "bash", ["bash", "budget.py", "run", "job1", "1", "1", "--", "check.py"], 0); put(900011, "python3", ["python3", "check.py"], 0, up=900010); put(900012, "lean", ["lean", "B.lean"], 0, up=900011); show(); put(900012, "lean", ["lean", "B.lean"], 360, up=900011)
    r = show()["reserved"]["job1"][1]; row(5, "lean two levels under the run of a reservation: uses the reservation (.1 h), is not loose", near(r, .1) and 900012 not in heavy())
    B("ask", "job2", 1, 1); put(900013, "python", ["python", "t.py", "runs/job2"], 180, up=900010); q = show()["reserved"]; row(6, "own argument goes before the one above", near(q["job2"][1], .05) and near(q["job1"][1], .1))
    put(900020, "python", ["python", "job2x.py"], 100); row(7, "a name that is only a part of a word does not count as a reservation", 900020 in heavy())
    n = B("take", "job2", 900020); put(900020, "python", ["python", "job2x.py"], 136); h = heavy(); row(8, "take: from now on inside the reservation", n.returncode == 0 and near(show()["reserved"]["job2"][1], .06) and not h[900020]["running"])
    row(9, "take without such a reservation, or of a PID not counted: refused", B("take", "nojob", 900001).returncode == 1 and B("take", "job2", 900003).returncode == 1)
    row(10, "record only: nothing is marked as paused", all(x["paused"] is None for x in heavy().values()) and loose()["mode"] == "record"); m.kill(); m.wait()
    m = meter(BUDGET_LOOSE="stop"); h = heavy(); row(11, "stop (no signal on a made-up /proc): the loose heavy one marked, those with a reservation not", h[900001]["paused"] is not None and h[900020]["paused"] is None and 900012 not in h)
    row(12, "stop: the short lake, bash and the lean outside the root not marked", not {900002, 900003, 900004} & set(h)); m.kill(); m.wait()
    shutil.rmtree(F + "/900001"); put(900001, "lean", ["lean", "C.lean"], 7, start=99); u = show()["used"]; row(13, "same PID, another process: its own CPU only, not heavy", near(u, .02 + .1 + .05 + .0378 + .0019) and sum(x["pid"] == 900001 and x["running"] for x in loose()["heavy"]) == 0)
    d = json.load(open(T + "/s/state.json")); d.pop("kinds"); [v.pop("loose") for v in d["days"].values()]; d["cpu"] = {k: v for k, v in d["cpu"].items() if not k.startswith("900002")}; json.dump(d, open(T + "/s/state.json", "w")); row(14, "a state file of the version before: a lean or lake that runs already adds nothing", near(show()["used"], u))
    E.update(BUDGET_PROC="/proc", BUDGET_DIR=T + "/s2", BUDGET_MIN="3", BUDGET_LOOSE="stop"); os.makedirs(T + "/s2"); shutil.copy(shutil.which("bash"), W + "/lean"); m = meter(); L = "for i in {1..100000000}; do :; done"
    a = sp.Popen([W + "/lean", "-c", L], cwd=W + "/l"); b = sp.Popen([sys.executable, "-I", H + "/budget.py", "run", "good", "1", "1", "--", W + "/lean", "-c", L], cwd=W + "/l", env=E, stdout=sp.DEVNULL, start_new_session=True); time.sleep(9)
    st = lambda p: open(f"/proc/{p}/stat").read().rsplit(")", 1)[1].split()[0]; kid = int(open(f"/proc/{b.pid}/task/{b.pid}/children").read().split()[0])
    row(15, "real: the loose lean is stopped, the lean under run goes on", st(a.pid) == "T" and st(kid) in "RS")
    B("ask", "late", 1, 1); B("take", "late", a.pid); os.kill(a.pid, signal.SIGCONT); time.sleep(4); row(16, "real: ask, take, SIGCONT: it goes on and is not stopped again", st(a.pid) in "RS")
    B("done", "late"); time.sleep(3); row(17, "real: the reservation given back while it runs: stopped again", st(a.pid) == "T")
    for p in (a.pid, kid): os.kill(p, signal.SIGKILL)
    a.wait(); b.wait(); m.kill(); m.wait(); e = open(T + "/err").read(); row(18, "the meter wrote no error", not e); print(e[-600:])
finally: shutil.rmtree(T)
print(f"18 rows, {bad} bad"); sys.exit(bool(bad))
