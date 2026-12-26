"""after the resume of 12-26: P4_48 -> P1_48 (circle, density ratio 1) -> r1000_60 (B 8077075628). Every start goes through the ledger. Values are never read: only step counts, exit codes and CPU time.
r1000_60: first step with 4, 2 and 1 threads compared (lines: stop lines of the run); 1 thread if inside and step 2 at most 1.3 times the seconds of 2 threads, else 2 (B 8077254769); the estimate EST (run 19 + gate 24) is fixed here; at 1.5 EST projected it is paused and the queue ends."""
import os, sys, json, time, signal, subprocess as sp
A = os.environ.get("QROOT", "@A@"); B = [os.environ.get("QLEDGER", A + "/budget/ledger.sh")]; DT = float(os.environ.get("QDT", 60)); EST, GATE = 43., 24.; M = int(os.environ.get("QM", 150)); CUT = float(os.environ.get("QCUT", 1.5*EST))
say = lambda *a: print(time.strftime("%m-%d %H:%M", time.gmtime()), *a, flush=True)
led = lambda *a: sp.run(B + [str(x) for x in a], capture_output=True, text=True)
show = lambda: json.loads(led("show").stdout)
MAX = lambda: int(open(A + "/budget/maxjobs").read())   # heavy jobs of mine at once (contention: G 8077244762); read anew at every look
def heavy():   # every running python job of mine counts from its first second, runs and gates alike (before: only after 60 s of CPU, so a gate that had just followed its run was missed and a fourth job started, 2026-12-26 16:00 UTC). Only the waiting scripts and the ledger itself are left out.
    n = 0
    for p in os.listdir("/proc"):
        try:
            if p.isdigit() and os.readlink(f"/proc/{p}/cwd").startswith(A + "/"):
                s = open(f"/proc/{p}/stat").read(); c = open(f"/proc/{p}/cmdline").read(); f = s[s.rindex(")") + 2:].split(); n += s[s.index("(") + 1:].startswith("python") and f[0] not in "TZ" and "budget/budget.py" not in c and "budget.py-queue" not in c and int(p) != os.getpid()
        except (OSError, ValueError): pass
    return n
def alive(n):
    for p in os.listdir("/proc"):
        try:
            if p.isdigit() and os.readlink(f"/proc/{p}/cwd").startswith(A + "/") and n in [os.path.basename(x) for x in open(f"/proc/{p}/cmdline").read().split("\0")] and open(f"/proc/{p}/stat").read().rsplit(")", 1)[1].split()[0] != "Z": return True
        except OSError: pass
    return False
MINE, gone = [], {}
def sweep():   # a reserved job of mine without any process at 3 looks is over: note its CPU time, release it
    r = show()["reserved"]
    for n in [n for n in r if n in MINE]:
        gone[n] = 0 if alive(n) else gone.get(n, 0) + 1
        if gone[n] >= 3: say(n, "over, core-hours counted", r[n][1], "of reserved", r[n][0]); led("done", n)
def ask(n, h, g, need=1):   # need = places this start takes
    last = None
    while True:
        sweep()
        if heavy() + need <= max(MAX(), need):
            r = led("ask", n, h, g)
            if r.returncode == 0: say(r.stdout.strip()); return
            if r.stdout != last: last = r.stdout; say(last.strip())
        time.sleep(DT)
def start(c, out, **e): return sp.Popen(c, stdout=open(out, "w"), stderr=sp.STDOUT, stdin=sp.DEVNULL, start_new_session=True, env={**os.environ, **e})
steps = lambda d: sum('"rec"' in l for l in open(d + "/log")) - 1 if os.path.exists(d + "/log") else 0
used = lambda n: show()["reserved"][n][1]
secs = lambda d: [json.loads(l)["rec"].get("secs") for l in open(d + "/log") if '"rec"' in l]
def first(C, d, th, e):   # two steps with th threads, then stopped: the state after step 1 for the comparison, the seconds of step 2; returns (seconds, core-hours) or None
    p = start([C + "/run_s.sh", "60", str(th), "ts.py", d], d + ".out", **e)
    while steps(d) < 2 and p.poll() is None: time.sleep(min(5, DT))
    if p.poll() is not None: say(th, "threads: ended by itself, exit", p.returncode); return None
    f = open(f"/proc/{p.pid}/stat").read().rsplit(")", 1)[1].split(); p.kill(); p.wait(); x = secs(d); return x[2] - x[1], (int(f[11]) + int(f[12]))/100/3600
def big():
    C = A + "/cstop"; e = dict(DR="1000", SHIFT="0"); d = C + "/runs/r1000_60"; dt = {n: f"{d}_t{n}" for n in (4, 2, 1)}; assert not any(map(os.path.exists, [d, *dt.values()]))
    ask("r1000_60", EST, 7.5, 2); say("estimate", EST, "stop at", CUT); t = {n: first(C, dt[n], n, e) for n in (4, 2, 1)}
    if None in t.values(): return
    ok = {}; t4 = sum(v[1] for v in t.values())      # core-hours of the comparison, counted with the run
    for n in (2, 1): r = sp.run([C + "/run_s.sh", "60", "1", A + "/budget/thr.py", dt[4], dt[n]], capture_output=True, text=True, env={**os.environ, **e}); ok[n] = r.returncode == 0; say(f"first step, 4 against {n} threads:", r.stdout.strip() or r.stderr[-300:])
    say("seconds of step 2 with 4 / 2 / 1 threads:", *[round(t[n][0]) for n in (4, 2, 1)])
    th = 1 if ok[1] and t[1][0] <= 1.3*t[2][0] else 2
    if not ok[th]: say("NOT STARTED r1000_60: outside the stop lines with", th, "threads"); return
    say("r1000_60 starts with", th, "threads"); p = start([C + "/run_s.sh", "60", str(th), "ts.py", d], d + ".out", **e); five = 0
    while p.poll() is None:
        time.sleep(DT); sweep(); k = steps(d); u = used("r1000_60"); proj = t4 + u + (M - k)*u/k + GATE if k else 0
        if k >= 5 and not five: five = 1; say("after", k, "steps:", round(u/k, 4), "core-hours a step, whole", round(proj, 1), "(gate as estimated)", "MORE THAN THE ESTIMATE: tell B" if proj > EST else "")
        if k >= 5 and proj > CUT: os.kill(p.pid, signal.SIGSTOP); say("PAUSED r1000_60 at step", k, "used", u, "projected", round(proj, 1)); return
    say("r1000_60 run exit", p.returncode, "steps", steps(d), "used", used("r1000_60"))
    if p.returncode or steps(d) != M: return
    u0 = used("r1000_60") + t4; led("done", "r1000_60"); g = min(MAX(), 4); ask("r1000_60", GATE + 2, 5*g, g); w = -(-M//g); e4 = [range(a, min(a + w - 1, M) + 1) for a in range(1, M + 1, w)]
    P = [start([C + "/run_s.sh", "60", "1", "ts_gate.py", d, *map(str, r)], f"{d}.gate{r[0]}.out", **e) for r in e4]; f = [f"{d}/gate_{'_'.join(map(str, r))}.jsonl" for r in e4]; lines = lambda: sum(sum(1 for _ in open(x)) for x in f if os.path.exists(x))
    while any(p.poll() is None for p in P):
        time.sleep(DT); sweep(); u, n = used("r1000_60"), lines(); pr = u0 + (u*M/n if n >= 12 else max(u, GATE))
        if pr > CUT: [os.kill(p.pid, signal.SIGSTOP) for p in P if p.poll() is None]; say("PAUSED gates of r1000_60, lines", n, "projected", round(pr, 1)); return
    L = sorted((l for x in f for l in open(x)), key=lambda l: json.loads(l)["k"]); open(d + "/gate.jsonl", "w").writelines(L); say("r1000_60 gate exits", [p.returncode for p in P], "lines", len(L), "core-hours run", u0, "gate", used("r1000_60")); led("done", "r1000_60")
if __name__ == "__main__":
    MINE[:] = ["A-rows", "pa_tests", "k48_12", "k48_24", "k48_48", "h24_48", "P1_36", "P3_48", "P4_48", "P1_48"]
    while time.time() < float(os.environ.get("QT0", 1798243260)): time.sleep(min(30, DT))      # 2026-12-26 00:01 UTC
    for n, pid, d, h, g in json.loads(os.environ.get("QPAUSED") or json.dumps([["k48_12", 740967, "cstop", .8, 3.2], ["k48_24", 734883, "cstop", 2., 4.2], ["k48_48", 735129, "cstop", 4.5, 4.2], ["h24_48", 737128, "cstop", 1., 1.2], ["P1_36", 734989, "lad", .6, 1.5], ["P3_48", 739379, "lad", 8.5, 3.5]])):      # the paused jobs, B's order; the job is checked at the moment of the resume
        if n == "P1_36": ask("A-rows", 1.2, 3); start([A + "/budget/rows_all.sh", "A-rows"], A + "/budget/rows_all.txt"); say("started A-rows"); time.sleep(2*DT)      # tool rows of the next problems, after the four jobs of the time orders have started (B 8077859699: behind the runs)
        ask(n, h, g); f = open(f"/proc/{pid}/cmdline").read().split("\0"); assert os.readlink(f"/proc/{pid}/cwd") == f"{A}/{d}" and n in [os.path.basename(x) for x in f], n
        os.kill(pid, signal.SIGCONT); say("resumed", n); time.sleep(2*DT)
    L = A + "/lad"; v = ".5303300858899106"
    for n, a in (("P4_48", [".1", "0", "0"]), ("P1_48", ["1", v, v])): ask(n, 9, 3.5); start([L + "/go.sh", n, "48", *a], L + f"/{n}.txt"); say("started", n); time.sleep(2*DT)
    big()
    while [n for n in show()["reserved"] if n in MINE]: sweep(); time.sleep(DT)
    if os.path.exists(A + "/cstop/runs/r1000_60/gate.jsonl"): ask("pa_tests", .4, 2.5); start([A + "/budget/pa_tests.sh", "pa_tests"], A + "/budget/pa_tests.txt"); say("started pa_tests"); time.sleep(2*DT)      # tool rows of the pillar A branch: no step with the correction on
    while [n for n in show()["reserved"] if n in MINE]: sweep(); time.sleep(DT)
    say("QUEUE ENDED", json.dumps(show()))
