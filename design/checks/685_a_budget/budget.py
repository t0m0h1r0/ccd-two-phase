"""Daily core-hour ledger (limits decided by the user: 24 core-hours per UTC day, 24 GB at once; 96 core-hours from 2026-12-26 00:00 to 2026-12-29 15:00 UTC, all roles together, #145 8077068024, 8096897196, 8103170482: after that, or after "close", the tool is back at 24 by itself; 40 GB instead of 24 GB until the same 2026-12-29 15:00 UTC, #145 8096897196, 8107648647, back by itself too). CPU time is read from the kernel, so threads and gates count by themselves.
  budget.py meter              sample every 20 s: CPU of every python process working under BUDGET_ROOT (all roles; one place, or several with ":" between them) -> state.json; pauses, of those under BUDGET_PAUSE (the places whose jobs may be stopped, same form), those above 60 s of CPU (SIGSTOP; short tools go on) when the day reaches STOP
  budget.py ask NAME H GB      admission before a start or a resume: H = estimate of run + gate still to be used (core-hours), GB = peak memory; NAME must be the last part of an argument of the process (runs/NAME). Exit 0 and a reservation, or exit 1 = do not start
  budget.py run NAME H GB -- COMMAND ...   the one way to start: asks, and only after a "yes" starts COMMAND; releases the reservation at its end; exit code of COMMAND (1 and nothing started after a "NO")
  budget.py done NAME          release the reservation, print the day
  budget.py other NAME H       core-hours reported by another role today
  budget.py close              the three computations of the approval are finished: back to 24 now
  budget.py show"""
import sys, os, json, time, signal, fcntl, glob
places = lambda v: tuple(p.rstrip("/") + "/" for p in v.split(":") if p); ROOTS = places(os.environ["BUDGET_ROOT"]); ROOT = ":".join(ROOTS); HERE = os.environ.get("BUDGET_DIR", os.path.dirname(os.path.abspath(__file__))); BASE = float(os.environ.get("BUDGET_LIMIT", 24)); UP, T0, T1 = [float(v) for v in os.environ.get("BUDGET_RAISE", "96 1798243200 1798556400").split()]; PAUSE = places(os.environ.get("BUDGET_PAUSE", os.environ["BUDGET_ROOT"])); GB0 = 24.; GB1, G0, G1 = [float(v) for v in os.environ.get("BUDGET_GB_RAISE", "40 1798243200 1798556400").split()]; memory_limit = lambda: GB1 if G0 <= time.time() < G1 else GB0; DT = float(os.environ.get("BUDGET_DT", 20)); HZ = os.sysconf("SC_CLK_TCK"); MIN = float(os.environ.get("BUDGET_MIN", 60)); PG = os.sysconf("SC_PAGE_SIZE")
day = lambda: time.strftime("%Y-%m-%d", time.gmtime())
def limits(d):   # (limit of the day, line at which starts are refused and own jobs are paused)
    l = UP if T0 <= time.time() < T1 and not d.get("closed") else BASE; return l, l - min(.5, .5*l/24)
def procs():
    o = {}
    for d in glob.glob("/proc/[0-9]*"):
        try:
            p = int(d[6:]); cwd = os.readlink(d + "/cwd") + "/"; s = open(d + "/stat").read(); name = s[s.index("(") + 1:s.rindex(")")]; f = s[s.rindex(")") + 2:].split()
            if cwd.startswith(ROOTS) and name.startswith("python") and p != os.getpid() and b"budget.py" not in (cl := open(d + "/cmdline", "rb").read()): o[f"{p}:{f[19]}"] = ((int(f[11]) + int(f[12]))/HZ/3600, int(f[21])*PG/2**30, [os.path.basename(x) for x in cl.decode(errors="replace").split("\0")], cwd.startswith(PAUSE))
        except (OSError, ValueError): pass
    return o
class State:
    def __enter__(self):
        self.k = open(HERE + "/lock", "w"); fcntl.flock(self.k, fcntl.LOCK_EX); self.f = HERE + "/state.json"; self.d = json.load(open(self.f)) if os.path.exists(self.f) else None
        if self.d is None: self.d = dict(cpu={k: v[0] for k, v in procs().items()}, days={}, reserved={}, root=ROOT)   # already running at the first use: only what comes after counts
        if self.d.get("root") != ROOT: self.d["cpu"].update({k: v[0] for k, v in procs().items() if k not in self.d["cpu"]}); self.d["root"] = ROOT   # a wider root: what the newly seen processes used before is not today's
        self.sample(); self.lim, self.stop = limits(self.d); return self
    def sample(self):
        p = procs(); q = self.d["days"].setdefault(day(), dict(cpu=0., peak_GB=0., other={}, paused=None)); c = self.d["cpu"]
        for k, (h, _, args, _) in p.items():
            dh = max(0., h - c.get(k, 0.)); q["cpu"] += dh; c[k] = h
            for n, r in self.d["reserved"].items():
                if n in args: r["used"] += dh; break
        for k in [k for k in c if k not in p]: del c[k]
        q["GB"] = sum(v[1] for v in p.values()); q["peak_GB"] = max(q["peak_GB"], q["GB"]); q["seen"] = time.time(); self.q, self.p = q, p; q["total"] = q["cpu"] + sum(q["other"].values())
    def __exit__(self, *a):
        t = self.f + ".tmp"; json.dump(self.d, open(t, "w"), indent=1); os.replace(t, self.f); self.k.close()
left = lambda s: sum(max(0., r["h"] - r["used"]) for r in s.d["reserved"].values())   # what is still to come; only the CPU of processes with NAME as (the last part of) an argument uses up a reservation
def memory(s, new, g):   # processes without a reservation at their present size, each reservation at the larger of its GB and its present size
    res = {n: r["GB"] for n, r in s.d["reserved"].items()}; res[new] = g; use = dict.fromkeys(res, 0.); free = 0.
    for _, m, args, _ in s.p.values():
        n = next((n for n in res if n in args), None)
        if n is None: free += m
        else: use[n] += m
    return free + sum(max(res[n], use[n]) for n in res)
def main(a):
    if a[0] == "run":
        if len(a) < 6 or a[4] != "--": print("usage: run NAME H GB -- COMMAND ..."); return 2
        if main(["ask", *a[1:4]]): print(f"{a[1]}: not started"); return 1
        import subprocess
        try: return subprocess.call(a[5:])
        finally: main(["done", a[1]])
    if a[0] == "meter":
        while True:
            with State() as s:
                s.q["meter"] = time.time()
                if s.q["total"] >= s.stop:
                    for k in [k for k, v in s.p.items() if v[3] and v[0]*3600 > MIN]: os.kill(int(k.split(":")[0]), signal.SIGSTOP)
                    s.q["paused"] = s.q["paused"] or time.strftime("%H:%M", time.gmtime())
            time.sleep(DT)
    with State() as s:
        r = s.d["reserved"]
        if a[0] == "ask":
            n, h, g = a[1], float(a[2]), float(a[3]); m = s.q.get("meter", 0); tot = s.q["total"] + left(s) + h; mem = memory(s, n, g)
            why = "the meter is not running" if time.time() - m > 3*DT + 5 else "paused today" if s.q["paused"] else "name already reserved" if n in r else f"day would reach {tot:.3g} > {s.stop:g} core-hours" if tot > s.stop else f"memory would reach {mem:.3g} > {memory_limit():g} GB" if mem > memory_limit() else None
            print(f"{n}: " + (f"NO ({why})" if why else f"yes, day at most {tot:.3g} of {s.stop:g}, memory at most {mem:.3g} GB")); 
            if why: return 1
            r[n] = dict(h=h, GB=g, used=0., day=day())
        elif a[0] == "done": r.pop(a[1], None)
        elif a[0] == "close": s.d["closed"] = time.strftime("%Y-%m-%dT%H:%M", time.gmtime()); s.lim, s.stop = limits(s.d)
        elif a[0] == "other": s.q["other"][a[1]] = s.q["other"].get(a[1], 0.) + float(a[2])
        if a[0] != "ask": print(json.dumps(dict(day=day(), limit=s.lim, line=s.stop, limit_GB=memory_limit(), used=round(s.q["total"], 3), cpu=round(s.q["cpu"], 3), other=s.q["other"], GB=round(s.q["GB"], 2), peak_GB=round(s.q["peak_GB"], 2), paused=s.q["paused"], reserved={k: [v["h"], round(v["used"], 3), v["GB"]] for k, v in r.items()})))
    return 0
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
