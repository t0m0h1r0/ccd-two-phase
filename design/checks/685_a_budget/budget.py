"""Daily core-hour ledger (limits decided by the user: 24 core-hours per UTC day, 24 GB at once). CPU time is read from the kernel, so threads and gates count by themselves.
  budget.py meter              sample every 20 s: CPU of every python process working under ROOT -> state.json; pauses those above 60 s of CPU (SIGSTOP; short tools go on) when the day reaches STOP
  budget.py ask NAME H GB      admission before a start or a resume: H = estimate of run + gate still to be used (core-hours). Exit 0 and a reservation, or exit 1 = do not start
  budget.py done NAME          release the reservation, print the day
  budget.py other NAME H       core-hours reported by another role today
  budget.py show"""
import sys, os, json, time, signal, fcntl, glob
ROOT = os.environ["BUDGET_ROOT"] + "/"; HERE = os.environ.get("BUDGET_DIR", os.path.dirname(os.path.abspath(__file__))); LIMIT = float(os.environ.get("BUDGET_LIMIT", 24)); STOP = LIMIT - .5*LIMIT/24; GB = 24.; DT = float(os.environ.get("BUDGET_DT", 20)); HZ = os.sysconf("SC_CLK_TCK"); MIN = float(os.environ.get("BUDGET_MIN", 60)); PG = os.sysconf("SC_PAGE_SIZE")
day = lambda: time.strftime("%Y-%m-%d", time.gmtime())
def procs():
    o = {}
    for d in glob.glob("/proc/[0-9]*"):
        try:
            p = int(d[6:]); cwd = os.readlink(d + "/cwd") + "/"; s = open(d + "/stat").read(); name = s[s.index("(") + 1:s.rindex(")")]; f = s[s.rindex(")") + 2:].split()
            if cwd.startswith(ROOT) and name.startswith("python") and p != os.getpid() and b"budget.py" not in open(d + "/cmdline", "rb").read(): o[f"{p}:{f[19]}"] = ((int(f[11]) + int(f[12]))/HZ/3600, int(f[21])*PG/2**30)
        except (OSError, ValueError): pass
    return o
class State:
    def __enter__(self):
        self.k = open(HERE + "/lock", "w"); fcntl.flock(self.k, fcntl.LOCK_EX); self.f = HERE + "/state.json"; self.d = json.load(open(self.f)) if os.path.exists(self.f) else None
        if self.d is None: self.d = dict(cpu={k: v[0] for k, v in procs().items()}, days={}, reserved={})   # already running at the first use: only what comes after counts
        self.sample(); return self
    def sample(self):
        p = procs(); q = self.d["days"].setdefault(day(), dict(cpu=0., peak_GB=0., other={}, paused=None)); c = self.d["cpu"]
        for k, (h, _) in p.items(): q["cpu"] += max(0., h - c.get(k, 0.)); c[k] = h
        for k in [k for k in c if k not in p]: del c[k]
        q["GB"] = sum(v[1] for v in p.values()); q["peak_GB"] = max(q["peak_GB"], q["GB"]); q["seen"] = time.time(); self.q, self.p = q, p; q["total"] = q["cpu"] + sum(q["other"].values())
    def __exit__(self, *a):
        t = self.f + ".tmp"; json.dump(self.d, open(t, "w"), indent=1); os.replace(t, self.f); self.k.close()
def left(s): return sum(max(0., r["h"] - (s.d["days"][day()]["cpu"] - r["at"] if r["day"] == day() and len(s.d["reserved"]) == 1 else 0.)) for r in s.d["reserved"].values())   # with several reservations the use cannot be split between them: count them in full (safe side)
def main(a):
    if a[0] == "meter":
        while True:
            with State() as s:
                s.q["meter"] = time.time()
                if s.q["total"] >= STOP:
                    for k in [k for k, v in s.p.items() if v[0]*3600 > MIN]: os.kill(int(k.split(":")[0]), signal.SIGSTOP)
                    s.q["paused"] = s.q["paused"] or time.strftime("%H:%M", time.gmtime())
            time.sleep(DT)
    with State() as s:
        r = s.d["reserved"]
        if a[0] == "ask":
            n, h, g = a[1], float(a[2]), float(a[3]); m = s.q.get("meter", 0); tot = s.q["total"] + left(s) + h
            why = "the meter is not running" if time.time() - m > 3*DT + 5 else "paused today" if s.q["paused"] else "name already reserved" if n in r else f"day would reach {tot:.3g} > {LIMIT:g} core-hours" if tot > LIMIT else f"memory would reach {s.q['GB'] + g:.1f} > {GB:g} GB" if s.q["GB"] + g > GB else None
            print(f"{n}: " + (f"NO ({why})" if why else f"yes, day at most {tot:.3g} of {LIMIT:g}")); 
            if why: return 1
            r[n] = dict(h=h, day=day(), at=s.q["cpu"])
        elif a[0] == "done": r.pop(a[1], None)
        elif a[0] == "other": s.q["other"][a[1]] = s.q["other"].get(a[1], 0.) + float(a[2])
        if a[0] != "ask": print(json.dumps(dict(day=day(), used=round(s.q["total"], 3), cpu=round(s.q["cpu"], 3), other=s.q["other"], GB=round(s.q["GB"], 2), peak_GB=round(s.q["peak_GB"], 2), paused=s.q["paused"], reserved={k: v["h"] for k, v in r.items()})))
    return 0
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
