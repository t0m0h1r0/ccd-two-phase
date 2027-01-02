"""Daily core-hour ledger (limits decided by the user: 24 core-hours per UTC day, 24 GB at once; 192 core-hours from 2026-12-26 00:00 to 2027-01-06 15:00 UTC (= 2027-01-07 00:00 JST), all roles together (96 until the decision 8178195606 of 2026-12-29), #145 8077068024, 8096897196, 8103170482, extended by the decisions 8135443946 and 8268742271, raised by 8178195606: after that, or after "close", the tool is back at 24 by itself; 40 GB instead of 24 GB until the same 2027-01-06 15:00 UTC, #145 8096897196, 8107648647, back by itself too). CPU time is read from the kernel, so threads and gates count by themselves.
  budget.py meter              sample every 20 s: CPU of every python process working under BUDGET_ROOT (all roles; one place, or several with ":" between them) -> state.json; pauses, of those under BUDGET_PAUSE (the places whose jobs may be stopped, same form), those above 60 s of CPU (SIGSTOP; short tools go on) when the day reaches STOP; on a later day it continues (SIGCONT), one a round, the processes it stopped itself for that line, and no others; in doubt they stay stopped ("show" says why)
  budget.py hold PID           leave a process that the meter stopped where it is: it is not continued on a later day (#1055)
  budget.py ask NAME H GB      admission before a start or a resume: H = estimate of run + gate still to be used (core-hours), GB = peak memory; NAME must be the last part of an argument of the process (runs/NAME). Exit 0 and a reservation, or exit 1 = do not start
  budget.py run NAME H GB -- COMMAND ...   the one way to start: asks, and only after a "yes" starts COMMAND; releases the reservation at its end; exit code of COMMAND (1 and nothing started after a "NO")
  budget.py done NAME          release the reservation, print the day
  budget.py other NAME H       core-hours reported by another role today
  budget.py close              the three computations of the approval are finished: back to 24 now
  budget.py show
  budget.py take NAME PID      a job that runs already belongs to the reservation NAME from now on (its name was forgotten in its arguments)
  budget.py loose              today's CPU without a reservation (#903), by place, and the processes above 60 s of it
Counted are python, lean and lake. A process belongs to a reservation by its own arguments, by those of the nearest process above it that names one (so the lean processes under "budget.py run NAME" do), or by take. CPU without a reservation is written down (day -> loose); BUDGET_LOOSE=stop also pauses (SIGSTOP, never ends) such a process above 60 s of CPU, under BUDGET_ROOT only. Default: record."""
import sys, os, json, time, signal, fcntl, glob
places = lambda v: tuple(p.rstrip("/") + "/" for p in v.split(":") if p); ROOTS = places(os.environ["BUDGET_ROOT"]); ROOT = ":".join(ROOTS); HERE = os.environ.get("BUDGET_DIR", os.path.dirname(os.path.abspath(__file__))); BASE = float(os.environ.get("BUDGET_LIMIT", 24)); UP, T0, T1 = [float(v) for v in os.environ.get("BUDGET_RAISE", "192 1798243200 1799247600").split()]; PAUSE = places(os.environ.get("BUDGET_PAUSE", os.environ["BUDGET_ROOT"])); GB0 = 24.; GB1, G0, G1 = [float(v) for v in os.environ.get("BUDGET_GB_RAISE", "40 1798243200 1799247600").split()]; memory_limit = lambda: GB1 if G0 <= time.time() < G1 else GB0; PROC = os.environ.get("BUDGET_PROC", "/proc"); KINDS = ("python", "lean", "lake"); LOOSE = os.environ.get("BUDGET_LOOSE", "record"); DT = float(os.environ.get("BUDGET_DT", 20)); HZ = os.sysconf("SC_CLK_TCK"); MIN = float(os.environ.get("BUDGET_MIN", 60)); PG = os.sysconf("SC_PAGE_SIZE")
day = lambda: time.strftime("%Y-%m-%d", time.gmtime())
def limits(d):   # (limit of the day, line at which starts are refused and own jobs are paused)
    l = UP if T0 <= time.time() < T1 and not d.get("closed") else BASE; return l, l - min(.5, .5*l/24)
def words(p):
    try: return open(f"{PROC}/{p}/cmdline", "rb").read().decode(errors="replace").split("\0")
    except OSError: return []
def fields(p):   # (name, the fields after the name)
    s = open(f"{PROC}/{p}/stat").read(); return s[s.index("(") + 1:s.rindex(")")], s[s.rindex(")") + 2:].split()
def above(p):   # last parts of the arguments of the processes above, nearest first
    o = []
    for _ in range(40):
        try: p = int(fields(p)[1][1])
        except (OSError, ValueError, IndexError): break
        if p <= 1: break
        o += [os.path.basename(x) for x in words(p)]
    return o
def procs():   # key -> (CPU hours, GB, words that may name a reservation, may be paused at the line of the day, folder below the root, command)
    o = {}
    for d in glob.glob(PROC + "/[0-9]*"):
        try:
            p = int(os.path.basename(d)); cwd = os.readlink(d + "/cwd") + "/"; root = next((r for r in ROOTS if cwd.startswith(r)), None)
            if root is None or p == os.getpid(): continue
            name, f = fields(p); cl = words(p)
            if name.startswith(KINDS) and "budget.py" not in " ".join(cl): own = [os.path.basename(x) for x in cl]; o[f"{p}:{f[19]}"] = ((int(f[11]) + int(f[12]))/HZ/3600, int(f[21])*PG/2**30, own + above(p), cwd.startswith(PAUSE), cwd[len(root):].split("/")[0] or ".", " ".join(x for x in own if x)[:120])
        except (OSError, ValueError, IndexError): pass
    return o
def owner(res, k, args):   # the reservation of a process: taken by hand, else the first of its words that is a name
    return next((n for n, r in res.items() if k in r.get("keys", ())), None) or next((a for a in args if a in res), None)
def pause(k):   # True if the process ran and is stopped now; with a made-up PROC (tool rows) no signal is ever sent
    p = k.split(":")[0]
    try:
        if fields(p)[1][0] in "TZ" or fields(p)[1][19] != k.split(":")[1]: return False
        if PROC == "/proc": os.kill(int(p), signal.SIGSTOP)
        return True
    except (OSError, ValueError): return False
AVAIL = 16.   # GB of MemAvailable below which nothing stopped is continued
def mark(p):   # (every thread is stopped, [CPU ticks, voluntary switches, parent]): the same while nobody continued it
    n = cpu = sw = 0; every = True
    for d in glob.glob(f"{PROC}/{p}/task/[0-9]*"):
        x = open(d + "/stat").read(); f = x[x.rindex(")") + 2:].split(); every &= f[0] == "T"; cpu += int(f[11]) + int(f[12]); n += 1
        sw += int(next(l for l in open(d + "/status") if l.startswith("voluntary_ctxt_switches")).split()[1])
    return every and n > 0, [cpu, sw, int(fields(p)[1][1])]
def settled(p):   # the mark right after our SIGSTOP, None if it did not show as stopped yet
    for _ in range(50):
        try: every, m = mark(p)
        except (OSError, ValueError, IndexError, StopIteration): return None
        if every: return m
        time.sleep(.01)
def available(): return int(next(l for l in open(PROC + "/meminfo") if l.startswith("MemAvailable:")).split()[1])/2**20
def halted(p):   # a file "halt" in the folder of the process or above it, up to the root; unknown folder = halted
    d = os.readlink(f"{PROC}/{p}/cwd"); root = next((r.rstrip("/") for r in ROOTS if (d + "/").startswith(r)), None)
    while root is not None:
        if os.path.lexists(os.path.join(d, "halt")): return True
        if d == root: return False
        d = os.path.dirname(d)
    return True
def memory_with(s, k):   # what memory() would say with this one continued and the other held ones still left out
    others = set(s.d["held"]) - {k}; res = s.d["reserved"]; who = {x: owner(res, x, v[2]) for x, v in s.p.items()}
    gone = {n for n in {who.get(x) for x in others} if n and all(x in others for x in who if who[x] == n)}
    v = State(); v.p = {x: e for x, e in s.p.items() if x not in others}; v.d = dict(reserved={n: r for n, r in res.items() if n not in gone})
    return memory(v, "", 0.)
def why_not(s, k, e, m):   # None = may be continued now. In doubt: stays stopped
    if e["mark"] is None: return "the meter did not see it stopped at once"
    if m[:2] != e["mark"][:2]: return "someone continued it and stopped it again"
    if m[2] != e["mark"][2]: return "its parent is gone"
    if k not in s.d["reserved"].get(e["name"], {}).get("stopped", []): return "its reservation is gone"
    if halted(k.split(":")[0]): return "stop flag (halt)"
    if s.q["total"] >= s.stop: return "the day is at its line"
    if memory_with(s, k) > memory_limit() or available() < AVAIL: return "memory"
def resume(s):   # continue what this meter stopped at the line of an earlier day (#1055), one a round. held: key -> day, name, mark, why
    held = s.d.setdefault("held", {}); sent = False
    for k, e in list(held.items()):
        p = k.split(":")[0]
        try:
            f = fields(p)[1]
            if f[19] != k.split(":")[1] or f[0] in "ZRS": del held[k]; continue   # gone, or someone else continued it: a later stop is theirs
            if f[0] != "T": continue
            every, m = mark(p)
            if not every or e["day"] == day(): continue
            why = why_not(s, k, e, m)
            if why:
                if e.get("why") != why: print(f"{day()}: PID {p} stays stopped: {why}", flush=True)
                e["why"] = why
            elif not sent:
                if PROC == "/proc": os.kill(int(p), signal.SIGCONT)
                del held[k]; sent = True
        except (ProcessLookupError, FileNotFoundError): held.pop(k, None)
        except (OSError, ValueError, IndexError, KeyError, TypeError, StopIteration): pass
def tick():   # one round of the meter
    with State() as s:
        s.q["meter"] = time.time()
        resume(s)
        if LOOSE == "stop":
            for k, e in s.q["loose"]["heavy"].items():
                if e.get("now") and pause(k): e["paused"] = time.strftime("%H:%M", time.gmtime())
        if s.q["total"] >= s.stop:
            for k, v in [(k, v) for k, v in s.p.items() if v[3] and v[0]*3600 > MIN]:
                if pause(k):
                    n = owner(s.d["reserved"], k, v[2])
                    if n: s.d["reserved"][n].setdefault("stopped", []).append(k)
                    s.d["held"][k] = dict(day=day(), name=n, mark=settled(k.split(":")[0]))
            s.q["paused"] = s.q["paused"] or time.strftime("%H:%M", time.gmtime())
class State:
    def __enter__(self):
        self.k = open(HERE + "/lock", "w"); fcntl.flock(self.k, fcntl.LOCK_EX); self.f = HERE + "/state.json"; self.d = json.load(open(self.f)) if os.path.exists(self.f) else None
        if self.d is None: self.d = dict(cpu={k: v[0] for k, v in procs().items()}, days={}, reserved={}, root=ROOT)   # already running at the first use: only what comes after counts
        if self.d.get("root") != ROOT: self.d["cpu"].update({k: v[0] for k, v in procs().items() if k not in self.d["cpu"]}); self.d["root"] = ROOT   # a wider root: what the newly seen processes used before is not today's
        if self.d.get("kinds") != list(KINDS): self.d["cpu"].update({k: v[0] for k, v in procs().items() if k not in self.d["cpu"]}); self.d["kinds"] = list(KINDS)   # lean and lake newly seen: what they used before is not today's
        self.sample(); self.lim, self.stop = limits(self.d); return self
    def sample(self):
        p = procs(); q = self.d["days"].setdefault(day(), dict(cpu=0., peak_GB=0., other={}, paused=None)); c = self.d["cpu"]
        lo = q.setdefault("loose", dict(places={}, heavy={}))
        for k, (h, _, args, _, place, cmd) in p.items():
            dh = max(0., h - c.get(k, 0.)); q["cpu"] += dh; c[k] = h; n = owner(self.d["reserved"], k, args)
            if n: self.d["reserved"][n]["used"] += dh; lo["heavy"].get(k, {}).pop("now", None); continue
            lo["places"][place] = lo["places"].get(place, 0.) + dh
            if h*3600 > MIN:
                e = lo["heavy"].setdefault(k, dict(place=place, cmd=cmd, since=time.strftime("%H:%M", time.gmtime()), t=time.time(), h=h, cores=None)); e["cpu"] = h; e["now"] = True
                if time.time() - e["t"] >= min(60., 3*DT): e["cores"] = max(e["cores"] or 0., round((h - e["h"])*3600/(time.time() - e["t"]), 2)); e["t"], e["h"] = time.time(), h
        for k, e in lo["heavy"].items():
            if k not in p: e.pop("now", None)
        for k in [k for k in c if k not in p]: del c[k]
        q["GB"] = sum(v[1] for v in p.values()); q["peak_GB"] = max(q["peak_GB"], q["GB"]); q["seen"] = time.time(); self.q, self.p = q, p; q["total"] = q["cpu"] + sum(q["other"].values())
    def __exit__(self, *a):
        t = self.f + ".tmp"; json.dump(self.d, open(t, "w"), indent=1); os.replace(t, self.f); self.k.close()
left = lambda s: sum(max(0., r["h"] - r["used"]) for r in s.d["reserved"].values())   # what is still to come; only the CPU of processes with NAME as (the last part of) an argument uses up a reservation
def memory(s, new, g):   # processes without a reservation at their present size, each reservation at the larger of its GB and its present size
    res = {n: r["GB"] for n, r in s.d["reserved"].items()}; res[new] = g; use = dict.fromkeys(res, 0.); free = 0.
    for k, (_, m, args, *_) in s.p.items():
        n = owner({x: s.d["reserved"].get(x, {}) for x in res}, k, args)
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
            tick()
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
        elif a[0] == "take":
            k = next((k for k in s.p if k.split(":")[0] == a[2]), None)
            if a[1] not in r or k is None: print("take: no such reservation, or no counted process with this PID"); return 1
            r[a[1]].setdefault("keys", []).append(k); s.q["loose"]["heavy"].get(k, {}).pop("now", None); s.q["loose"]["heavy"].get(k, {}).pop("paused", None)
        elif a[0] == "hold":
            k = [k for k in s.d.get("held", {}) if k.split(":")[0] == a[1]]
            if not k: print("hold: the meter holds no stopped process with this PID"); return 1
            for x in k: del s.d["held"][x]
        elif a[0] == "loose": lo = s.q["loose"]; print(json.dumps(dict(day=day(), mode=LOOSE, places={k: round(v, 3) for k, v in lo["places"].items() if v >= 5e-4}, heavy=[dict(pid=int(k.split(":")[0]), place=e["place"], since=e["since"], cpu_h=round(e["cpu"], 3), cores=e["cores"], running=bool(e.get("now")), paused=e.get("paused"), cmd=e["cmd"]) for k, e in lo["heavy"].items()]), ensure_ascii=False)); return 0
        elif a[0] == "close": s.d["closed"] = time.strftime("%Y-%m-%dT%H:%M", time.gmtime()); s.lim, s.stop = limits(s.d)
        elif a[0] == "other": s.q["other"][a[1]] = s.q["other"].get(a[1], 0.) + float(a[2])
        held = {k.split(":")[0]: e.get("why") or "waiting" for k, e in s.d.get("held", {}).items()}
        if a[0] != "ask": print(json.dumps(dict(**(dict(stopped=held) if held else {}), day=day(), limit=s.lim, line=s.stop, limit_GB=memory_limit(), used=round(s.q["total"], 3), cpu=round(s.q["cpu"], 3), other=s.q["other"], GB=round(s.q["GB"], 2), peak_GB=round(s.q["peak_GB"], 2), paused=s.q["paused"], reserved={k: [v["h"], round(v["used"], 3), v["GB"]] for k, v in r.items()})))
    return 0
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
