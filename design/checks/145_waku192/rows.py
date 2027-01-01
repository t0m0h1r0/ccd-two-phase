"""Rows for the day's limit of tools/ops/budget.py (#145 8178195606; 360 and the later end: 8269009777, 8268742271). Made-up places and PROC: no signal is sent, the real ledger is not read.
Run: ledger.sh run NAME 0.01 1 -- python3 -I design/checks/145_waku192/rows.py NAME"""
import os, sys, json, time, shutil, tempfile, subprocess, importlib.util
tool = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "tools", "ops", "budget.py")
d = tempfile.mkdtemp(prefix="waku192-")
for x in ("dir", "work", "proc"): os.mkdir(os.path.join(d, x))
env = dict(PATH=os.environ["PATH"], BUDGET_DIR=d + "/dir", BUDGET_ROOT=d + "/work", BUDGET_PAUSE=d + "/work", BUDGET_PROC=d + "/proc")
bad = n = 0
def row(name, got, want):
    global bad, n
    n += 1; bad += got != want; print("ok " if got == want else "BAD", name, got)
def run(*a): return subprocess.run([sys.executable, "-I", "-B", tool, *a], env=env, capture_output=True, text=True)
def show(): return json.loads(run("show").stdout)
s = show(); row("show limit/line/GB", (s["limit"], s["line"], s["limit_GB"]), (360.0, 359.5, 40.0))
os.environ.update(env)
m = importlib.util.module_from_spec(importlib.util.spec_from_file_location("b", tool)); m.__spec__.loader.exec_module(m)
real = time.time
for name, t, want in (("before the period", 1798243199, 24.0), ("first second", 1798243200, 360.0), ("the former end", 1799161200, 360.0), ("last second", 1799247599, 360.0), ("end of the period", 1799247600, 24.0)):
    m.time.time = lambda t=t: t; row(name, m.limits({})[0], want)
for name, t, want in (("memory, last second", 1799247599, 40.0), ("memory, end of the period", 1799247600, 24.0)):
    m.time.time = lambda t=t: t; row(name, m.memory_limit(), want)
m.time.time = lambda: 1798500000; row("closed", m.limits({"closed": True})[0], 24.0)
m.time.time = real
p = d + "/dir/state.json"; st = json.load(open(p)); st["days"][time.strftime("%Y-%m-%d", time.gmtime())]["meter"] = time.time(); json.dump(st, open(p, "w"))
row("ask 300 is admitted", run("ask", "w-a", "300", "1").returncode, 0)
row("ask 70 more is refused", run("ask", "w-b", "70", "1").returncode, 1)
row("ask 59 is admitted", run("ask", "w-c", "59", "1").returncode, 0)
row("memory over 40 GB is refused", run("ask", "w-d", "0.1", "40").returncode, 1)
shutil.rmtree(d)
print(n, "rows,", bad, "bad"); sys.exit(1 if bad else 0)
