"""V-1004: budget.py の期限の切れ目を、偽の置き場・偽の /proc・偽の時計で確かめる。
使い方: python -I -B V_1004_kigen.py <今の本体> <PR の本体>
2 つとも一時の場所へ写してから読む。実の置き場・状態には触れない。信号は送らない（偽の PROC）。"""
import calendar, importlib.util, io, contextlib, os, shutil, sys, tempfile, time as real, types

def T(s):
    return calendar.timegm(real.strptime(s, "%Y-%m-%d %H:%M:%S"))

clock = [T("2026-12-28 00:00:00")]

class Stop(Exception):
    pass

def stop(_):
    raise Stop

fake_time = types.SimpleNamespace(
    time=lambda: clock[0],
    gmtime=lambda s=None: real.gmtime(clock[0] if s is None else s),
    strftime=real.strftime,
    sleep=stop,
)

def load(tag, src, top):
    path = os.path.join(top, tag + ".py")
    shutil.copy(src, path)
    spec = importlib.util.spec_from_file_location(tag, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    m.time = fake_time
    assert m.HERE.startswith(top) and m.PROC.startswith(top) and all(r.startswith(top) for r in m.ROOTS)
    return m

def call(m, *a):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        rc = m.main(list(a))
    return rc, out.getvalue().strip()

def meter_once(m):
    try:
        m.main(["meter"])
    except Stop:
        pass

with tempfile.TemporaryDirectory(prefix="v1004-") as top:
    for k in [k for k in os.environ if k.startswith("BUDGET_")]:
        del os.environ[k]
    for k, d in (("BUDGET_DIR", "dir"), ("BUDGET_ROOT", "root"), ("BUDGET_PAUSE", "root"), ("BUDGET_PROC", "proc")):
        os.makedirs(os.path.join(top, d), exist_ok=True)
        os.environ[k] = os.path.join(top, d)
    old = load("old", sys.argv[1], top)
    new = load("new", sys.argv[2], top)

    print("== code outside docstring: old vs new with the new epoch put back")
    a = open(sys.argv[1]).read().split("\n")
    b = open(sys.argv[2]).read().replace("1799161200", "1798556400").split("\n")
    print("lines", len(a), len(b), "differing line numbers", [i + 1 for i, (x, y) in enumerate(zip(a, b)) if x != y])

    print("== boundaries (UTC): limit, line, GB")
    for s in ("2026-12-25 23:59:59", "2026-12-26 00:00:00", "2026-12-29 14:59:59", "2026-12-29 15:00:00",
              "2027-01-05 14:59:59", "2027-01-05 15:00:00"):
        clock[0] = T(s)
        print(s, "old", old.limits({}), old.memory_limit(), "| new", new.limits({}), new.memory_limit())

    def reset():
        for f in ("state.json", "lock"):
            p = os.path.join(top, "dir", f)
            if os.path.exists(p):
                os.remove(p)

    def used(m, h):
        with m.State() as s:
            s.q["meter"] = clock[0]
            s.q["other"]["x"] = h

    print("== closed state inside the raise window")
    clock[0] = T("2027-01-02 00:00:00")
    print("new closed", new.limits({"closed": "x"}), "GB", new.memory_limit())

    print("== 2027-01-05, 30 h used before 15:00 UTC")
    reset()
    clock[0] = T("2027-01-05 14:59:59")
    used(new, 30.0)
    print(call(new, "ask", "a", "1", "30"))
    call(new, "done", "a")
    clock[0] = T("2027-01-05 15:00:00")
    used(new, 30.0)
    print(call(new, "ask", "b", "1", "1"))

    print("== old meter still running, new body answers ask (after the old deadline)")
    reset()
    clock[0] = T("2026-12-29 15:00:00")
    used(new, 30.0)
    print("before old meter:", call(new, "ask", "c", "1", "30"))
    call(new, "done", "c")
    meter_once(old)
    with new.State() as s:
        print("paused mark:", s.q["paused"], "limit seen by new:", s.lim)
    print("after old meter:", call(new, "ask", "d", "1", "1"))

    print("== BUDGET_RAISE in the environment wins over the constants")
    os.environ["BUDGET_RAISE"] = "96 0 1"
    env = load("env", sys.argv[2], top)
    clock[0] = T("2027-01-02 00:00:00")
    print(env.limits({}))
