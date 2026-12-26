"""second queue (B 8077859699 order): the added tool row of the robustness runs beside r1000_60 -> after r1000_60 the limit goes back to 24 (user's condition 1, #145 8077068024) -> kink runs (TABLE_KINK, G5) -> grid 36, 18/36/72 steps -> robustness 1000 -> 1e6. A stage starts only when its flag file exists: ok_kink (C's OK on the tool rows), ok_g7 (added row inside its line and C's OK). Nothing is judged here.
start: python queue2.py budget.py-queue   (the last word keeps the pause of the meter away from this waiting script)"""
import importlib.util, json, os, sys, time
s = importlib.util.spec_from_file_location("q1", os.path.join(os.path.dirname(os.path.abspath(__file__)), "queue.py")); q = importlib.util.module_from_spec(s); s.loader.exec_module(q); A, say, ask, start, led, show, DT = q.A, q.say, q.ask, q.start, q.led, q.show, q.DT; B_ = A + "/budget"; R = A + "/cstop/runs/r1000_60"
def wait(f, what):
    if not f(): say("waiting:", what)
    while not f(): time.sleep(DT)
def job(name, h, g, cmd, out, **e):      # admitted, run to its end, released
    ask(name, h, g); p = start(cmd, out, **e); say("started", name); return name, p
def end(js):
    for n, p in js: p.wait(); u = show()["reserved"].get(n, [0, 0])[1]; led("done", n); say(n, "exit", p.returncode, "core-hours", u)
def pool(items):      # in order, side by side as far as the ledger and the number of heavy jobs allow; what has ended is released while the next one waits
    run, last = [], None
    for it in items:
        while True:
            for q_ in [q_ for q_ in run if q_[1].poll() is not None]: end([q_]); run.remove(q_)
            if q.heavy() < q.MAX():
                r = led("ask", *it[:3])
                if r.returncode == 0: say(r.stdout.strip()); break
                if r.stdout.split("(")[-1][:12] != last: last = r.stdout.split("(")[-1][:12]; say(r.stdout.strip())
            q.sweep(); time.sleep(DT)
        run.append((it[0], start(it[3], it[4], **it[5]))); say("started", it[0]); time.sleep(2*DT)
    end(run)
if __name__ == "__main__":
    ex = os.path.exists; g7 = A + "/g7"; kk = A + "/kink"
    # beside r1000_60 from here (B 8086936316); the return of the limit to 24 is closer.sh
    q.MINE[:] = ["kk48_96", "kk48_48", "kk48_24", "kk48_12"]      # already running, started by the first form of this queue: released by sweep() when they end
    e = lambda m, **k: dict(DR="1000", SHIFT="0", STEPS=str(m), THS_="128", **k); K = lambda n, N, h, g, m, gate=True, **k: (n, h, g, ["bash", "-c", f"{kk}/run_k.sh {N} 1 tk.py runs/{n}" + (f" && {kk}/run_k.sh {N} 1 tk_gate.py runs/{n}" if gate else ""), n], f"{kk}/{n}.out", e(m, **k)); os.makedirs(kk + "/runs", exist_ok=True)
    pool([K("kk24", 24, .7, 1.4, 24), K("kk36", 36, 1.8, 2.4, 54), K("kk48_48f", 48, 1.3, 4.2, 48, False)])
    while [n for n in show()["reserved"] if n in q.MINE]: q.sweep(); time.sleep(DT)
    end([job("pa_tests", .4, 2.5, [B_ + "/pa_tests_real.sh", "pa_tests"], B_ + "/pa_tests.txt")])      # tool rows of the pillar A branch
    say("QUEUE 3 ENDED", json.dumps(show()))
