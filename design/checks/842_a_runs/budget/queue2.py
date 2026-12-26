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
            time.sleep(DT)
        run.append((it[0], start(it[3], it[4], **it[5]))); say("started", it[0]); time.sleep(2*DT)
    end(run)
if __name__ == "__main__":
    ex = os.path.exists; g7 = A + "/g7"; kk = A + "/kink"
    # beside r1000_60 from here (B 8086936316); the return of the limit to 24 is closer.sh
    wait(lambda: ex(B_ + "/ok_h36"), "ok_h36"); cc = A + "/cstop"      # grid 36, density ratio 100, 18/36/72 steps (B 8081953029; E's table fixed and C's check)
    pool([(f"h36_{m}", h, 2.5, ["bash", "-c", f"{cc}/run_g.sh 36 1 tg.py runs/h36_{m} && {cc}/run_g.sh 36 1 tg_gate.py runs/h36_{m}", f"h36_{m}"], f"{cc}/runs/h36_{m}.out", dict(DR="100", SHIFT="0", STEPS=str(m))) for m, h in ((72, 1.6), (36, .8), (18, .4))]
         + [(f"A-g7_{d}", 2.2, 1.4, [g7 + "/runs7.sh", d, f"{g7}/runs_{d}", f"A-g7_{d}"], f"{g7}/runs_{d}.txt", {}) for d in ("1e-3", "1e-6")])
    wait(lambda: ex(B_ + "/ok_kink2"), "ok_kink2")
    e = lambda m, **k: dict(DR="1000", SHIFT="0", STEPS=str(m), **k); K = lambda n, N, h, g, m, gate=True, **k: (n, h, g, ["bash", "-c", f"{kk}/run_k.sh {N} 1 tk.py runs/{n}" + (f" && {kk}/run_k.sh {N} 1 tk_gate.py runs/{n}" if gate else ""), n], f"{kk}/{n}.out", e(m, **k)); os.makedirs(kk + "/runs", exist_ok=True)
    pool([K("kk48_96", 48, 4., 4.2, 96), K("kk48_48", 48, 2., 4.2, 48), K("kk48_24", 48, 1.1, 4.2, 24), K("kk48_12", 48, .6, 4.2, 12), K("kk24", 24, .5, 1.3, 24), K("kk36", 36, 1.4, 2.5, 54), K("kk48_48f", 48, 1., 4.2, 48, False, CQ=".001")])
    end([job("pa_tests", .4, 2.5, [B_ + "/pa_tests_real.sh", "pa_tests"], B_ + "/pa_tests.txt")])      # tool rows of the pillar A branch
    say("QUEUE 2 ENDED", json.dumps(show()))
