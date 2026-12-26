"""kink set once more with 256 samples of Theta per interval (rule fixed before the values: B 8089153231, E 5bed9e58), after the decision on 8098919783: flag ok_kink256. The same-answer run n24 at 256 goes along. Values are not looked at."""
import importlib.util, os, sys
s = importlib.util.spec_from_file_location("q2", os.path.join(os.path.dirname(os.path.abspath(__file__)), "queue2.py")); q2 = importlib.util.module_from_spec(s); s.loader.exec_module(q2); A, say, pool, wait, B_ = q2.A, q2.say, q2.pool, q2.wait, q2.B_; kk, cc = A + "/kink", A + "/cstop"
wait(lambda: os.path.exists(B_ + "/ok_kink256"), "ok_kink256")
def K(n, N, h, g, m, gate=True): r = f"{kk}/run_k.sh {N} 1"; return (n, h, g, ["bash", "-c", f"{r} tk.py runs/256/{n}" + (f" && {r} tk_gate.py runs/256/{n}" if gate else ""), n], f"{kk}/runs/256/{n}.out", dict(DR="1000", SHIFT="0", STEPS=str(m), THS_="256"))
pool([("n24_256", .8, 1.4, ["bash", "-c", f"{cc}/run256.sh 24 2 tac256.py runs/n24_256 && {cc}/run256.sh 24 2 tac256_gate.py runs/n24_256", "n24_256"], f"{cc}/runs/n24_256.out", dict(SHIFT="0")),
      K("kk24", 24, .8, 1.4, 24), K("kk36", 36, 2., 2.4, 54), K("kk48_96", 48, 5., 4.2, 96), K("kk48_48", 48, 2.6, 4.2, 48), K("kk48_24", 48, 1.4, 4.2, 24), K("kk48_12", 48, .8, 4.2, 12), K("kk48_48f", 48, 1.4, 4.2, 48, False)])
say("QUEUE 5 ENDED")
