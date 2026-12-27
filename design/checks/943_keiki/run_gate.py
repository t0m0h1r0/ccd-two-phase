"""門の写し（ts_gate_a.py：ts_gate.py に (甲) の _a の行を足した物）を流す口。字の照らしに通らなければ流さない。
門は「自分と同じ場所の ts.py」を読むので、その場所を --ts-dir で渡す（既定は crest/step/setups/stop_tau_h4。写しの字は替えない）。
  run_gate.py [--ts-dir 場所] 出力の場所 [歩 ...]"""
import os, sys
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); STEP = os.path.normpath(os.path.join(HERE, "..", "..", "..", "crest", "step")); STOP = os.path.join(STEP, "setups", "stop_tau_h4")
for p in (HERE, STEP, STOP): p in sys.path or sys.path.insert(0, p)
import terashi
def main(a):
    d = STOP
    if a and a[0] == "--ts-dir": d = os.path.abspath(a[1]); a = a[2:]
    src = terashi.read(os.path.join(HERE, "ts_gate_a.py")); _, bad = terashi.check(terashi.read(os.path.join(STOP, "ts_gate.py")), src)
    if bad: raise SystemExit("run_gate: the copy differs from ts_gate.py by more than added lines: " + "; ".join(bad))
    f = os.path.join(d, "ts_gate.py"); sys.argv = [f, *a]; exec(compile(src, "ts_gate_a.py", "exec"), {"__name__": "__main__", "__file__": f})
if __name__ == "__main__": main(sys.argv[1:])
