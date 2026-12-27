"""走りの台本（既定は crest/step/setups/stop_tau_h4/ts.py）を、1 字も替えずに計器つきで流す口。環境は crest/step/env.sh（読む変数は走りの台本と同じ）。
  run_keiki.py [--ts 台本] [--nashi] 出力の場所      --nashi：計器を載せない（段 A の相手）"""
import os, runpy, sys
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); STEP = os.path.normpath(os.path.join(HERE, "..", "..", "..", "crest", "step")); STOP = os.path.join(STEP, "setups", "stop_tau_h4")
for p in (HERE, STEP, STOP): p in sys.path or sys.path.insert(0, p)
def main(a):
    ts = os.path.join(STOP, "ts.py"); on = True
    while a and a[0].startswith("--"):
        if a[0] == "--ts": ts = os.path.abspath(a[1]); a = a[2:]
        elif a[0] == "--nashi": on = False; a = a[1:]
        else: raise SystemExit("unknown option " + a[0])
    if len(a) != 1: raise SystemExit(__doc__)
    import fastA, r3t, stop
    if on: import keiki; keiki.install(a[0])
    sys.argv = [ts, a[0]]; runpy.run_path(ts, run_name="__main__")
if __name__ == "__main__": main(sys.argv[1:])
