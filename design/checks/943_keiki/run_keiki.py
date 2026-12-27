"""走りの台本（既定は crest/step/setups/stop_tau_h4/ts.py）を、1 字も替えずに計器つきで流す口。環境は crest/step/env.sh（読む変数は走りの台本と同じ）。
  run_keiki.py 出力の場所 [--ts 台本] [--nashi] [--tameshi]
本の走りは環境の門を通す：python crest/step/envgate.py [--case ...] run_keiki.py 出力の場所 ...（出力の場所を先に書く。門が 2 つ目の字を出力の場所として使う）
--nashi：計器を載せない（段 A の相手）。--ts：元の ts.py と違う台本は、B3-τ の写し（替えた所が歩の数の表と τN² の数だけ）でなければ始まらない。--tameshi：試しの台本を許す（格子が 24 より小さい時だけ）"""
import os, runpy, sys
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); STEP = os.path.normpath(os.path.join(HERE, "..", "..", "..", "crest", "step")); STOP = os.path.join(STEP, "setups", "stop_tau_h4")
for p in (HERE, STEP, STOP): p in sys.path or sys.path.insert(0, p)
import hitotsu; hitotsu.fix()      # numpy より前
def main(a):
    import terashi; a, q = terashi.options(a, {"--ts": True, "--nashi": False, "--tameshi": False}); ts = os.path.abspath(q.get("--ts", os.path.join(STOP, "ts.py"))); on = "--nashi" not in q
    if len(a) != 1: raise SystemExit(__doc__)
    kind, bad = terashi.launch(ts, "--tameshi" in q)
    if bad: raise SystemExit("run_keiki: the run script may not be started: " + "; ".join(bad))
    import fastA, r3t, stop; hitotsu.check()
    if on: import keiki; keiki.install(a[0])
    sys.argv = [ts, a[0]]; runpy.run_path(ts, run_name="__main__")
if __name__ == "__main__": main(sys.argv[1:])
