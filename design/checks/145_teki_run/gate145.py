"""gate quantities of a run of run145.py (the ones of the present runs: setups/ta_gate.py, read with the stop lines of the run, as ts_gate.py). gate145.py DIR [k ...]: steps 1, 10, 20, ..., M (or the named ones), appended to DIR/gate.jsonl; steps already there are left out. The terminal gets only 'written'."""
import sys, os, json; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); OUT, WANT = sys.argv[1].rstrip("/"), [int(v) for v in sys.argv[2:]]; sys.argv = ["gate145.py", OUT]
import run145 as Q, stop; Q.prepare(os.path.basename(OUT)); src = open(os.path.join(os.path.dirname(os.path.abspath(stop.__file__)), "ts_gate.py")).read()
def rep(a, b):
    global src; assert src.count(a) == 1, (a, src.count(a)); src = src.replace(a, b)
rep('src = open(os.path.dirname(os.path.abspath(__file__)) + "/ts.py").read(); exec(src[:src.index("def check():")]);', "globals().update({k: getattr(Q, k) for k in 'D RM G T3 N NC SH R TE M TAU CTR OFF c0 z0 A0 evalz area_quad np time'.split()});")
src = src[:src.index("with open(D_ +")]; exec(compile(src, "ts_gate.py (functions)", "exec")); np.seterr(divide="ignore", invalid="ignore")
if __name__ == "__main__":
    if not WANT and not json.loads(open(OUT + "/log").read().splitlines()[-1]).get("done"): sys.exit("the run has not ended: no gate")
    f = OUT + "/gate.jsonl"; have = {}
    if os.path.exists(f):
        for l in open(f):
            try: q = json.loads(l); have[q["k"]] = l
            except ValueError: pass
        open(f + ".tmp", "w").writelines(have.values()); os.replace(f + ".tmp", f)
    with open(f, "a") as h:
        for k in WANT or [1, *range(10, M + 1, 10)]:
            if k not in have: h.write(json.dumps(one(k), default=float) + "\n"); h.flush()
    print("written", os.path.basename(OUT))
