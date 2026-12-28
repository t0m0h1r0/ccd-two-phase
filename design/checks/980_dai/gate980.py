"""残差の門（gate145.py と同じ量：setups/stop_tau_h4/ts_gate.py の関数を、走りの問題で読む）。go980.sh DIR gate [k ...]：歩 1・10・20…（か名指した歩）を DIR/gate.jsonl に足す。画面には 'written' だけ。
gate145.py との差：曲線と係数を、走りの home と同じ数だけずらしてから使う。追う点は走りと同じ式。"""
import sys, os, json; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); a = sys.argv[1:]; KZ = None
if "--kazu" in a: i = a.index("--kazu"); KZ = os.path.abspath(a[i + 1]); a = a[:i] + a[i + 2:]
OUT, WANT = a[0].rstrip("/"), [int(v) for v in a[1:]]; sys.argv = ["gate980.py", OUT]
import run980 as Q, stop, numpy as np; Q.KAZU = KZ; Q.prepare(os.path.basename(OUT)); src = open(os.path.join(os.path.dirname(os.path.abspath(stop.__file__)), "ts_gate.py")).read()
def rep(a, b):
    global src; assert src.count(a) == 1, (a, src.count(a)); src = src.replace(a, b)
def before(k):
    """歩 k の始めの状態。走りが歩の前に home でずらした時は、同じ数だけずらす"""
    q, e = np.load(f"{OUT}/s_{k - 1:03d}.npz"), np.load(f"{OUT}/s_{k:03d}.npz")["cells"]; c, y, d = q["c1"], q["y1"], e - q["cells"]; Q.CELLS[:] = e
    if d.any(): P, y = Q.shift(Q.RM.space(c), y, d); c = P["c"]
    return dict(c1=c, y1=y)
def start(t): return Q.MON.nami.curve(t) if Q.MON.nami else Q.z0 + t*complex(*Q.U) - complex(*Q.CELLS)/Q.N
rep('src = open(os.path.dirname(os.path.abspath(__file__)) + "/ts.py").read(); exec(src[:src.index("def check():")]);', "globals().update({k: getattr(Q, k) for k in 'D RM G T3 N NC R TE M TAU CTR c0 z0 A0 evalz area_quad np time'.split()});")
rep('np.load(f"{D_}/s_{k - 1:03d}.npz")', "before(k)"); rep("D.ZEX.update(z=D.trace(z0, 0., (k - 1)*TAU), t=(k - 1)*TAU)", "D.ZEX.update(z=start((k - 1)*TAU), t=(k - 1)*TAU)")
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
