"""段 A の照らし：計器の有無の 2 つの出力が、ビットで同じか。s_*.npz・st_*.npz の配列（型・形・中身）と、log の全部の項（秒と使ったメモリを除く）。違う物は名だけを出し、値は出さない。
比べる前に、2 つとも mon.py（歩の数・有限・停止の線・記録のそろい）に通す。期待する歩の数は設定から決める。
  kurabe.py --N 24 [--steps 48] [--CQ .001] [--ts 台本] 計器なしの場所 計器つきの場所      そろっていて同じなら出口 0"""
import glob, json, os, sys
sys.dont_write_bytecode = True; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import hitotsu; hitotsu.fix(); import numpy as np, mon
SKIP = ("secs", "peak_GB")
def drop(d): return {k: drop(v) for k, v in d.items() if k not in SKIP} if isinstance(d, dict) else [drop(v) for v in d] if isinstance(d, list) else d
def paths(a, b, at=""):
    """違う項の名"""
    if isinstance(a, dict) and isinstance(b, dict): return [q for k in sorted({*a, *b}) for q in (paths(a[k], b[k], f"{at}.{k}") if k in a and k in b else [f"{at}.{k} (one side only)"])]
    return [] if json.dumps(a) == json.dumps(b) else [at]
def bits(A, B):
    """ビットの比べだけ（そろっているかは見ない）。(配列の数, 記録の行の数, 違う物)"""
    bad = []; n = 0; f = {d: sorted(os.path.basename(p) for q in ("s_*.npz", "st_*.npz") for p in glob.glob(os.path.join(d, q))) for d in (A, B)}
    if f[A] != f[B]: bad.append("the sets of the state files")
    for p in sorted({*f[A]} & {*f[B]}):
        a, b = np.load(os.path.join(A, p)), np.load(os.path.join(B, p))
        if sorted(a.files) != sorted(b.files): bad.append(p + ": names")
        for k in sorted({*a.files} & {*b.files}): n += 1; u, v = a[k], b[k]; bad += [] if u.dtype == v.dtype and u.shape == v.shape and u.tobytes() == v.tobytes() else [f"{p}: {k}"]
    a, b = ([drop(json.loads(l)) for l in open(os.path.join(d, "log"))] for d in (A, B)); m = len(a)
    if len(a) != len(b): bad.append("number of log lines")
    for i, (u, v) in enumerate(zip(a, b)): bad += [f"log line {i + 1}: {q}" for q in paths(u, v)]
    if not n or not any("rec" in u for u in a): bad.append("nothing to compare")
    return n, m, bad
def compare(A, B, want):
    """A＝計器なし、B＝計器つき、want＝mon.setting。そろい（mon）とビットの両方"""
    n, m, bad = bits(A, B) if all(os.path.exists(os.path.join(d, "log")) for d in (A, B)) else (0, 0, ["no log"]); return n, m, [f"without instrument: {q}" for q in mon.look(A, want, False)[0]] + [f"with instrument: {q}" for q in mon.look(B, want, True)[0]] + bad
if __name__ == "__main__":
    want, rest, f = mon.options(sys.argv[1:])
    if f: raise SystemExit(f"kurabe: takes no --gate / --nashi (it looks at both places itself); given {sorted(f)}")
    if len(rest) != 2 or any(q.startswith("--") for q in rest): raise SystemExit(f"kurabe: exactly two places are expected, after all the options; {len(rest)} words are left")
    n, m, bad = compare(*rest, want); print("NG" if bad else "ok", f"{n} arrays, {m} log lines", *bad, sep=" | "); sys.exit(int(bool(bad)))
