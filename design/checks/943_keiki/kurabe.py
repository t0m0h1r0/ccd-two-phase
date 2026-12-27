"""段 A の照らし：計器の有無の 2 つの出力が、ビットで同じか。s_*.npz・st_*.npz の配列（型・形・中身）と、log の全部の項（秒と使ったメモリを除く）。違う物は名だけを出し、値は出さない。
  kurabe.py 場所1 場所2      同じなら出口 0"""
import glob, json, os, sys, numpy as np
SKIP = ("secs", "peak_GB")
def drop(d): return {k: drop(v) for k, v in d.items() if k not in SKIP} if isinstance(d, dict) else [drop(v) for v in d] if isinstance(d, list) else d
def paths(a, b, at=""):
    """違う項の名"""
    if isinstance(a, dict) and isinstance(b, dict): return [q for k in sorted({*a, *b}) for q in (paths(a[k], b[k], f"{at}.{k}") if k in a and k in b else [f"{at}.{k} (one side only)"])]
    return [] if json.dumps(a) == json.dumps(b) else [at]
def compare(A, B):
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
if __name__ == "__main__": n, m, bad = compare(*sys.argv[1:3]); print("NG" if bad else "ok", f"{n} arrays, {m} log lines", *bad, sep=" | "); sys.exit(int(bool(bad)))
