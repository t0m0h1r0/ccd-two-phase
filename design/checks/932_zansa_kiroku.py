"""#932: names of the record items of past runs, never their values.
usage: 932_zansa_kiroku.py PARENT [PARENT ...] LABEL   (LABEL is only the name in the compute ledger)
Printed: directory (relative to PARENT), kind of file, names of items; all / part / step-0 only; settings of the head (build, stop, CQ, DEEP, hashes of
scripts); which of a fixed set of marks a text output holds. Nothing else of a file is printed; an error prints its type name only.
npz files are not loaded: only the member names of the archive are listed."""
import os, sys, re, json, zipfile
SKIP = re.compile(r"^(wt.*|venv.*|basilisk-cupy|budget|posts|data|handover|__pycache__|\..*)$")
NAME = re.compile(r"^[A-Za-z_][A-Za-z0-9_.\-]{0,40}$")
HEX = re.compile(r"^[0-9a-f]{64}$")
def nm(k): return k if isinstance(k, str) and NAME.match(k) else "<other>"
def walk(o, pre, out, depth=0):
    if isinstance(o, dict):
        for k, v in o.items():
            p = pre + nm(k); out.add(p)
            if depth < 2: walk(v, p + ".", out, depth + 1)
def setting(h, out):
    """settings only; each value is checked against the form it must have before it is printed."""
    for k in ("build", "stop"):
        if h.get(k) in ("sparse", "blocks", "dense", "old", "fixed", "tau_h4"): out.add(f"{k}={h[k]}")
    for k in ("CQ", "DEEP", "PAD"):
        if isinstance(h.get(k), (int, float)): out.add(f"{k}={h[k]:g}")
    if isinstance(h.get("sha256"), dict):
        for k, v in h["sha256"].items():
            if k in ("r3r_d.py", "r3t.py", "stop.py") and isinstance(v, str) and HEX.match(v): out.add(f"sha:{k}={v[:8]}")
MARK = [(f"not-reached:{k}", re.compile(rf"stop line not reached: {k}\b")) for k in ("curve", "solve", "theta", "map")] + [("Traceback", re.compile("Traceback"))]
def read_lines(path, have, sett):
    seen = {}; n = 0; bad = False
    with open(path, errors="replace") as f:
        for line in f:
            for m, r in MARK:
                if r.search(line): sett.add(m)
            try: d = json.loads(line)
            except Exception: bad = True; continue
            if not isinstance(d, dict): continue
            if "head" in d and isinstance(d["head"], dict): setting(d["head"], sett)
            if "lines" in d: setting(d, sett)
            s = set(); walk(d, "", s)
            if "rec" in d:
                n += 1
                for k in s:
                    a = seen.setdefault(k, [0, 0]); a[0 if n == 1 else 1] += 1
            else: have.update(s)
    for k, (first, later) in seen.items():
        have.add(k + ("" if later == n - 1 and n > 1 else " (part)" if later else " (step0 only)"))
    if bad: sett.add("has-non-json-lines")
def kind(f):
    if f == "log" or f.endswith(".log"): return "log"
    if re.match(r"^gate.*\.jsonl$", f): return "gate*.jsonl"
    if f.endswith(".jsonl"): return "other.jsonl"
    if f.endswith(".cost.json"): return "cost.json"
    if f.endswith(".env.json"): return "env.json"
    if f.endswith(".json"): return "json"
    if f.endswith(".npz"):
        return "st_*.npz" if re.match(r"^st_\d+\.npz$", f) else "s_*.npz" if re.match(r"^s_\d+\.npz$", f) else "other.npz"
    if f.endswith((".out", ".txt")): return "text"
    return None
def main(parents):
    for parent in parents:
        sig = {}
        for d, dirs, files in os.walk(parent):
            dirs[:] = sorted(x for x in dirs if not SKIP.match(x))
            rel = os.path.relpath(d, parent); got = {}
            for f in sorted(files):
                k = kind(f)
                if not k: continue
                have, sett = got.setdefault(k, (set(), set())); p = os.path.join(d, f)
                try:
                    if k.endswith(".npz"):
                        with zipfile.ZipFile(p) as z: have.update(nm(x[:-4]) for x in z.namelist())
                    elif k in ("json", "cost.json", "env.json"):
                        with open(p) as h: o = json.load(h)
                        walk(o, "", have)
                        if isinstance(o, dict) and isinstance(o.get("head"), dict): setting(o["head"], sett)
                    elif k == "text":
                        with open(p, errors="replace") as h:
                            for line in h:
                                for m, r in MARK:
                                    if r.search(line): sett.add(m)
                    else: read_lines(p, have, sett)
                except Exception as e: sett.add("unreadable:" + type(e).__name__)
            for k, (have, sett) in got.items():
                if have or sett: sig.setdefault((k, tuple(sorted(have)), tuple(sorted(sett))), []).append(rel)
        n = 0
        for (k, have, sett), where in sorted(sig.items(), key=lambda kv: (kv[0][0], kv[1][0])):
            n += 1; print(f"## S{n} {k}\n where({len(where)}): {' '.join(where)}\n settings: {' '.join(sett) or '-'}\n items: {' '.join(have) or '-'}")
if __name__ == "__main__": main(sys.argv[1:-1])
