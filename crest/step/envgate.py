"""Gate on the environment of a run (specification: E, ENVGATE.md; user's instruction #145 8082189604, 2).
    python envgate.py [--case RHO=1e3,SHIFT=.3,...] SCRIPT OUT ...
Every variable that crest/step reads is looked up before a script is loaded; one value other than the required one, or one variable of the list UNSET that is present (even with its default value), stops the start (exit 3, name / required / found) and nothing is run. Otherwise the values are written to OUT.SCRIPT.env.json (beside the folder OUT, which the script makes itself) and SCRIPT runs with its arguments, unchanged.
--case names what this run changes on purpose: problem values that differ from the base problem (theorem A: density ratio 100, centre, viscosity ratio 1, full number of steps) and controls (CQ=.001). A named value must be the one found; so the launch line says it and the record keeps it."""
import json, os, re, runpy, sys
REQ = dict(NGQ=12, NGCT=24, CASE="tgs", WT="mass", PAD=1, XCROSS=1, R2DROPN=1, FINALPROJ="ne", R2ETA=0, RV=1, RHO=100, SHIFT=0)      # must be set to this value; SHIFT may be missing (its default is the centre)
STEPS = {24: 24, 36: 54, 48: 96, 60: 150}                                                                                        # M of the base problem, by N; NC = 2N/3, NTH = 64 NC
UNSET = "CQ DEEP TH SGM NG NONORMAL FQ FV LS SG MUL OFF UDIR R2SEED STIFFREC EXT FCURVE SWAP Q0 QF NST TAG CASE3 PLACE UPRIME CTRL CREST_STEP CREST_STOP DIAG BLK".split()
NOTE = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS")
KNOWN = {*REQ, *UNSET, *NOTE, "N", "NC", "M", "NTH"}
def same(a, b):
    try: return float(a) == float(b)
    except ValueError: return str(a) == str(b)
def look(env, case):
    """(record of all names, list of differences)"""
    bad = [f"--case names {k}, which crest/step does not read" for k in case if k not in KNOWN]; want = dict(REQ)
    try: N = int(env["N"]); want.update(N=N, NC=2*N//3, NTH=64*(2*N//3)); want.update({"M": STEPS[N]} if N in STEPS else {})
    except (KeyError, ValueError): bad.append(f"N: required a grid number, found {env.get('N', 'unset')}")
    want.update(case)
    for k in sorted(KNOWN - {"N"} - set(NOTE)):
        v = env.get(k)
        if k in UNSET and k not in case: bad += [f"{k}: required unset, found {v}"] if v is not None else []
        elif k not in want: bad.append(f"{k}: no required value for this N; name it with --case (found {v})")
        elif v is None: bad += [] if k == "SHIFT" and same(want[k], 0) else [f"{k}: required {want[k]}, found unset"]
        elif not same(v, want[k]): bad.append(f"{k}: required {want[k]}, found {v}")
    return dict(values={k: env.get(k, "unset") for k in sorted(KNOWN)}, case=case), bad
READ = re.compile(r"environ\s*(?:\.\s*(?:get|setdefault|pop)\s*\(|\[)\s*[\"'](\w+)[\"']|getenv\(\s*[\"'](\w+)[\"']")
def names(root):
    """all names read by the scripts under root (this file and the tests excepted), and the uses of os.environ that this search cannot read"""
    got, other = {}, []
    for d, _, fs in os.walk(root):
        for f in fs:
            if not f.endswith(".py") or f == "envgate.py" or os.path.basename(d) == "tests": continue
            for i, l in enumerate(open(os.path.join(d, f), encoding="utf-8"), 1):
                m = [a or b for a, b in READ.findall(l)]; [got.setdefault(k, set()).add(f) for k in m]
                if len(re.findall(r"\benviron\b|\bgetenv\b", l)) > len(m): other.append(f"{f}:{i}")
    return got, other
def main(a):
    case = dict(q.split("=", 1) for q in a[1].split(",")) if a[0] == "--case" else {}; a = a[2:] if case else a; rec, bad = look(os.environ, case)
    if bad: print("environment gate: NOT STARTED\n  " + "\n  ".join(bad), file=sys.stderr); return 3
    out = f"{a[1].rstrip('/')}.{os.path.splitext(os.path.basename(a[0]))[0]}.env.json"; os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)      # one file per script: the residual gate of a run does not write over the record of the run
    with open(out, "w") as f: json.dump(dict(script=os.path.basename(a[0]), **rec), f, indent=1)
    sys.argv = a; sys.path[0] = os.path.dirname(os.path.abspath(a[0])); runpy.run_path(a[0], run_name="__main__"); return 0
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
