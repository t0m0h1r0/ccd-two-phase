"""#955 the one start: check -> grid 48 base -> grid 48 half. Each stage in its own process.
run.py NAME                       the count (ONCE; refuses if out/count exists; refuses while V has not fixed lines.json). Start through the ledger only.
run.py --tool CONFIG_JSON NAME    tool rows: non-ticket grids and circle only."""
import os, sys, json, time, subprocess, re
HERE = os.path.dirname(os.path.abspath(__file__)); NAME = sys.argv[-1]
if sys.argv[1] == "--tool": cfg = json.loads(sys.argv[2]); cfg["tool"] = True
else:
    L = json.load(open(HERE + "/lines.json"))       # before anything else: no numpy, no output, nothing computed
    empty = [k for k, v in L.items() if v is None or v == ""]
    if empty or not re.fullmatch("[0-9a-f]{40}", str(L.get("fixed_at"))): raise SystemExit(f"STOP(not fixed): V has not fixed lines.json (empty: {empty}); nothing computed")
    cfg = dict(tool=False, main=48, ctr=[.5473, .5119], radius=.26, out=HERE + "/out/count", budget=700)
OUT = cfg["out"]
try: os.makedirs(OUT, exist_ok=False)
except FileExistsError: raise SystemExit("STOP(once): the output directory exists; the count runs once")
t0 = time.time(); S = dict(whole=None, placements={}, notes=[])
def save():
    S["secs"] = time.time() - t0; json.dump(S, open(OUT + "/summary.tmp", "w"), indent=1, ensure_ascii=False); os.replace(OUT + "/summary.tmp", OUT + "/summary.json")
def stage(kind, name):
    left = cfg["budget"] - (time.time() - t0)
    if left <= 1: return None
    try: p = subprocess.run([sys.executable, "-B", "-I", HERE + "/stage.py", kind, json.dumps(cfg), NAME], timeout=left, capture_output=True, text=True)
    except subprocess.TimeoutExpired: print("TIMEOUT", kind, flush=True); return None
    print(p.stdout[-3000:], end="", flush=True)
    if p.returncode != 0: print("STAGE FAILED", kind, p.returncode, p.stderr[-2000:], flush=True); return None
    f = f"{OUT}/{name}.json"; return json.load(open(f)) if os.path.exists(f) else None
c = stage("check", "check")
if not c or not c["all_ok"]:
    S.update(whole="INVALID"); S["notes"].append("settings or SHA-256"); save(); raise SystemExit("WHOLE INVALID: check")
for place in ("base", "half"):
    o = stage(f"place:{place}", f"{cfg['main']}_{place}")
    S["placements"][place] = "INVALID (did not finish)" if o is None else "counted" if o["values"] is not None else "INVALID (gates)"
    save()
S["whole"] = "counted" if all(v == "counted" for v in S["placements"].values()) else "INVALID"; save(); print("SUMMARY", json.dumps(S["placements"]))
