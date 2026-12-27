"""#955 the one start: check (section 6) -> E5, E6, E8a, E8b, tool-circle E8c -> grid 48 base -> grid 48 half. Each stage in its own process.
run.py NAME                       the count (ONCE; refuses if out/count exists; computes nothing unless lines.json carries the fixed paper). Start through the ledger only.
run.py --tool CONFIG_JSON NAME    tool rows: non-ticket grids and circle only."""
import os, sys, json, time, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); NAME = sys.argv[-1]
PAPER = "2aa5a58161a69d5a4a00eb462cbb5c01187f97b9"
if sys.argv[1] == "--tool": cfg = json.loads(sys.argv[2]); cfg["tool"] = True
else: cfg = dict(tool=False, main=48, ctr=[.5473, .5119], radius=.26, out=HERE + "/out/count", budget=700, lines_file=HERE + "/lines.json")
L = json.load(open(cfg["lines_file"]))                  # before anything else: no numpy, no output, nothing computed
empty = [k for k, v in L.items() if v is None or v == ""]
if empty or L.get("fixed_at") != PAPER: raise SystemExit(f"STOP(not fixed): lines.json is not the fixed paper (empty: {empty}); nothing computed")
OUT = cfg["out"]; go_on = bool(cfg.get("go_on"))
try: os.makedirs(OUT, exist_ok=False)
except FileExistsError: raise SystemExit("STOP(once): the output directory exists; the count runs once")
t0 = time.time(); S = dict(paper=PAPER, whole=None, placements={}, notes=["刻みに依る分は数えておらず、大きい事も在り得る。"])
def save():
    S["secs"] = time.time() - t0; json.dump(S, open(OUT + "/summary.tmp", "w"), indent=1, ensure_ascii=False); os.replace(OUT + "/summary.tmp", OUT + "/summary.json")
def stage(kind, name):
    left = cfg["budget"] - (time.time() - t0)
    if left <= 1: return None
    try: p = subprocess.run([sys.executable, "-B", "-I", HERE + "/stage.py", kind, json.dumps(cfg), NAME], timeout=left, capture_output=True, text=True)
    except subprocess.TimeoutExpired: print("TIMEOUT", kind, flush=True); return None
    print(p.stdout[-4000:], end="", flush=True)
    if p.returncode != 0: print("STAGE FAILED", kind, p.returncode, p.stderr[-2000:], flush=True); return None
    f = f"{OUT}/{name}.json"; return json.load(open(f)) if os.path.exists(f) else None
def whole_invalid(why):
    S["whole"] = "INVALID"; S["notes"].append(why); save(); print("WHOLE INVALID:", why, flush=True); sys.exit(0)

c = stage("check", "check")
if not c or not c["all_ok"]: whole_invalid("section 6: settings or SHA" + ("" if c is None else " " + json.dumps(c["ok"])))
r = stage("rows", "rows")
if not r: whole_invalid("the rows stage did not finish")
S["rows_failed"] = r["failed"]
if r["failed"] and not go_on: whole_invalid("rows NG: " + ", ".join(r["failed"]))
for place in ("base", "half"):
    o = stage(f"place:{place}", f"{cfg['main']}_{place}")
    S["placements"][place] = "INVALID (did not finish)" if o is None else "counted" if o["values"] is not None and not o["failed"] else "INVALID: " + ", ".join(o["failed"])
    if o: S["notes"] += [f"{place}: {n}" for n in o["notes"]]
    save()
    if place == "base" and S["placements"][place] != "counted" and not go_on: whole_invalid("base placement INVALID: no further values")
S["whole"] = "counted" if S["placements"]["base"] == "counted" else "INVALID"
if S["placements"]["half"] != "counted": S["notes"].append("ずらしは欠けた")
save(); print("SUMMARY", json.dumps(S["placements"], ensure_ascii=False))
