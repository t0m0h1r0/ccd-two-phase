"""Tool rows of #955 (paper 955_sen.md section 5 and the flow). Only non-ticket grids (18, 21) and circle (.5, .5) radius .3. The lines are the paper's (lines.json).
tools.py NAME -> out/tool_rows.json. Runs the production run.py --tool only; it never starts the count."""
import os, sys, json, time, subprocess, shutil
HERE = os.path.dirname(os.path.abspath(__file__)); NAME = sys.argv[-1]; ROWS = []; t0 = time.time(); OUTD = HERE + "/out"; os.makedirs(OUTD, exist_ok=True)
L = json.load(open(HERE + "/lines.json"))
def row(name, ok, **kw):
    ROWS.append(dict(name=name, ok=bool(ok), **kw)); print("OK" if ok else "NG", name, json.dumps(kw, ensure_ascii=False), flush=True)
    json.dump(ROWS, open(OUTD + "/tool_rows.json", "w"), indent=1, ensure_ascii=False)
def launch(tag, **kw):
    cfg = dict(dict(main=21, ctr=[.5, .5], radius=.3, out=f"{OUTD}/tool/{tag}", budget=150, lines_file=HERE + "/lines.json"), **kw); shutil.rmtree(cfg["out"], ignore_errors=True)
    p = subprocess.run([sys.executable, "-B", "-I", HERE + "/run.py", "--tool", json.dumps(cfg), NAME], capture_output=True, text=True, timeout=200)
    f = cfg["out"] + "/summary.json"; return p, (json.load(open(f)) if os.path.exists(f) else {}), cfg
def J(cfg, n): f = f"{cfg['out']}/{n}.json"; return json.load(open(f)) if os.path.exists(f) else None
# 1. every row of the paper, through the production path; go_on: an NG does not stop the tool run, so all rows are seen
p, s, cfg = launch("all", go_on=True); c, r, a, b = J(cfg, "check"), J(cfg, "rows"), J(cfg, "21_base"), J(cfg, "21_half")
row("section 6: settings and SHA / blobs", c and c["all_ok"], parts=c and c["ok"])
if r:
    for n, g in r["gates"].items(): row(f"{n} (grid 18)", g["ok"], **{k: v for k, v in g.items() if k != "ok"})
else: row("rows stage finished", False, tail=p.stderr[-600:])
for tag, o in (("base", a), ("half", b)):
    if not o or not o["gates"]: row(f"N=21 {tag}: placement finished", False, failed=o and o["failed"], tail=p.stderr[-600:]); continue
    for n, g in o["gates"].items(): row(f"N=21 {tag}: {n}", g["ok"], **{k: v for k, v in g.items() if k != "ok"})
    e = o["E10"]; row(f"N=21 {tag}: E10 (note row, does not decide)", True, E10=e, within_line=e and e["ok"], notes=o["notes"])
    v = o["values"]; nums = [x for q in v["D"].values() for d in q.values() for t in d.values() for x in t.values()] if v else []
    row(f"N=21 {tag}: 36 numbers of D written", len(nums) == 36, n=len(nums), secs=o["secs"], rss_GB=o["peak_rss_GB"], virtual_GB=o["peak_virtual_GB"])
# 2. the flow
p, s, cfg = launch("strict"); row("record: the same run without go_on (what the count does with these rows)", True, whole=s.get("whole"), notes=s.get("notes"), values_written=J(cfg, "21_base") is not None)
p2 = subprocess.run([sys.executable, "-B", "-I", HERE + "/run.py", "--tool", json.dumps(cfg), NAME], capture_output=True, text=True, timeout=60)
row("second start on the same output stops", p2.returncode != 0 and "STOP(once)" in p2.stderr)
for tag, change in (("sha", {"fixed_at": "0"*40}), ("empty", {"surf": None})):
    f = f"{OUTD}/tool/lines_{tag}.json"; json.dump(dict(L, **change), open(f, "w")); p, s, cfg = launch("f_" + tag, lines_file=f)
    row(f"lines.json not the fixed paper ({tag}): stops before anything", p.returncode != 0 and "STOP(not fixed)" in p.stderr and not os.path.exists(cfg["out"]))
p, s, cfg = launch("f_rows", lines_over=dict(e5=-1.0))
row("failing example: a global row off -> whole INVALID, no placement", s.get("whole") == "INVALID" and J(cfg, "21_base") is None, notes=s.get("notes"))
p, s, cfg = launch("f_gate", lines_over=dict(e3=-1.0, e8c=1e300)); o = J(cfg, "21_base")
row("failing example: a placement gate off -> INVALID, no values, no second placement", s.get("whole") == "INVALID" and o is not None and o["values"] is None and J(cfg, "21_half") is None, failed=o and o["failed"])
row("time of the tool rows", True, secs=time.time() - t0)
bad = [x["name"] for x in ROWS if not x["ok"]]; print("NG rows:", len(bad), bad); sys.exit(1 if bad else 0)
