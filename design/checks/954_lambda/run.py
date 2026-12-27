"""#954 the one start: section 6 -> example 1 -> grid 48 base -> grid 48 half -> (24, 36). Each stage in its own process; results written as they end.
run.py NAME                       the count (ONCE; refuses if out/count exists). Start through the ledger only.
run.py --tool CONFIG_JSON NAME    tool rows: non-ticket grids and circle only."""
import os, sys, json, time, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import words

NAME = sys.argv[-1]; L = json.load(open(HERE + "/lines.json")); assert L["fixed_at"] == "74cbc15ebfd8cca613e9e3e6cf7ecc9887fecfa9", "lines.json is not the fixed paper"
if sys.argv[1] == "--tool": cfg = json.loads(sys.argv[2]); cfg["tool"] = True
else: cfg = dict(tool=False, main=48, extra=[24, 36], ex1=48, ctr=[.5473, .5119], radius=.26, fail=None, out=HERE + "/out/count", budget=1400, extra_before=700)
OUT = cfg["out"]
try: os.makedirs(OUT, exist_ok=False)
except FileExistsError: raise SystemExit("STOP(once): the output directory exists; the count runs once")
t0 = time.time()

def stage(kind, name):
    """run one stage; return its JSON, or None if it did not finish (crash, memory, time)."""
    left = cfg["budget"] - (time.time() - t0)
    if left <= 1: return None
    try: p = subprocess.run([sys.executable, "-B", "-I", HERE + "/stage.py", kind, json.dumps(cfg), NAME], timeout=left, capture_output=True, text=True)
    except subprocess.TimeoutExpired: print("TIMEOUT", kind, flush=True); return None
    print(p.stdout[-6000:], end="", flush=True)
    if p.returncode != 0: print("STAGE FAILED", kind, p.returncode, p.stderr[-2000:], flush=True); return None
    f = f"{OUT}/{name}.json"; return json.load(open(f)) if os.path.exists(f) else None

S = dict(paper=L["fixed_at"], whole=None, notes=[])
def save():
    S["secs"] = time.time() - t0; json.dump(S, open(OUT + "/summary.tmp", "w"), indent=1, ensure_ascii=False); os.replace(OUT + "/summary.tmp", OUT + "/summary.json")
def invalid(why):
    S.update(whole="INVALID", word="数えは成り立たなかった", ticket_word="読めない", notes=S["notes"] + [why]); save(); print("WHOLE INVALID:", why); sys.exit(0)

def main():
    c = stage("check", "check")
    if not c or not c["all_ok"]: invalid("section 6: settings or SHA-256" + ("" if c is None else " " + json.dumps(c["ok"])))
    x = stage("ex1", "ex1")
    if not x or not x["ok"]: invalid("example 1 (uniform grid)")
    g = cfg["main"]; p = {}
    for place in ("base", "half"):
        o = stage(f"place:{g}:{place}", f"{g}_{place}")
        if o is None: o = dict(word="INVALID", why=["did not finish (crash, memory or time); partial files are not to be quoted"], base=None, raised=None, raised_fail=["did not finish"], finished=False)
        p[place] = o; S[f"placement_{place}"] = dict(word=o["word"], why=o["why"], finished=o["finished"]); save()
    if not (p["base"]["finished"] or p["half"]["finished"]): invalid("neither placement of the main grid finished")
    w = words.combine(p["base"]["word"], p["half"]["word"])
    S.update(word=w[0], about_3=w[1], ticket_word=w[2], note_of_word=w[3], length_of_P=words.length_of_P(p["base"], p["half"], L)); save()
    print("MAIN GRID:", json.dumps({k: S[k] for k in ("word", "ticket_word", "length_of_P")}, ensure_ascii=False), flush=True)
    for n in cfg["extra"]:                                       # record only
        for place in ("base", "half"):
            if time.time() - t0 >= cfg["extra_before"]: S["notes"].append(f"missing: grid {n} {place} (time)"); continue
            if stage(f"place:{n}:{place}", f"{n}_{place}") is None: S["notes"].append(f"missing: grid {n} {place}")
            save()
    save()

try: main()
except SystemExit: raise
except BaseException as ex:                                      # section 7.3, anything else
    if "word" not in S: S.update(word="言えない", ticket_word="読めない", about_3="候補に残す", length_of_P="決まらない")
    S["notes"].append(f"launcher: {type(ex).__name__}: {ex}"); save(); raise
