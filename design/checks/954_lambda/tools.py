"""Tool rows for run.py (line sheet v3). Only non-ticket grids / circle; the words with made-up values. No ticket eigenvalue.
tools.py NAME  ->  out/tool_rows.json"""
import os, sys, json, time, subprocess, math, shutil
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import words
L = json.load(open(HERE + "/lines.json")); NAME = sys.argv[-1]; ROWS = []; t0 = time.time(); TOP = HERE + "/out/tool"
def row(name, ok, **kw): ROWS.append(dict(name=name, ok=bool(ok), **kw)); print("OK" if ok else "NG", name, json.dumps(kw, ensure_ascii=False), flush=True)

# 1. words, made-up values
lam = lambda z: z/words.TAU
def z_of_g(g): r = g**(1/16); return 2*(1 + r)/(1 - r)
cases = [(lam(3), "残らない"), (lam(9.40), "残らない"), (lam(9.43), "読めない"), (lam(12), "読めない"), (lam(13.98), "読めない"), (lam(14.01), "残る"), (lam(100), "残る"), (lam(2.0), "読めない"), (lam(1.0), "読めない"), (lam(.1), "読めない")]
row("line word: passing and failing side of each line", all(words.line_word(a, L) == w for a, w in cases), z_at_1e3=z_of_g(1e-3), z_at_1e2=z_of_g(1e-2), got=[words.line_word(a, L) for a, _ in cases])
v = lambda a, b=None: dict(lam_all=lam(a), lam_light=lam(a if b is None else b))
pw = [(([], v(5), [], v(5)), "残らない"), (([], v(20), [], v(21)), "残る"), ((["residual"], v(5), [], v(5)), "INVALID"), (([], None, [], None), "INVALID"), (([], v(1.5), [], v(1.5)), "読めない"), (([], v(9), [], v(10)), "読めない"),
      (([], v(5), ["sat"], None), "読めない"), (([], v(5), [], None), "読めない"), (([], v(20, 5), [], v(20, 5)), "読めない"), (([], v(12), [], v(12)), "読めない"), (([], v(5), [], v(5, 12)), "読めない")]
row("placement word: order INVALID -> 読めない -> 残らない / 残る", all(words.placement_word(*a, L)[0] == w for a, w in pw), got=[words.placement_word(*a, L)[0] for a, _ in pw])
N_, K_, Y_, I_ = "残らない", "残る", "読めない", "INVALID"
table = {(N_, N_): N_, (K_, K_): K_, (Y_, Y_): Y_, (K_, N_): "置き方で割れる", (K_, Y_): Y_, (N_, Y_): Y_, (I_, K_): "言えない", (I_, N_): "言えない", (I_, Y_): "言えない", (I_, I_): "数えは成り立たなかった"}
got = {f"{a}+{b}": words.combine(a, b)[0] for a, b in table}
row("7.2: all ten pairs, both orders; unknown word -> 言えない; three ticket words", all(words.combine(a, b)[0] == words.combine(b, a)[0] == w and words.combine(a, b)[2] in (N_, K_, Y_) for (a, b), w in table.items()) and words.combine("?", N_)[0] == "言えない" and words.combine(K_, N_)[2] == Y_, got=got)
P = lambda word, a, b=None, rf=(): dict(word=word, base=None if a is None else v(a), raised=None if b is None else v(b), raised_fail=list(rf))
lp = [((P(N_, 5, 5), P(N_, 6, 6)), "T/3"), ((P(N_, 5, 5), P(Y_, 12, 12)), "2T/3"), ((P(Y_, 12, 12), P(Y_, 18, 18)), "2T/3"), ((P(N_, 5, 5), P(K_, 20, 20)), "決まらない"), ((P(N_, 5, 5), P(I_, None)), "決まらない"),
      ((P(Y_, 12, 12), P(Y_, 12, None, ["sat"])), "決まらない"), ((P(Y_, 1.5, 1.5), P(N_, 5, 5)), "決まらない"), ((P(Y_, 12, 25), P(Y_, 12, 12)), "決まらない")]
row("length of test P", all(words.length_of_P(a, b, L) == w for (a, b), w in lp), got=[words.length_of_P(a, b, L) for (a, b), _ in lp])

# 2. the launcher, end to end, on non-ticket grids and circle (.5, .5), radius .3
def launch(tag, **kw):
    cfg = dict(dict(main=18, extra=[], ex1=18, ctr=[.5, .5], radius=.3, fail=None, out=f"{TOP}/{tag}", budget=200, extra_before=200), **kw)
    shutil.rmtree(cfg["out"], ignore_errors=True); t = time.time()
    p = subprocess.run([sys.executable, "-B", "-I", HERE + "/run.py", "--tool", json.dumps(cfg), NAME], capture_output=True, text=True, timeout=300)
    f = cfg["out"] + "/summary.json"; return p, (json.load(open(f)) if os.path.exists(f) else {}), cfg, time.time() - t
def J(cfg, n): f = f"{cfg['out']}/{n}.json"; return json.load(open(f)) if os.path.exists(f) else None

p, s, cfg, secs = launch("end", main=42, extra=[18, 21], ex1=42, budget=500, extra_before=400)
a, b = J(cfg, "42_base"), J(cfg, "42_half")
row("end to end (main 42, extra 18, 21): every file written, both placements finished with base and raised", p.returncode == 0 and a and b and all(J(cfg, f"{n}_{k}") for n in (18, 21) for k in ("base", "half")) and a["finished"] and b["finished"] and s.get("word") in (N_, K_, Y_, "置き方で割れる", "言えない", "数えは成り立たなかった"), summary=s, secs=secs, tail=p.stderr[-300:] + p.stdout[-1500:] if p.returncode else "")
c, x = J(cfg, "check"), J(cfg, "ex1")
row("section 6 and example 1 pass", c and c["all_ok"] and x and x["ok"], parts=c and c["ok"], ex1_rel=x and x["rel"], versions=c and c["versions"])
for tag, o in (("base", a), ("half", b)):
    if o: row(f"N=42 {tag}: conditions of section 4 and examples 2-4, base and raised", not o["base_fail"] and not o["raised_fail"], base_fail=o["base_fail"], raised_fail=o["raised_fail"], checks=o["checks"],
              where=o["base"] and o["base"]["where"], secs=o["secs"], rss_GB=o["peak_rss_GB"], virtual_GB=o["peak_virtual_GB"])
for tag, o in (("18_base", J(cfg, "18_base")), ("18_half", J(cfg, "18_half")), ("21_base", J(cfg, "21_base")), ("21_half", J(cfg, "21_half"))):
    if o: row(f"extra grid {tag}: record only", o["finished"] and o["word"] in ("（記録だけ）", "INVALID"), word=o["word"], base_fail=o["base_fail"], raised_fail=o["raised_fail"], secs=o["secs"])
p2 = subprocess.run([sys.executable, "-B", "-I", HERE + "/run.py", "--tool", json.dumps(cfg), NAME], capture_output=True, text=True, timeout=60)
row("second start on the same output stops", p2.returncode != 0 and "STOP(once)" in p2.stderr)
# failing examples of the flow (made-up failures, tool mode only)
for tag, fail, want in (("f_check", "check", "whole"), ("f_ex1", "ex1", "whole"), ("f_base", "base:half", "half_invalid"), ("f_raised", "raised:half", "half_unreadable"), ("f_kill", "kill:half", "half_unfinished"), ("f_kill_base", "kill:base", "base_unfinished")):
    p, s, cfg, secs = launch(tag, fail=fail); h = s.get("placement_half", {}); g = s.get("placement_base", {}); o = J(cfg, "18_half")
    ok = {"whole": s.get("whole") == "INVALID" and J(cfg, "18_base") is None,
          "half_invalid": h.get("word") == I_ and h.get("finished") and o and o["base"] is None and s.get("word") == "言えない" and s.get("length_of_P") == "決まらない",
          "half_unreadable": h.get("word") == Y_ and o and o["base"] is not None and o["raised"] is None,
          "half_unfinished": h.get("word") == I_ and h.get("finished") is False and s.get("word") == "言えない",
          "base_unfinished": g.get("word") == I_ and g.get("finished") is False and h.get("finished") is True and s.get("word") == "言えない"}[want]
    row(f"failing example {fail}", p.returncode == 0 and ok, word=s.get("word"), whole=s.get("whole"), half=h, base=g, secs=secs, tail="" if p.returncode == 0 else p.stderr[-400:])
p, s, cfg, secs = launch("f_time", budget=2)
row("failing example: time over before the main grid -> whole INVALID", s.get("whole") == "INVALID", word=s.get("word"), secs=secs)
p, s, cfg, secs = launch("f_extra", extra=[21], extra_before=0)
row("extra grid skipped by time: the main word stays, noted as missing", s.get("whole") is None and "word" in s and any("missing: grid 21" in n for n in s["notes"]), word=s.get("word"), notes=s.get("notes"))
row("time of the tool rows", True, secs=time.time() - t0)
json.dump(ROWS, open(HERE + "/out/tool_rows.json", "w"), indent=1, ensure_ascii=False)
bad = [r["name"] for r in ROWS if not r["ok"]]; print("NG rows:", bad); sys.exit(1 if bad else 0)
