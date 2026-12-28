"""開く前の門（hiraku.py）と B1 の読み（b1_yomi.py）の試し。作り物の keiki.jsonl・exit.tsv・状態のファイルだけ。  tameshi_hiraku.py 名
許しの行の試しは、この試しが作る偽の repo（file の origin）だけで流す。子には GIT_ALLOW_PROTOCOL=file を付け、本物の origin は読めない。
流す前に決めた線（通り外れ）。出力は _out/名/ と kekka_hiraku.json。"""
import json, math, os, resource, shutil, subprocess, sys
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
name = sys.argv[1]; W = os.path.join(HERE, "_out", name); os.makedirs(W); O = {}
def say(n, ok, **v): O[n] = dict(ok=bool(ok), **v)
BASE = {k: v for k, v in os.environ.items() if not k.startswith("GIT_") and k not in ("CQ", "TH", "M")}
BASE.update(GIT_ALLOW_PROTOCOL="file", GIT_CONFIG_NOSYSTEM="1", HOME=W + "/home", GIT_AUTHOR_NAME="tameshi", GIT_AUTHOR_EMAIL="tameshi", GIT_COMMITTER_NAME="tameshi", GIT_COMMITTER_EMAIL="tameshi", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
os.makedirs(W + "/home")
def git(cwd, *a): return subprocess.run(["git", *a], cwd=cwd, env=BASE, capture_output=True, text=True, check=True).stdout.strip()
def py(*a, **env): return subprocess.run([sys.executable, "-B", "-I", *a], cwd=W, env={**BASE, **env}, capture_output=True, text=True, preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_AS, (4*2**30,)*2))
def put(f, text):
    os.makedirs(os.path.dirname(f), exist_ok=True)
    with open(f, "w") as h: h.write(text)
# ---- 偽の repo
def fake_repo(tag):
    bare, work = f"{W}/{tag}.git", f"{W}/{tag}"
    git(W, "init", "-q", "--bare", "-b", "main", bare); git(W, "clone", "-q", bare, work)
    if git(work, "remote", "get-url", "origin") != bare: raise SystemExit("tameshi: the fake origin is not in use; stopped")
    os.makedirs(work + "/tools/ops"); shutil.copy(os.path.join(TOP, "tools", "ops", "open_gate.py"), work + "/tools/ops/")
    os.makedirs(work + "/design/checks/965_niban")
    for f in ("niban.py", "hiraku.py", "b1_yomi.py"): shutil.copy(os.path.join(HERE, f), work + "/design/checks/965_niban/")
    return work
def now(work, inside="", outside=""):
    put(work + "/docs/now.md", f"# now\n\n## 未開封の値\n\n{inside}\n\n## ほか\n\n{outside}\n"); git(work, "add", "-A"); git(work, "commit", "-q", "--allow-empty", "-m", "t"); git(work, "push", "-q", "origin", "HEAD:main")
    return git(work, "rev-parse", "HEAD")
A, B = fake_repo("fake"), fake_repo("other"); table = now(A); FA = A + "/design/checks/965_niban"
# ---- 作り物の置き場
ROWS = ["a24", "b24", "kurabe", "mon24", "b36", "mon36", "b48", "mon48"]
def record(place, **codes):
    put(place + "/exit.tsv", "commit\tx\nname\tstarted\texit\n" + "".join(f"{n}\tyes\t{codes.get(n, 0)}\n" for n in ROWS if codes.get(n, 0) is not None))
two = lambda a, b: {"L": [a, 0.], "H": [b, 0.]}
def step(k, empty=False, unread=False):
    half = {"run": two(1e-15*k, 2e-15*k), "hat": two(1e-14*k, 2e-14*k)}; full = {"run": two(0., 0.), "hat": two(0., 0.)}; gamma = {"run": two(1e-6, 1e-6), "hat": two(1e-6, 1e-6)}
    th = {p: [] if empty else [[a, 0.], [b, 0.]] for p, a, b in (("L", 1e-16, 2e-16), ("H", 3e-16, 4e-16))}; mark = [[True, 3, 1e-16]]
    it = {p: dict(one_pts=mark, one_curve=mark, offset=mark, near=dict(calls=5, it_max=8, missed=5, last_max=2e-15)) for p in "LH"}
    if unread: it["H"] = dict(it["H"], offset=[[False, 20, 2e-13]])
    q = dict(k=k, half=half, full=full, gamma=gamma, theta_pts=th, theta_curve=th, eps=th, eps_last=two(1e-16, 1e-16), j_stop=two(1e-12, 1e-12), it=it, varpi={"run": [1e-15, 2e-15], "hat": [3e-15, 4e-15]}, z_mid=[1e-12, 9.], z_end=[2e-12, 9.], len={p: 2*math.pi*.26*4 for p in "LH"})
    if k == 1: q["z_0"] = [4e-12, 9.]
    return q
def keiki(place, N, **at):
    head = dict(N=N, tau=.075/3, sha256={"r2move.py": "x", "r3g.py": "y", "fastpy.py": "z"})
    put(f"{place}/out/b{N}/keiki.jsonl", "".join(json.dumps(q) + "\n" for q in [dict(head=head)] + [step(k, **at.get(f"k{k}", {})) for k in (1, 2, 3)]))
P = W + "/place"; keiki(P, 24, k2=dict(empty=True)); keiki(P, 36, k2=dict(unread=True)); keiki(P, 48); record(P, mon36=3)
for n in ("s_000", "st_001"): put(f"{P}/out/b24/{n}.npz", "not an array: opening this is an error")
# ---- 許しの行（偽の repo だけ）。本の読みの道は、偽の repo の写しから流す
jun2 = lambda **e: py(FA + "/niban.py", "out_n", P + "/out/b24", "--hyo", table, "--as-gb", "4", N="24", **e)
yomi = lambda **e: py(FA + "/b1_yomi.py", P, "out_y", "--hyo", table, **e)
def refused(p, sha, *words): return p.returncode != 0 and f"main（{sha[:8]}）" in p.stderr and all(w in p.stderr for w in words)
last = lambda p: (p.stderr.strip().splitlines() or [""])[-1][:200]
for tag, inside, outside in (("no line", "", ""), ("another group for step 2, another for B1", f"許す：{table} 965-x", ""), ("another table version", f"許す：{'0'*40} 965-jun2\n許す：{'0'*40} 965-B1", ""), ("line outside the section", "", f"許す：{table} 965-jun2\n許す：{table} 965-B1"), ("the line inside a sentence", f"まだ 許す：{table} 965-jun2 ではない\n許す：{table} 965-B1 は後", "")):
    sha = now(A, inside, outside); p, q = jun2(), yomi(); say("not permitted: " + tag, refused(p, sha, "開かない", "965-jun2") and refused(q, sha, "開かない", "965-B1"), said=[last(p), last(q)])
sha = now(A, f"- 許す：{table} 965-B1"); p = jun2(); say("the B1 line does not open step 2", refused(p, sha, "965-jun2"), said=last(p))
sha = now(A, f"- 許す：{table} 965-jun2"); q = yomi(); say("the step 2 line does not open B1", refused(q, sha, "965-B1"), said=last(q))
now(B, f"許す：{table} 965-B1\n許す：{table} 965-jun2"); sha = now(A); q = yomi(GIT_DIR=B + "/.git", GIT_WORK_TREE=B); say("git variables do not turn the gate to another repo", refused(q, sha, "965-B1"), said=last(q))
# 許しが在る時：門は通り、B1 の出口の記録で止まる（mon が 1 つでも 1 なら、順 2 も B1 も）
now(A, f"許す：{table} 965-jun2\n許す：{table} 965-B1"); record(P, mon36=1); p, q = jun2(), yomi()
say("permitted, but one mon exit 1 stops step 2 and B1", all(x.returncode and "not to be opened" in x.stderr and "mon36 exit 1" in x.stderr for x in (p, q)), said=[last(p), last(q)])
record(P); p, q = jun2(), yomi(); say("in the real reading the record alone does not open", all(x.returncode and "CalledProcessError" in x.stderr for x in (p, q)), said=[last(p), last(q)])
say("nothing was written by the refused runs", not os.path.exists(W + "/out_n") and not os.path.exists(W + "/out_y"))
# ---- --tameshi は、この置き場の _out/ の中の実体だけ
outside = [py(HERE + "/b1_yomi.py", HERE + "/no_such_place", "o", "--tameshi"), py(HERE + "/niban.py", "o", HERE, "--tameshi", "--ts-dir", "src", N="16")]
shutil.copytree(P, W + "/link"); os.remove(W + "/link/out/b48/keiki.jsonl"); os.symlink(HERE + "/README.md", W + "/link/out/b48/keiki.jsonl"); os.makedirs(W + "/linkstate"); os.symlink(HERE + "/README.md", W + "/linkstate/s_000.npz")
outside += [py(HERE + "/b1_yomi.py", W + "/link", "o", "--tameshi"), py(HERE + "/niban.py", "o", W + "/linkstate", "--tameshi", "--ts-dir", "src", N="16")]
say("tameshi opens nothing outside _out, links included", all(x.returncode and "NOT OPENED" in x.stderr for x in outside) and not os.path.exists(W + "/o"), said=[last(x) for x in outside])
# ---- 表の中身（手で足した値と合わせる）
record(P, mon36=3); r = py(HERE + "/b1_yomi.py", P, "yomi", "--tameshi")
if r.returncode: raise SystemExit(r.stderr[-3000:])
Y = json.load(open(W + "/yomi/yomi.json")); G = {g["N"]: {(x["row"].split("（")[0], x["column"]): x for x in g["rows"]} for g in Y["grids"]}; g24, g36, g48 = G[24], G[36], G[48]
close = lambda x, y: math.isclose(x, y, rel_tol=1e-12)
say("sums_by_hand", close(g48["B-1 ω 半歩", "run"]["value"], 1.8e-14) and close(g48["B-1 ω 半歩", "hat"]["value"], 1.8e-13) and close(g48["B-3 ω Θ の中", "—"]["value"], 3e-15) and close(g24["B-3 ω Θ の中", "—"]["value"], 2e-15) and close(g48["和 ω^Θ", "—"]["value"], 6e-15) and close(g48["和 ω", "run"]["value"], 1.8e-14 + 3e-15) and close(g48["B-7 (a) j_stop", "—"]["value"], 6e-12) and close(g48["B-7 (b) eps_last", "—"]["value"], 6e-16) and close(g48["和 j^止", "—"]["value"], 6e-12 + 6e-16) and close(g48["B-8 ϖ 法線", "run"]["value"], 3e-15) and close(g48["B-9 ϖ 接線", "hat"]["value"], 1.2e-14) and close(g48["B-10 S(z)", "—"]["value"], math.sqrt((7e-12**2 + 2*3e-12**2)/(.075/3)) + 13e-12))
w = lambda g, row, col="run": g[row, col]["word"]
say("words", w(g48, "B-1 ω 半歩") == "見込みの大きさの内" and w(g48, "B-1 ω 半歩", "hat") == "" and w(g48, "B-2 ω 全歩") == "この評価で 0" and w(g48, "B-4 ω^Γ").startswith("見込みより大きい（上の端の 1.58e+07 倍）") and w(g48, "B-4 ω^Γ").endswith("目安 .1h⁴ を超えた") and w(g48, "B-7 (a) j_stop", "—") == "見込みの大きさの内" and close(g48["B-7 (a) j_stop", "—"]["bound"], 2.8e-10))
bad = {k for k, x in g36.items() if x["word"] == "読めない"}
say("unreadable_rows_and_empty_steps", bad == {("B-3 ω Θ の中", "—"), ("B-5 ω′", "—"), ("B-6 ε", "—"), ("B-7 (a) j_stop", "—"), ("B-7 (b) eps_last", "—"), ("和 ω", "run"), ("和 ω^Θ", "—"), ("和 j^止", "—")} and all(g36[k]["value"] is None and g36[k]["steps"] == [2] for k in bad) and close(g36["B-1 ω 半歩", "run"]["value"], 1.8e-14) and Y["grids"][0]["empty_theta_steps"] == [2], unreadable=sorted(map(" ".join, bad)))
md = open(W + "/yomi/yomi.md").read(); say("markdown", "試し" in md and md.count("| B-10") == 3 and "読めない" in md)
# ---- 1 つでも通らなければ、3 格子とも読まない（keiki.jsonl を読めば落ちる字にして、開いていない事も見る）
for N in (24, 36, 48): put(f"{P}/out/b{N}/keiki.jsonl", "not json: reading this is an error")
for tag, codes in (("mon24 exit 1", dict(mon24=1)), ("mon48 exit 1", dict(mon48=1)), ("kurabe fails", dict(kurabe=1)), ("a run failed", dict(b48=1)), ("a row is missing", dict(mon48=None))):
    record(P, **codes); r = py(HERE + "/b1_yomi.py", P, "o2", "--tameshi"); say("not read: " + tag, r.returncode and "not to be opened" in r.stderr and not os.path.exists(W + "/o2"), said=last(r))
record(P, mon36=3); keiki(P, 24); keiki(P, 36); keiki(P, 48); r = py(HERE + "/b1_yomi.py", P, "o3", "--tameshi")
say("not read: record says unreadable but the marks do not", r.returncode and "disagree" in r.stderr and not os.path.exists(W + "/o3"), said=last(r))
O["failed"] = [n for n, v in O.items() if not v["ok"]]
with open(os.path.join(HERE, "kekka_hiraku.json"), "w") as f: f.write(json.dumps(O, ensure_ascii=False, indent=1).replace(TOP, "<tree>") + "\n")
print(json.dumps(dict(checks=len(O) - 1, failed=O["failed"]), ensure_ascii=False)); sys.exit(int(bool(O["failed"])))
