"""1 歩の計算（crest/step）が、256 点の同じ答えの確かめ n24_256（#842 8107668736）を流した版と同じかを、SHA-256 で並べる。python terasu_sha980.py [版（無ければ HEAD）]
n24_256 の側は、走りの log の頭を写した origin/main の design/checks/978_hozen/values/run_heads.json の、読んだファイルの SHA-256 の頭 16 字だけ（測った値は読まない）。走りの commit は記録に無い。違う物は、同じ場所の diff/*.diff（- が main、+ が流した版）を当て、SHA-256 が合うか（道が伏せ字の物は合わせられない）と、説明の字を除いた式の木（ast）で違う文を出す。符号：0 全部同じ、1 違う・記録の無い物が在る。"""
import sys, os, re, ast, json, hashlib, subprocess, tempfile; HERE = os.path.dirname(os.path.abspath(__file__)); H = sys.argv[1] if len(sys.argv) > 1 else "HEAD"; HO = "origin/main:design/checks/978_hozen/"; ROOT = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"], capture_output=True, text=True, check=True).stdout.strip()
def g(x): r = subprocess.run(["git", "-C", ROOT, "show", x], capture_output=True); return r.stdout if r.returncode == 0 else None
sha = lambda b: hashlib.sha256(b).hexdigest()[:16]; J = json.loads(g(HO + "values/run_heads.json")); FS = J["file_sets"][J["runs"]["cstop/runs/n24_256"]["file_set"]]; DOKO = ["crest/step/", "crest/step/setups/stop_tau_h4/"]
def ima(n): return next(((d + n, b) for d in DOKO for b in [g(f"{H}:{d}{n}")] if b is not None), (None, None))
def yomu(b): return {x for m in re.finditer(rb"^\s*(?:from (\w+) import|import ([^\n;#]+))", re.sub(rb";\s*", b"\n", b), re.M) for x in ([m[1].decode()] if m[1] else [y.split()[0].decode() for y in m[2].split(b",") if y.split()])}
todo, seen = ["run980"], {}      # run980.py から、字の import をたどる（流さない）
while todo:
    m = todo.pop(); d, b = ima(m + ".py") if m != "run980" else ("design/checks/980_dai/run980.py", g(f"{H}:design/checks/980_dai/run980.py"))
    if b is not None and m not in seen: seen[m] = (d, b); todo += yomu(b)
def ki(b):
    t = ast.parse(b)
    for n in ast.walk(t):
        if isinstance(n, (ast.Module, ast.FunctionDef, ast.ClassDef)) and n.body and isinstance(n.body[0], ast.Expr) and isinstance(n.body[0].value, ast.Constant): n.body = n.body[1:] or [ast.Pass()]
    return [ast.unparse(n) for n in t.body]
bad = 0; print(f"版 {H}\n| ファイル | n24_256 の記録 | この版 | 同じか |\n| --- | --- | --- | --- |")
for n, h in FS.items():
    d, b = ima(n); same = b is not None and sha(b) == h; bad += not same; more = ""
    if b is not None and not same and (x := g(f"{HO}diff/{n[:-3]}.diff")):
        with tempfile.TemporaryDirectory() as t:
            open(t + "/a.py", "wb").write(b); open(t + "/d", "wb").write(x); r = subprocess.run(["patch", "-s", t + "/a.py", t + "/d"], capture_output=True); c = open(t + "/a.py", "rb").read()
        if r.returncode: more = "。差が当たらない"
        else: A, B = ki(b), ki(c); q = [y for y in B if y not in A]; more = f"。差を当てた物の SHA-256 は{'合う' if sha(c) == h else '合わせられない（道が伏せ字）' if b'${A}' in c else '合わない'}。違う文（説明を除く）{len(q)}：" + " / ".join(y.replace("\n", " ")[:90] for y in q)
    print(f"| `{n}` | `{h}` | `{sha(b) if b else '無い'}`（{d}） | {'同じ' if same else '**違う**' + more} |")
L = [m for m in sorted(seen) if m + ".py" not in FS]; print("run980.py が字の import で読む crest/step の物のうち、n24_256 の頭に SHA-256 の無い物：" + "、".join(f"`{m}.py`（この版 `{sha(seen[m][1])}`）" for m in L if m != "run980")); print("n24_256 の頭に在り、run980.py が読まない物：" + "、".join(f"`{n}`" for n in FS if n[:-3] not in seen)); sys.exit(bool(bad or len(L) > 1))
